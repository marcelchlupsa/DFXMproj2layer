"""4C.5. Fit all S05 sheets, with no validation split. Never change the workbench controls."""
import argparse
from pathlib import Path
import sys
import numpy as np
import h5py

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_sudoku import (ROOT, RESULTS, LAYERS, COORDS, RAYS, SHAPE, DEPTH, RULES, POLICY,
                        Strip, checked, project_sheet, local, read, store, identity, digest, save, table)
from sudoku_scene import key
from dfxmproj2layer.sudoku_lines import LineSudoku
from dfxmproj2layer.sudoku_quality import unique_owner
from dfxmproj2layer.sudoku_priors import layer_costs,solve_with_cost
from dfxmproj2layer.sudoku_anchors import associations,precedence,violations,extend,boundary_support

WEIGHT = 8.
GATE = .10
P05 = 3147


def all_sheets(t,s):
    return sum(layer_costs(s,t.r[k],t.d[k],t.ref["angle"][k],GATE)
               for j in np.unique(t.layer) for k in [t.inside & (t.layer==j)])


def audit_input(t):
    # D23 catalogs 16–47. Confirm earlier layers cannot enter this strip at the registered crop.
    info = read(COORDS)
    sites = np.indices((256,50,48)).reshape(3,-1).T+[0,137,0]
    _,_,_,ok = project_sheet(sites,info)
    available = np.unique(sites[ok,2])
    with h5py.File(LAYERS) as f:
        xyz = f["sites"][:]
        _,_,_,valid = project_sheet(xyz,info)
        np.testing.assert_array_equal(np.flatnonzero(valid & f["eligible"][:].astype(bool)),t.ref["index"])
        assert np.isin(available,np.unique(xyz[:,2])).all()
        z = f["samz_um"][:]
    path = RESULTS/"s05-lines-v2/baseline.h5"
    sha,meta = checked(path)
    for field,value in t.sources.items():
        assert value==meta["parents"][field]
    with h5py.File(path) as f:
        np.testing.assert_array_equal(t.baseline,f["owner"][:])
        np.testing.assert_array_equal(t.ids,f["uid"][:])
    t.sources["baseline"] = sha
    return z,available


def informed_solver(t,anchors):
    old = t.s
    new = {r:extend(bank,anchors.get(r,[]),*(x/old.step_um for x in old.bounds[r]))
           for r,bank in old.proposals.items()}
    s = LineSudoku(SHAPE,old.beta,old.beta,old.step_um,old.ray,old.angle,old.amount,
                   t.edges,POLICY,line_rules=RULES,proposals=new)
    # Every order is eligible for directional reassessment. No seed is frozen.
    for r in s.bounds:
        s.project(r)
    loss = np.zeros(len(s.owner))
    records = []
    for r,points in anchors.items():
        pairs = precedence(points)
        if pairs:
            a,b = s.offset[r:r+2]
            diff = violations(s.permutations(r),pairs)
            loss[a:b] = (diff-diff.min())/len(pairs)
            original = old.offset[r+1]-old.offset[r]
            records.append(dict(ray=r,pairs=len(pairs),old_permitted=int((diff[:original]==0).sum()),
                                new_permitted=int((diff==0).sum())))
    return s,loss,records


def score(t,owner,subset):
    err = t.errors(owner)
    hits = subset & (err<=GATE)
    return dict(total=int(subset.sum()),predicted=int(np.isfinite(err[subset]).sum()),hits=int(hits.sum()),
                compatible=int((t.best[subset]<=GATE).sum()),
                intensity=float(t.ref["area"][subset].sum()),matched_intensity=float(t.ref["area"][hits].sum()))


def reprojection(s,owner):
    # Compare normalized path fractions to the assigned integral of each eligible peak.
    filled = np.bincount(owner[owner>=0],minlength=len(s.ray))
    width = s.beta.sum(1)
    expected = s.lengths/s.step_um
    assert np.allclose(np.bincount(s.ray,expected)[s.active],width[s.active])
    np.testing.assert_array_equal(np.bincount(s.ray,filled,minlength=s.n),(owner>=0).sum(1))
    return filled,expected


def write_volume(out,t,s,owner,angles,fields):
    # Map inferred angular labels onto the actual native PCT voxels via the saved model C lookup.
    # The envelope intentionally bridges internal holes. Store the measured contrast separately.
    with h5py.File(RAYS) as f:
        c = f["C/cell"][:]
        use = s.beta.ravel()[c]
        shape = f.attrs["shape_yxz"]
        vox = f["C/voxel"][:][use]
        contrast = f["C/contrast"][:][use]
        grid = f["projection/motors_deg"][:]
    c = c[use]
    xyz = np.array(np.unravel_index(vox,shape))
    lower = xyz.min(1)
    dims = np.ptp(xyz,axis=1)+1
    ix = tuple(xyz-lower[:,None])
    labels = np.full(dims,-2,"i4")
    labels[ix] = owner.ravel()[c]
    assert (labels!=-2).sum()==len(c)
    g = out.create_group("pct")
    g.attrs.update(axis="YXZ",native_origin_yxz=lower,pitch_um=.65,full_shape=shape,
                   outside=-2,unassigned=-1,source="Model C, native tomo3 grid")
    store(g,owner=labels,cell=c,voxel=vox,contrast=contrast)
    g = out.create_group("volume")
    g.attrs.update(axis="projection row,column,depth",origin=[88,2,0],step_um=s.step_um)
    dims = (*SHAPE,DEPTH)
    store(g,envelope=s.beta.reshape(dims),owner=owner.reshape(dims),
          angles_deg=angles.reshape((*dims,2)),pct_mean=t.intensity.reshape(dims),
          beta_score=t.edge_score.reshape(dims),**{k:v.reshape(dims) for k,v in fields.items()})
    store(out.create_group("display"),motors_deg=grid,key=key())
    return dict(mapped=len(c),assigned=int((labels>=0).sum()),shape=labels.shape)


def run(folder):
    t = Strip()
    t.load_reference()
    z,available = audit_input(t)
    print("Geometrically possible",available,"eligible",np.unique(t.layer),flush=True)
    old = t.s
    match,anchors = associations(old,t.r,t.d,t.ref["angle"],t.inside,GATE)
    np.testing.assert_array_equal(match.any(1),t.inside & (t.best<=GATE))
    # Direct all-sheet transfer of the prior experiment, without new proposals.
    direct = solve_with_cost(old,WEIGHT*all_sheets(t,old))
    fixed = unique_owner(old,old.support_for(direct<=RULES.margin+1e-9))
    s,order_loss,records = informed_solver(t,anchors)
    distance = all_sheets(t,s)
    cost = solve_with_cost(s,WEIGHT*(distance+order_loss))
    keep = cost<=RULES.margin+1e-9
    before = unique_owner(s,s.support_for(keep))
    live,flags,changes = boundary_support(s,keep,anchors)
    owner = unique_owner(s,live)
    models = dict(projection=t.baseline,all_fixed=fixed,ordered=before,refined=owner)
    common = t.inside.copy()
    for x in models.values():
        common &= x[t.r,t.d]>=0
    scores = []
    for name,x in models.items():
        filled,expected = reprojection(s,x)
        scores.append(dict(model=name,fill=int((x>=0).sum()),envelope=int(s.beta.sum()),
                           **score(t,x,t.inside),common_hits=score(t,x,common)["hits"],
                           common_n=int(common.sum()),peaks_represented=int((filled>0).sum()),
                           length_L1_bins=float(abs(filled-expected).sum())))
    table(folder/"comparison.csv",scores)
    print(scores,flush=True)
    sheets = [dict(sheet=j,samz_um=z[j],geometric=int(j in available),
                   catalog=int((t.layer==j).sum()),**score(t,owner,t.inside & (t.layer==j))) for j in range(48)]
    table(folder/"sheets.csv",sheets)
    for row in records:
        r = row["ray"]
        a,b = s.offset[r:r+2]
        v = violations(s.permutations(r),precedence(anchors[r]))
        row.update(surviving=int(keep[a:b].sum()),respecting=int((v[keep[a:b]]==0).sum()))
    table(folder/"precedence.csv",records)
    count = np.zeros_like(owner,dtype=np.uint8)
    np.add.at(count,s.ray,live)
    np.testing.assert_array_equal(count==1,owner>=0)
    assert not np.any((owner>=0)&~s.beta)
    rays,d = np.nonzero(owner>=0)
    np.testing.assert_array_equal(s.ray[owner[rays,d]],rays)
    angle = np.full((*owner.shape,2),np.nan)
    angle[rays,d] = s.angle[owner[rays,d]]
    problem = (s.count==0)[:,None]&s.beta
    bins = np.zeros_like(owner,dtype="i4")
    np.add.at(bins,(t.r[t.inside],t.d[t.inside]),1)
    # Ragged order rows are concatenated in ray-major order. Alternatives are never dropped.
    with h5py.File(folder/"volume.h5","x") as f:
        f.attrs.update(schema="s05-all-1",usage="all sheets supplied, no holdout",gate_deg=GATE,
                       bias="shared between scans, no correction",angles="phi,mu",index="zero based")
        pct = write_volume(f,t,s,owner,angle,dict(candidates=count,layer_count=bins))
        store(f.create_group("peaks"),ray=s.ray,uid=t.ids,rank=t.ranks,eligible_index=t.index,
              angle_deg=s.angle,area=s.amount,live=live,assigned_bins=filled,area_bins=expected)
        store(f.create_group("layers"),**t.ref,inside=t.inside,samz_um=z,local_matches=match,
              predicted=owner[t.r,t.d],error_deg=t.errors(owner))
        store(f.create_group("controls"),projection=t.baseline,all_fixed=fixed,ordered=before)
        g = f.create_group("orders")
        store(g,offset=s.offset,relative_cost=cost,kept=keep,depth_loss=distance,order_loss=order_loss,
              adjustment=flags,original_number=old.totals,
              permutation=np.concatenate([s.permutations(r).ravel() for r in s.active]),
              adjusted_id=np.array([i for i,_ in changes],int),
              adjusted_edges_bins=np.concatenate([q for _,q in changes]) if changes else np.empty(0))
    a,b = s.offset[P05:P05+2]
    p05 = dict(anchors=[(d,t.ranks[s.start[P05]+j]) for d,j in anchors.get(P05,[])],
               orders=t.ranks[s.start[P05]+s.permutations(P05)[keep[a:b]]],
               **score(t,owner,t.inside & (t.r==P05)))
    report = dict(**identity(),parents=t.sources,assumptions=dict(weight=WEIGHT,gate=GATE,margin=RULES.margin,
                  width_floor_fraction=.1,policy=vars(POLICY),rules=vars(RULES)),
                  sources={p.name:digest(p) for p in [Path(__file__).resolve(),ROOT/"experiments/s05_sudoku.py",
                           *(ROOT/"src/dfxmproj2layer").glob("sudoku*.py")]},
                  scores=scores,p05=p05,pct=pct,anchor_bins=sum(map(len,anchors.values())),
                  anchored_rays=len(anchors),precedence_rays=len(records),
                  augmented=len(cost)-len(direct),kept=int(keep.sum()),moved=len(changes),
                  infeasible=int((flags<0).sum()),no_peak=problem.sum(),ambiguous=(count>1).sum(),
                  possible_layers=available,observed_layers=np.unique(t.layer),
                  no_match=(t.inside&~match.any(1)).sum(),multiple=(match.sum(1)>1).sum(),
                  outputs={p.name:digest(p) for p in folder.iterdir() if p.suffix in (".h5",".csv")})
    save(folder/"summary.json",report)
    print("P05",p05,"PCT",pct,flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    name = parser.parse_args().name
    path = local(RESULTS/name)
    if path.parent!=RESULTS:
        raise ValueError("Use a fresh directory under results")
    path.mkdir(exist_ok=False)
    run(path)
