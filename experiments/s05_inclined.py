"""4C.1–4. Projection-only angular hypotheses on a fixed PCT registration."""
import argparse
import hashlib
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy import sparse

sys.path.insert(0,str(Path(__file__).resolve().parent))
from build_populations import (ROOT,SRC,DATA,legacy,read,verify,read_csr,identity,
                               digest,save,table,store,pack,candidates,segment)
from s05_ray_context import PCT,COORDS,FIT,pull,transform,grid
from dfxmproj2layer.blind import label
from dfxmproj2layer.ray_assignment import edge_seeds,occupancy,propagate,resolve,interval_ids

ROWS = np.arange(88,113)
COLS = np.arange(2,254)
PIXEL = (ROWS[:,None]*256+COLS).ravel()
SHAPE = (len(PIXEL),101)
PREVIOUS = ROOT/"results/s05-4b-v1"


def projection(h):
    scan = DATA/"tf57/scan08.h5"
    archive = DATA/"tf57_slices/peaks.h5"
    parents = legacy([scan,scan.with_suffix(".npz"),archive])
    verify(PREVIOUS,"projection")
    parents["4b"] = digest(PREVIOUS/"projection.h5")
    with h5py.File(scan) as f:
        motors = np.stack([f["phi"][:],f["mu_center"][:]])
        h.attrs.update(ccmth_deg=f.attrs["ccmth"],threshold=12.,scan="8.1")
        store(h,motors_deg=motors,raw_frame=f["raw_frame"][:],seconds=f["sec"][:])
    image = sparse.load_npz(scan.with_suffix(".npz"))[:,PIXEL].T.toarray().astype("d")
    assert image[image>0].min()>=12
    tags = label(image.reshape(-1,41,40)).reshape(image.shape)
    # Reproduce the historical rank within each absolute detector pixel.
    site,cell = np.nonzero(image)
    mass = image[site,cell]
    key,idx = np.unique(site*image.shape[1]+tags[site,cell]-1,return_inverse=True)
    idx = idx.ravel()
    ray = key//image.shape[1]
    integral = np.bincount(idx,mass)
    angles = np.array([np.bincount(idx,mass*a[cell])/integral for a in motors.reshape(2,-1)]).T
    order = np.lexsort((angles[:,1],angles[:,0].round(12),ray))
    ray,angles = ray[order],angles[order]
    pixel = PIXEL[ray]
    rank = np.arange(len(ray))-np.searchsorted(ray,ray)+1
    uid = 2*10**9+pixel*10000+rank
    prof = sparse.csr_matrix((mass,(idx,cell)),shape=(len(ray),image.shape[1]))[order]
    border = np.ones((41,40),bool)
    border[1:-1,1:-1] = False
    edge = prof[:,border.ravel()].getnnz(axis=1)>0
    ok = (np.diff(prof.indptr)>=3)&~edge
    restore = sparse.csr_matrix((np.ones(len(ray)),(ray,np.arange(len(ray)))),shape=(len(PIXEL),len(ray)))
    np.testing.assert_array_equal((restore@prof).toarray(),image)
    sel = (pixel//256>=98)&(pixel//256<=102)
    with h5py.File(archive) as f:
        ref = f["projection_peaks"][:]
        match = np.isin(ref["pixel"],PIXEL)
        # Tied phi coordinates can reorder under floating point roundoff.
        # Recover original IDs by pixel and first assigned cell, then test
        # every sample and both coordinates before accepting the mapping.
        archived = read_csr(f["projection_assignments"])[match]
        def keys(pixels,profiles):
            return pixels*1640+profiles.indices[profiles.indptr[:-1]]
        k = keys(ref["pixel"][match].astype("i8"),archived)
        ix = np.argsort(k)[np.searchsorted(np.sort(k),keys(pixel[sel],prof[sel]))]
        np.testing.assert_array_equal(pixel[sel],ref["pixel"][match][ix])
        np.testing.assert_allclose(angles[sel],ref["center_deg"][match][ix],atol=1e-10,rtol=0)
        assert (prof[sel]!=archived[ix]).nnz==0
        uid[sel] = ref["id"][match][ix]
        rank[sel] = ref["local_id"][match][ix]
        assert len(np.unique(uid))==len(uid)
    with h5py.File(PREVIOUS/"projection.h5") as f:
        np.testing.assert_allclose(motors,f["grid"][:],atol=1e-10,rtol=0)
        old = f["peaks"][:]
        diag = dict(archive_domains=sel.sum(),archive_eligible=ok[sel].sum(),
                    archive_sum=integral[order][sel].sum(),D20_domains=len(old),
                    D20_eligible=f["native/eligible"][:].sum(),D20_sum=old["assigned_counts"].sum())
    xy = np.c_[pixel%256,pixel//256]
    code,links = candidates(xy,angles,prof,ok)
    pop,status = segment(code,links,ok)
    linked = np.zeros(len(ok),bool)
    for axis in [0,1]:
        a,b = links["left"],links["right"]
        face = xy[a,axis]!=xy[b,axis]
        use = face & (status==1)
        linked[a[use]] = linked[b[use]] = True
        diag["xy"[axis]] = dict(neighbor_pairs=face.sum(),links=use.sum(),
                                 gap_deg_q50_q90=np.percentile(links["distance"][use],[50,90]))
    diag.update(domains=len(ok),eligible=ok.sum(),linked=linked.sum(),populations=pop.max()+1,
                occupied_rays=len(np.unique(ray[ok])))
    store(h,ray=ray,pixel=PIXEL,uid=uid,local_rank=rank,angle_deg=angles,
          area=integral[order],edge=edge,eligible=ok,population=pop)
    pack(h.create_group("profiles"),prof)
    store(h.create_group("links"),status=status,**links)
    return parents,diag,(ray,ok,linked,links,status)


def forward(coords,info,fit,model):
    """Full tomo3 zero-based YXZ to continuous detector XY and native depth row."""
    matrix = info["mats"]["wider"] if model=="wider" else fit["fits"][model]
    points = (coords[:,[1,0,2]]+[1,1,-348]) @ np.array(matrix)[:3,:3]+matrix[3][:3]
    index = np.arange(48)
    if model=="wider":
        xyz = grid(points,inverse=True)
        layer = xyz[:,2]
        xy = xyz[:,:2]
    else:
        z = np.array(info["z"])
        native = (points-[251,325,261.5])*info["dx"]
        layer = np.interp(native[:,2],z-z.mean(),index,left=np.nan,right=np.nan)
        for j,shift in enumerate(np.array(fit["models"][model][0]).T):
            native[:,j] -= np.interp(layer,index,shift)
        xy = (native[:,:2]/[info["dx"],info["dy"]]+[449,649]-1.5)/4
    proj = transform(xy,np.interp(layer,index,info["d"]),info["tf"]["registered"])
    return proj,4*xy+1.5-[199,549],layer


def raster(tomo,info,fit,model):
    # Piecewise affine on each measured height interval. Bound the entire
    # native field by mapping its four corners at every height knot.
    knots = np.repeat(np.arange(48),4)
    xy = np.tile([[0,0],[500,0],[0,200],[500,200]],(48,1))
    native = (xy+[199,549]-1.5)/4
    corners = pull(info,fit,native,knots,model)
    check = np.arange(0.25,47,.5)
    pts = pull(info,fit,native[:len(check)],check,model)
    pr,crop,layer = forward(pts,info,fit,model)
    expected = transform(native[:len(check)],np.interp(check,np.arange(48),info["d"]),info["tf"]["registered"])
    err = max(abs(pr-expected).max(),abs(layer-check).max(),abs(crop-xy[:len(check)]).max())
    assert err<1e-8
    lo = np.maximum(0,np.floor(corners.min(0)).astype(int))
    hi = np.minimum(tomo.shape,np.ceil(corners.max(0)).astype(int)+1)
    cells,indices = [],[]
    for z in range(lo[2],hi[2],6):
        coords = np.indices((hi[0]-lo[0],hi[1]-lo[1],min(6,hi[2]-z))).reshape(3,-1).T+[lo[0],lo[1],z]
        pr,crop,layer = forward(coords,info,fit,model)
        x,y = pr.T
        keep = ((layer>=0)&(layer<=47)&(crop>=0).all(1)&(crop<=[500,200]).all(1)&
                (x>=1.5)&(x<253.5)&(y>=87.5)&(y<112.5))
        site = np.floor(pr[keep]+.5).astype(int)-[2,88]
        r = site[:,1]*252+site[:,0]
        depth = np.floor(crop[keep,1]/2+.5).astype(int)
        cells.append((r*SHAPE[1]+depth).astype("i4"))
        indices.append(np.ravel_multi_index(coords[keep].T,tomo.shape).astype("i4"))
    cell,voxel = np.concatenate(cells),np.concatenate(indices)
    values = tomo[np.unravel_index(voxel,tomo.shape)]
    assert np.isfinite(values).all()
    return cell,voxel,values,err

def compare(h,cell,values,inputs,cut,reference):
    ray,ok,linked,links,status = inputs
    def count(ids):
        return np.bincount(ids,minlength=np.prod(SHAPE)).reshape(SHAPE)
    total = count(cell)
    env = occupancy(total,count(cell[values>17.25]))
    valid = (values>17.25)&(values<cut)
    window = occupancy(total,count(cell[valid]))
    span,short,seed = edge_seeds(env,window,ray,ok,linked)
    n = np.bincount(ray[ok],minlength=len(span))
    runs = interval_ids(window)
    potential = window & (n[:,None]>0)
    starts = window & ~np.pad(window[:,:-1],((0,0),(1,0)))
    diag = dict(voxels=valid.sum(),rays=window.any(1).sum(),intervals=runs.max(),
                sampled=total.any(1).sum(),eligible_without_window=ok[~window.any(1)[ray]].sum(),
                seed_limit_bins=span[short].max(),seeds=seed.sum(),seed_rows=len(np.unique(ray[seed]//252)),
                short_rays=(short&(n>0)).sum(),long_rays=((span>0)&~short&(n>0)).sum(),
                short_mean=n[short&(n>0)].mean(),long_mean=n[(span>0)&~short&(n>0)].mean(),
                candidate_bins=potential.sum(),window_bins=window.sum(),
                multiple_runs=(ok & (starts.sum(1)[ray]>1)).sum())
    store(h,window=window,span=span,short=short,seed=seed,runs=runs)
    results = {}
    for name in ("population","direct"):
        g = h.create_group(name)
        cost = propagate(window,ray,ok,seed,links,status,name=="direct")
        assignment,num = resolve(cost,ray,SHAPE)
        results[name] = assignment
        p,z = np.nonzero(np.isfinite(cost))
        # Sparse alternatives, including all runners-up. No winner by tie break.
        store(g,assignment=assignment,count=num,peak=p,depth=z,cost=cost[p,z])
        reached = np.isfinite(cost).any(1)
        assert np.all(~reached|ok) and np.all(reached[seed])
        assert np.all(window[ray[p],z])
        alone = assignment>=0
        assert np.all(ray[assignment[alone]]==np.nonzero(alone)[0])
        nrun = np.bincount(p[(z==0)|~window[ray[p],z-1]],minlength=len(ok))
        assert np.array_equal(nrun>0,reached)
        unique = np.unique(assignment[alone])
        diag.update({name+"_"+k:v for k,v in dict(reached=reached.sum(),beyond_short=(reached&~short[ray]).sum(),
                     multi_interval=(nrun>1).sum(),one_interval=(nrun==1).sum(),unique_parents=len(unique),
                     alone=alone.sum(),competing=(num>1).sum(),unreached=(potential&(num==0)).sum(),
                     alone_voxels=(alone.ravel()[cell[valid]]).sum()).items()})
        if reference:
            base = reference[name]
            diag[name+"_stable"] = ((base>=0)&(base==assignment)).sum()
    a,b = results.values()
    diag.update(both_single=((a>=0)&(b>=0)).sum(),different_single=((a>=0)&(b>=0)&(a!=b)).sum(),
                newly_competing=((a>=0)&(b==-2)).sum(),direct_added=((a==-1)&(b>=0)).sum())
    return diag,results


def run(out):
    if out.parent!=ROOT/"results" or out.exists():
        raise ValueError("Choose a new local results directory")
    fit,info = read(FIT),read(COORDS)
    arrays = PCT/"v1/arrays.json"
    for path in (COORDS,arrays):
        assert digest(path)==fit["parents"][path.relative_to(ROOT).as_posix()]
    volume = PCT/"v1/tomo3.npy"
    assert volume.resolve(strict=True)==volume and volume.is_relative_to(ROOT)
    tomo = np.load(volume,mmap_mode="r")
    sha = hashlib.sha256()
    for i in range(0,tomo.shape[2],16):
        sha.update(tomo[:,:,i:i+16].tobytes(order="F"))
    assert sha.hexdigest()==read(arrays)["tomo3"]
    out.mkdir()
    rows = []
    reference = None
    with h5py.File(out/"rays.h5","x") as h:
        h.attrs.update(schema="s05-rays-1",shape_yxz=tomo.shape,depth_pitch_um=info["dy"]*2)
        parents,diag,inputs = projection(h.create_group("projection"))
        parents.update(tomo3=sha.hexdigest(),fit=digest(FIT),coordinates=digest(COORDS))
        print(diag,flush=True)
        for model,cuts in [("C",[42,40,44]),("wider",[42])]:
            cell,voxel,values,err = raster(tomo,info,fit,model)
            g = h.create_group(model)
            store(g,cell=cell,voxel=voxel,contrast=values)
            for cut in cuts:
                stats,results = compare(g.create_group(str(cut)),cell,values,inputs,cut,reference)
                rows.append(dict(model=model,cut=cut,roundtrip=err,**stats))
                if reference is None:
                    reference = results
                    for name in results:
                        rows[-1][name+"_stable"] = stats[name+"_alone"]
                print(model,cut,stats["seeds"],stats["population_reached"],stats["direct_reached"],flush=True)
    table(out/"checks.csv",rows)
    scripts = [Path(__file__).resolve(),SRC/"ray_assignment.py",SRC/"populations.py",SRC/"blind.py",
               SRC/"stack_geometry.py",*(ROOT/"experiments"/f"{name}.py" for name in
               ("build_populations","s05_ray_context","s05_panel","check_s05_panel","s05_noise"))]
    save(out/"rays.json",dict(**identity(),parents=parents,diagnostics=diag,
         code={file.name:digest(file) for file in scripts},
         outputs={name:digest(out/name) for name in ("rays.h5","checks.csv")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output.resolve())
