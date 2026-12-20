"""Paired cylinder experiment and common observation/scoring path for 4C.4d/e."""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.ndimage import label as regions
from scipy.optimize import linear_sum_assignment

sys.path.insert(0,str(Path(__file__).resolve().parent))
import partition_challenge as bench
from partition_challenge import (RUNS,SRC,U,V,D,SHAPE,store,table,save,verify,
                                 identity,digest,build,observe,orientations,overlap)
from dfxmproj2layer.cylinder import limits,clip_paths,solid_bounds,footprint
from dfxmproj2layer.grain_cube import contacts

METHODS = ("population","direct","hybrid")
TYPES = ("clean","empirical")
CUBE = [RUNS/"4c4b-beta-v1",RUNS/"4c4b-plates-v2"]
v,u = [a.ravel() for a in np.meshgrid(V,U,indexing="ij")]
VOLUME = np.pi*50**2*100


def setup():
    meta,base,noise,parents = bench.inputs()
    for folder in CUBE:
        ref = verify(folder,"challenge")
        assert ref["parents"]=={k:parents[k] for k in ref["parents"]}
        for name in ("ray_assignment.py","populations.py","blind.py","grain_cube.py"):
            assert digest(SRC/name)==ref["code"][name]
        if folder==CUBE[1]:
            for script in (Path(bench.__file__),SRC/"partition_cube.py"):
                assert digest(script)==ref["code"][script.name]
        parents[folder.name] = digest(folder/"challenge.json")
    draws = np.random.default_rng(4404).integers(len(noise),size=len(u))
    for folder in CUBE:
        with h5py.File(folder/"challenge.h5") as h:
            np.testing.assert_array_equal(h["noise_index"][:],draws)
            np.testing.assert_array_equal(h["grid"][:],base["phi_mu_deg"])
            for key,axis in zip(("U","V","D"),(U,V,D)):
                np.testing.assert_array_equal(h[key][:],axis)
    return meta,base,noise,parents,draws


def check_geometry(out,meta,base):
    extent,paths,c,grain,envelope = bench.geometry(meta,base)
    _,cells = build()
    cube = np.array([cell.volume for cell in cells])
    old_area = contacts(cells)[0]
    low,bounds,area = solid_bounds(cells,512,False)
    high,upper,upper_area = solid_bounds(cells,512,True)
    assert low.sum()<=VOLUME<=high.sum()
    assert (high.sum()-low.sum())/VOLUME<4e-5
    assert abs(low[0]-13500)<1e-7 and np.max(abs(area[0]-old_area[0]))<1e-7
    for width in bench.WIDTHS[1:]:
        np.testing.assert_array_equal(bench.pieces(bounds,width)["parent"],
                                      bench.pieces(upper,width)["parent"])
    # Independent midpoint volume on the original H,U,D raster.
    with h5py.File(RUNS/"3b5-v1/grains.h5") as src:
        x = src["centers_um"][:]
        disk = x[:,None]**2+x**2<=2500
        raster = np.bincount(src["labels"][:][:,disk].ravel(),minlength=15)*.5**3
    assert abs(raster.sum()/VOLUME-1)<.001
    assert np.max(abs(raster/(.5*(high+low))-1))<.01
    beta = meta["beta_deg"]
    a,b = limits(u,v,beta)
    clipped = clip_paths(paths,a,b)
    np.testing.assert_allclose(np.diff(clipped,axis=-1).sum(1).ravel(),b-a,atol=1e-8,rtol=0)
    support = envelope & (u[:,None]**2+D**2<=2500)
    counts = np.bincount(grain[support],minlength=len(cells))
    rays = (clipped[:,:,1]>clipped[:,:,0]+1e-8).sum(0)
    assert min(low)>0 and min(counts)>0 and min(rays)>0
    vol = (low+high)/2
    print("Cylindrical volumes, minimum depth samples and ray count",vol.round(1),min(counts),min(rays),flush=True)
    table(out/"parents.csv",[dict(parent=i,cube=cube[i],lower=low[i],upper=high[i],
        cylinder=vol[i],loss=cube[i]-vol[i],retention=vol[i]/cube[i],raster=raster[i],
        depth_samples=counts[i],rays=rays[i]) for i in range(15)])
    table(out/"contacts.csv",[dict(i=i,j=j,cube=old_area[i,j],lower=area[i,j],
        upper=upper_area[i,j],retained=area[i,j]/old_area[i,j])
        for i,j in zip(*np.nonzero(np.tril(old_area)))])
    return (extent,paths,c,grain,envelope,cube),(bounds,clipped,c,np.where(support,grain,-1),support,vol)


def tangency(out,meta,base):
    beta = meta["beta_deg"]
    c = np.cos(np.deg2rad(beta))
    rows = []
    for x in (46,48,48.5,49,49.5,49.9,49.99,50,50.25,51):
        for y in (0,48):
            a,b = limits(float(x),float(y),beta)
            for pitch in (2.,1.,.5):
                path,frac = footprint(x,y,pitch,beta,1024)
                check,_ = footprint(x,y,pitch,beta,4096)
                assert abs(check-path)<2e-4
                rows.append(dict(U=x,v=y,width=pitch,center=(b-a)/c,footprint=check,
                    error=abs(check-path),illuminated=frac,
                    isolated_center_peak_sigma=(b-a)/c*bench.GAIN/20,
                    isolated_mean_peak_sigma=check*bench.GAIN/20))
    table(out/"edge.csv",rows)


def grids(sine,cosine):
    return (v[:,None]+sine*D)/cosine


def intervals_from_lengths(length,parts,centers):
    active = length>1e-8
    keys = np.unique(centers,axis=0,return_inverse=True)[1].ravel()
    counts = np.zeros((len(length),len(centers)),np.int16)
    r,k = np.nonzero(active)
    np.add.at(counts,(r,keys[k]),1)
    return keys,(counts>0).sum(1)


def summarize(name, data, g, tag, centers, output, extras=None):
    truth,support,env,parts,length,total,c,vol,alpha,continuous = data
    ray,ok,seed,angles,short,pop = (g[k][:] for k in ("ray","eligible","seed","angle","short","group"))
    # Truth enters only after every propagation method has finished.
    keys,ntrue = intervals_from_lengths(length,parts,centers)
    npeak = np.bincount(ray,minlength=len(u))
    nok = np.bincount(ray[ok],minlength=len(u))
    labels,ncomp = regions(support.reshape(*SHAPE,-1))
    labels = labels.reshape(support.shape)
    seedr = ray[seed]
    hit = np.isin(labels,np.unique(labels[seedr][support[seedr]]))&support
    largest = length[seedr].argmax(1)
    mass = np.zeros((len(seedr),len(parts)))
    for i,key in enumerate(keys):
        mass[:,key] += length[seedr,i]
    target = mass.argmax(1)
    error = np.linalg.norm(angles[seed]-np.unique(centers,axis=0)[target],axis=1)
    good = error<=.1
    height = grids(np.sqrt(1-c*c),c)
    top = (v>0)&(total>0)&(total<continuous["horizontal"]/c-1e-7)
    bottom = (v<0)&(total>0)&(total<continuous["horizontal"]/c-1e-7)
    r,z = np.nonzero(support)
    truth_id = truth[r,z]
    available = np.zeros(len(r),bool)
    for i,ctr in enumerate(centers):
        seen = np.zeros(len(u),bool)
        seen[ray[ok&(np.linalg.norm(angles-ctr,axis=1)<=.1)]]=True
        select = truth_id==i
        available[select] = seen[r[select]]
    actual = length.sum(1)
    occupied = total>1e-8
    valid = actual>1e-8
    observed_length = support.sum(1)*.625/c
    case = dict(case=name,step=tag[0],noise=tag[1])
    intervals = continuous["runs"]
    multi = continuous["multi"]
    seed_types = np.where(top,1,np.where(bottom,2,0))
    if g.file.mode!="r":
        store(g.create_group("audit"),ntrue=ntrue,detected=npeak,eligible=nok,
          seed_class=seed_types[seedr],seed_parent=parts["parent"][largest],
          seed_correct=good,accessible=hit,angular_id=keys)
    for field,x in dict(horizontal=continuous["horizontal"],specimen=total,beta=actual,
                        intervals=intervals,contributors=ntrue,detected=npeak,eligible=nok).items():
        q = np.percentile(x[occupied],[0,10,50,90,100])
        output["distribution"].append(dict(**case,quantity=field,mean=x[occupied].mean(),
              minimum=q[0],p10=q[1],median=q[2],p90=q[3],maximum=q[4]))
    for kind,rays in {"cap+":top,"cap-":bottom,"side":seed_types==0,
                      "alpha":actual<total-1e-8}.items():
        candidates = rays&short&valid
        output["seeding"].append(dict(**case,source=kind,candidates=candidates.sum(),
              weak=(candidates&(nok==0)).sum(),seeds=rays[seedr].sum(),
              correct=good[rays[seedr]].sum()))
    sampled = np.bincount(truth_id,minlength=len(parts))
    nrays = (length>1e-8).sum(0)
    common = dict(**case,parents=len(np.unique(parts["parent"])),alpha=alpha,beta_fraction=1-alpha,
        pieces=len(parts),miss_rays=(nrays==0).sum(),miss_depth=((nrays>0)&(sampled==0)).sum(),
        occupied=occupied.sum(),beta_rays=valid.sum(),sample_volume=len(r)*2*2*.625/c,
        path_mae=np.abs(actual-observed_length)[occupied].mean(),path_max=np.abs(actual-observed_length).max(),
        multiray=multi.sum(),multi_share=multi.sum()/valid.sum(),
        short=short.sum(),short_no_peak=(short&valid&(nok==0)).sum(),
        short_no_beta=(short&~valid).sum(),seeds=len(seedr),seed_groups=len(np.unique(pop[seed])),
        true_parents=len(np.unique(parts["parent"][largest[good & (keys[largest]==target)]])),
        seed_signatures=len(np.unique(target[good])),
        mixed_seeds=(ntrue[seedr]>1).sum(),mixed_fraction=(ntrue[seedr]>1).mean() if len(seedr) else "",
        seed_accuracy=good.mean() if len(seedr) else "",side=(seed_types[seedr]==0).sum(),
        top=top[seedr].sum(),bottom=bottom[seedr].sum(),plate=(actual[seedr]<total[seedr]-1e-8).sum(),
        components=ncomp,geometric=hit.sum()/len(r),ceiling=available.mean())
    radius = np.hypot(u[r],D[z])
    wall = (50-np.maximum(abs(u[r]),abs(D[z]))) if name.startswith("cube") else 50-radius
    surface = np.minimum(wall,50-abs(height[r,z]))
    bins = dict(radius=(radius,[20,40]),surface=(surface,[5,15]),
                horizontal=(continuous["horizontal"][r],[30,60,90]),inclined=(total[r],[10,30,60,90]),
                contributors=(ntrue[r],[2,3,5]),eligible=(nok[r],[1,2,3,5]),
                intervals=(intervals[r],[2,3,5]),parent_volume=(vol[parts["parent"][truth_id]],[20000,60000,90000]))
    for method in METHODS:
        node = g[method]
        assign,component = node["assignment"][:],node["component"][:]
        selected = assign>=0
        assert (selected== (component>=0)).all() and not (selected&~support).any()
        np.testing.assert_array_equal(np.nonzero(selected)[0],ray[assign[selected]])
        errors = np.linalg.norm(angles[assign[selected]]-centers[truth[selected]],axis=1)
        right = np.zeros_like(support)
        right[selected] = errors<=.1
        best,frag,merge = overlap(truth,component,len(parts))
        if g.file.mode!="r":
            store(node.create_group("evaluation"),iou=best,fragments=frag,merges=merge,
              correct=right,error_deg=errors)
        hit_face = selected[:,1:]&selected[:,:-1]
        boundary = support[:,1:]&support[:,:-1]&(truth[:,1:]!=truth[:,:-1])
        split = hit_face&(component[:,1:]!=component[:,:-1])
        both = right[:,1:]&right[:,:-1]
        # Localize on the same ray, one-to-one within one D bin.
        distances = []
        for idx in np.flatnonzero(boundary.any(1)&split.any(1)):
            true_edges = np.flatnonzero(boundary[idx])
            predicted = np.flatnonzero(split[idx])
            dist = abs(true_edges[:,None]-predicted)*.625/c
            i,j = linear_sum_assignment(np.where(dist<=.625/c,dist,1e6))
            distances.extend(dist[i,j][dist[i,j]<=.625/c])
        values = dict(**case,method=method)
        for key,(x,edges) in bins.items():
            ids = np.digitize(x,edges)
            for i in np.unique(ids):
                use = ids==i
                output["spatial"].append(dict(**values,axis=key,lower=([0]+edges)[i],
                    upper=(edges+["inf"])[i],samples=use.sum(),coverage=selected[r,z][use].mean(),
                    correct=right[r,z][use].mean(),accessible=hit[r,z][use].mean()))
        row = dict(**common,method=method,assigned=selected.sum(),coverage=selected.sum()/len(r),
            precision=(errors<=.1).mean() if len(errors) else "",correct=right.sum()/len(r),
            unreached=(support&(assign==-1)).sum()/len(r),competing=(assign==-2).sum()/len(r),
            reached=(support&(assign!=-1)).sum()/len(r),err50=np.median(errors) if len(errors) else "",
            err90=np.percentile(errors,90) if len(errors) else "",mean_iou=best.mean(),
            found25=(best>=.25).sum(),found=(best>=.5).sum(),fragmented=(frag>1).sum(),merges=(merge>1).sum(),
            interfaces=boundary.sum(),both=(boundary&hit_face).sum(),distinct=(boundary&split&both).sum(),
            missed=(boundary&hit_face&~split).sum(),false=(split&~boundary).sum(),
            located=len(distances),location_mae=np.mean(distances) if distances else "",
            multi_correct=right[multi].sum()/max(1,support[multi].sum()),
            multi_coverage=selected[multi].sum()/max(1,support[multi].sum()))
        if extras:
            row.update(extras(method,component,assign,right,hit,seedr,keys))
        output["scores"].append(row)

def planar(geometry,width,cylinder):
    extent,paths,c,grain,env,vol = geometry
    parts = bench.pieces(extent,width)
    length = bench.intersect(paths,parts,c)
    truth = np.full(env.shape,-1,"i4")
    for i,(parent,_,lo,hi) in enumerate(parts):
        truth[(grain==parent)&(D>=lo)&(D<hi)] = i
    support = env.copy()
    if width:
        support &= D%(2*width)>=width
    np.testing.assert_array_equal(truth>=0,support)
    a,b = paths.transpose(2,0,1)
    total = (b-a).sum(1)/c
    first = np.where(b>a,a,np.inf).min(1)
    last = np.where(b>a,b,-np.inf).max(1)
    def primitive(x):
        if not width:
            return x
        return width*np.floor(x/(2*width))+np.maximum(0,x%(2*width)-width)
    hit = total>0
    np.testing.assert_allclose(length[hit].sum(1)*c,primitive(last[hit])-primitive(first[hit]),
                               atol=1e-8,rtol=0)
    counts = np.array([np.sum(length[:,parts["band"]==j]>1e-8,axis=1)
                       for j in np.unique(parts["band"])])
    continuous = dict(horizontal=2*np.sqrt(2500-u*u) if cylinder else np.full_like(u,100),
                      runs=(counts>0).sum(0),multi=(counts>1).any(0))
    # Opposite half periods exchange alpha and beta under inversion.
    fraction = .5 if width else 0.
    np.testing.assert_allclose(length.sum()/total.sum(),1-fraction,atol=1e-10,rtol=0)
    return truth,support,env,parts,length,total,c,vol,fraction,continuous


def forward(length,centers,base):
    grid = base["phi_mu_deg"]
    r2 = ((grid[None]-centers[:,:,None,None])**2).sum(1)
    templates = np.exp(-4*np.log(2)*r2/.34**2).reshape(len(centers),-1)
    templates /= templates.sum(1,keepdims=True)
    clean = length@templates
    np.testing.assert_allclose(clean.sum(1),length.sum(1),atol=1e-9,rtol=0)
    return clean*(bench.GAIN/(20*base["profiles"][0].max())),templates


def simulate(f,name,data,steps,base,noise,draws,output,extras=None,archive=None,replay=False):
    truth,support,env,parts,length,total,c,vol,alpha,cont = data
    root = f.create_group(name)
    store(root,parts=parts,truth=truth,length=length,support=support,envelope=env,total=total,**cont)
    root.attrs.update(alpha=alpha)
    for step in steps:
        centers = orientations(base["centers_deg"],parts,step)
        trial = root.create_group(str(step))
        store(trial,centers=centers)
        if archive is None or replay:
            signal,templates = forward(length,centers,base)
            if archive is None:
                store(trial,templates=templates)
        if archive is not None:
            ref = archive[name[4:]+"/"+str(step)]
            np.testing.assert_array_equal(ref["centers"][:],centers)
            np.testing.assert_array_equal(ref.parent["truth"][:],truth)
            np.testing.assert_array_equal(ref.parent["length"][:],length)
        for kind in TYPES:
            g = trial.create_group(kind)
            if archive is None or (replay and kind=="empirical"):
                image = signal if kind=="clean" else signal+noise[draws].reshape(signal.shape)
                observe(g,image,base["phi_mu_deg"],support,env)
                if archive is not None:
                    for key in ["ray","angle","seed","eligible","short","group"]+[
                            m+"/assignment" for m in METHODS]:
                        np.testing.assert_array_equal(g[key][:],ref[kind][key][:])
                    print("Cube observation and assignment replay passed",flush=True)
            else:
                # Archive stays read-only. Use original observations and assignments.
                g = ref[kind]
            if archive is None:
                inputs = f.require_group("inputs/"+name+"/"+str(step)+"/"+kind)
                for key in ("grid","U","V","D"):
                    inputs[key] = f[key]
                for key in ("support","envelope"):
                    inputs[key] = root[key]
                for key in ("ray","profiles","angle","eligible","group","edges","short","seed"):
                    inputs[key] = g[key]
            summarize(name,data,g,(step,kind),centers,output,extras)
            row = output["scores"][-1]
            print(name,step,kind,row["seeds"],round(row["correct"],5),flush=True)


def initialize(f,meta,base,draws):
    f.attrs.update(schema="cylinder-1",beta_deg=meta["beta_deg"],snr20=bench.GAIN)
    store(f,U=U,V=V,D=D,grid=base["phi_mu_deg"],noise_index=draws)
    return dict(scores=[],spatial=[],distribution=[],seeding=[])


def finish(out,output,parents,pilot,extra=()):
    for name,rows in output.items():
        table(out/(name+".csv"),rows)
    scripts = [Path(__file__),Path(bench.__file__),*extra,*(SRC/(x+".py") for x in
               ("cylinder","partition_cube","grain_cube","ray_assignment","blind","populations"))]
    save(out/"study.json",dict(**identity(),parents=parents,pilot=pilot,
         code={p.name:digest(p) for p in scripts},outputs={p.name:digest(p) for p in out.iterdir()}))


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--pilot",action="store_true")
    args = parser.parse_args()
    out = args.out.resolve()
    if out.parent!=RUNS or out.exists():
        raise ValueError("New directory under results/synthetic required")
    out.mkdir()
    return out,args.pilot


def run(out,pilot):
    meta,base,noise,parents,draws = setup()
    cube,cyl = check_geometry(out,meta,base)
    tangency(out,meta,base)
    with h5py.File(out/"study.h5","x") as f:
        output = initialize(f,meta,base,draws)
        for w in ((0.,6.25) if pilot else bench.WIDTHS):
            steps = (0.,) if pilot or not w else bench.STEP
            with h5py.File(CUBE[int(bool(w))]/"challenge.h5","r") as ref:
                simulate(f,"cube"+str(w),planar(cube,w,False),steps,base,noise,draws,
                         output,archive=ref,replay=pilot and not w)
            simulate(f,"cyl"+str(w),planar(cyl,w,True),steps,base,noise,draws,output)
    finish(out,output,parents,pilot)


if __name__=="__main__":
    run(*arguments())
