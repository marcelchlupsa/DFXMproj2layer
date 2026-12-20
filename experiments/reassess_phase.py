"""Stage 4C.4c replay and paired audit on the saved S05 material supports."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent))
from refine_phase import BASE, PREVIOUS, ROOT, SRC, SHAPE, resolve, propagate, runs
from s05_inclined import COORDS, FIT, PCT, PIXEL, pull, transform
from s05_ray_context import PITCH
from build_populations import digest, identity, read, save, store, table, verify
from dfxmproj2layer.phase_paths import chord_scores, phase_scores, scales


ARCHIVE = ROOT/"results/s05-4c4a-v1"
LEVELS = [.3,.4,.5,.6,.7]
NAMES = ("population","direct")


def historical_scorer(expected):
    source = subprocess.check_output(["git","show",
        "sudoku-method-groundwork1:src/dfxmproj2layer/phase_paths.py"], cwd=ROOT)
    if hashlib.sha256(source).hexdigest() != expected:
        raise ValueError("Historical scorer differs from the archived manifest")
    scope = {}
    exec(compile(source,"historical phase_paths.py","exec"),scope)
    return scope["phase_scores"]


def geometry(info, fit, section_shape):
    """Physical sampling at section 45 and arc length of a registered pixel-center ray."""
    pts = np.array([[199,549],[200,549],[199,550]])
    center,x,y = pull(info,fit,(pts-1.5)/4,np.full(3,45),"C")*PITCH
    x,y = x-center,y-center
    pitches = np.array([np.linalg.norm(y),np.linalg.norm(x)])
    area = np.linalg.norm(np.cross(x,y))
    x = PIXEL%256
    y = PIXEL//256
    heights = np.arange(48)
    xy = transform(np.c_[x,y][:,None,:],np.array(info["d"])[None,:],
                   info["tf"]["registered"],True)
    native = 4*xy[:,:,1]+1.5-549
    assert (np.diff(native,axis=1)>0).all()
    xyz = pull(info,fit,xy.reshape(-1,2),np.tile(heights,len(PIXEL)),"C").reshape(-1,48,3)
    t = np.c_[np.zeros(len(PIXEL)),np.cumsum(PITCH*np.linalg.norm(np.diff(xyz,axis=1),axis=2),axis=1)]
    boundaries = np.clip(2*np.arange(SHAPE[1]+1)-1,0,200)
    ray_arc = np.array([np.interp(boundaries,row,arc) for row,arc in zip(native,t)])
    assert tuple(section_shape)==(201,501)
    return pitches,area,np.diff(ray_arc,axis=1)


def intervals(window, step):
    starts = np.flatnonzero((window & ~np.pad(window[:,:-1],((0,0),(1,0)))).ravel())
    stops = np.flatnonzero((window & ~np.pad(window[:,1:],((0,0),(0,1)))).ravel())
    r,a = np.divmod(starts,SHAPE[1])
    _,b = np.divmod(stops,SHAPE[1])
    arc = np.c_[np.zeros(len(window)),np.cumsum(step,axis=1)]
    return r,a,b,arc[r,b+1]-arc[r,a]


def describe_change(delta):
    absolute = np.abs(delta)
    count = delta.size
    pos,neg = (delta>3e-7).sum(),(delta<-3e-7).sum()
    q = np.percentile(absolute,[50,90,95,99])
    signed = np.percentile(delta,[1,5,50,95,99])
    return dict(samples=count,changed=int(pos+neg),fraction=(pos+neg)/count,
                positive=int(pos),negative=int(neg),signed_mean=delta.mean(),
                signed_p01=signed[0],signed_p05=signed[1],signed_p50=signed[2],
                signed_p95=signed[3],signed_p99=signed[4],abs_mean=absolute.mean(),
                abs_p50=q[0],abs_p90=q[1],abs_p95=q[2],abs_p99=q[3],abs_max=absolute.max(),
                abs_p50_changed=np.median(absolute[absolute>3e-7]) if pos+neg else 0.)


def morphology(image,pitches):
    # Proxies use the historical bands, independent of either edge score.
    valid = np.isfinite(image)
    hard = (image>17.25)&(image<42)
    alpha = (image>=42)&(image<=52.75)
    face = ndi.generate_binary_structure(image.ndim,1)
    interface = (hard&ndi.binary_dilation(alpha,face)) | (alpha&ndi.binary_dilation(hard,face))
    exterior = valid&(image>=-12.5)&(image<=17.25)
    # Keep only exterior-band samples connected to a boundary of known data.
    exterior = ndi.binary_propagation(exterior&~ndi.binary_erosion(valid,face),
                                      structure=face,mask=exterior)
    near_surface = ndi.distance_transform_edt(~exterior,sampling=pitches)<=3.
    near_interface = ndi.distance_transform_edt(~interface,sampling=pitches)<=2.
    # Local small-radius beta proxy. This also captures isolated beta speckles.
    radius = ndi.distance_transform_edt(hard,sampling=pitches)
    local = tuple(2*int(np.ceil(2/p))+1 for p in pitches)
    thin = hard&(ndi.maximum_filter(radius,size=local)<=2.)
    return near_surface,near_interface,thin


def radial_strata(v,coords):
    y,x,z = coords
    band = (v>17.25)&(v<=52.75)
    n = np.bincount(z,band)
    cy,cx = [np.bincount(z,a*band)/np.maximum(n,1) for a in (y,x)]
    radius = PITCH*np.hypot(y-cy[z],x-cx[z])
    return {f"{lo}–{hi} µm": (radius>=lo)&(radius<hi)&(n[z]>.8*n.max())
            for lo,hi in [(0,20),(20,40),(40,60),(60,80),(80,400)]}


def score_audit(region, models, intensity, unit_size, units, morphology_masks, strata, out, lattice=None):
    diffs,counts,components = out
    near_surface,near_interface,thin = morphology_masks
    strata.update(all=np.isfinite(intensity), phase_range=(intensity>17.25)&(intensity<=52.75),
                  interface=near_interface, surface=near_surface, thin_beta_proxy=thin,
                  interior=(intensity>17.25)&(intensity<=52.75)&~near_surface&~near_interface,
                  lower_shoulder=(intensity>=41.5)&(intensity<42),
                  upper_shoulder=(intensity>=42)&(intensity<42.5))
    for model,old,new in models:
        delta = new.astype(float)-old
        for name,mask in strata.items():
            if mask.any():
                diffs.append(dict(region=region,model=model,stratum=name,
                                  **describe_change(delta[mask])))
        for level in ([.5] if model=="hard" else LEVELS):
            prev,now = old>=level,new>=level
            for name,mask in strata.items():
                before,after = (prev&mask).sum(),(now&mask).sum()
                counts.append(dict(region=region,model=model,stratum=name,level=level,
                    before=before,after=after,gain=(~prev&now&mask).sum(),
                    loss=(prev&~now&mask).sum(),before_physical=before*unit_size,
                    after_physical=after*unit_size,units=units))
            for version,support in [("original",prev),("corrected",now)]:
                if version=="corrected" and model in ("hard","soft"):
                    continue
                if lattice is not None:
                    shape,coords = lattice
                    volume = np.zeros(shape,bool)
                    volume[coords] = support
                    support = volume
                labels,n = ndi.label(support)
                size = np.bincount(labels[support],minlength=n+1)[1:]
                assert len(size)==n
                components.append(dict(region=region,model=model,level=level,version=version,
                    components=n,singletons=(size==1).sum(),largest=int(size.max(initial=0)),
                    p50=np.median(size) if n else 0,p95=np.percentile(size,95) if n else 0,
                    largest_physical=size.max(initial=0)*unit_size,units=units))


def seeds(window, ray, ok, linked, short):
    n = np.bincount(ray[ok],minlength=len(window))
    return ((n==1)&short&(runs(window)==1)&(window.sum(1)>=2))[ray]&linked&ok


def coverage(assignment, mask, voxel_count, prefix):
    total = voxel_count[mask].sum()
    selected = [voxel_count[mask & flag].sum() for flag in
                [assignment>=0,assignment==-2,assignment==-1]]
    assert sum(selected)==total
    out = {prefix+"_voxels":total}
    for key,n in zip(("single","competing","unresolved"),selected):
        out[prefix+"_"+key] = n
        out[prefix+"_"+key+"_fraction"] = n/total if total else ""
    return out


def propagation(f, old, h, models, step, previous):
    p,base = h["projection"],h["C/42"]
    ray,ok,groups = (p[k][:] for k in ("ray","eligible","population"))
    links = {k:v[:] for k,v in p["links"].items()}
    linked = np.zeros(len(ok),bool)
    for k in ("left","right"):
        linked[links[k][links["status"]==1]] = True
    initial,source,short = (base[k][:] for k in ("seed","window","short"))
    observed = np.broadcast_to((np.bincount(ray[ok],minlength=SHAPE[0])>0)[:,None],SHAPE)
    cell = h["C/cell"][:]
    rows,interval_rows = [],[]
    for model,before,after in models:
        versions = [("original",before),("corrected",after)] if model in ("edge","blend") else [("control",before)]
        for version,v in versions:
            g = f.require_group(model).create_group(version)
            scores = chord_scores(cell,v,SHAPE)
            store(g,score=scores)
            archived = version!="corrected"
            if archived:
                np.testing.assert_array_equal(scores,old[model+"/score"][:])
            for t in ([.5] if model=="hard" else LEVELS):
                target = g.create_group(str(t))
                nominal = scores>=t
                count = np.bincount(cell[v>=t],minlength=np.prod(SHAPE)).reshape(SHAPE)
                # Existing bin thresholds operate on the mean across all mapped centers.
                for mode in ("reselected","fixed"):
                    work = target.create_group(mode)
                    window = nominal.copy()
                    if mode=="fixed":
                        window[ray[initial]] &= source[ray[initial]]
                        seed = initial & window.any(1)[ray]
                    else:
                        seed = seeds(window,ray,ok,linked,short)
                        if archived:
                            np.testing.assert_array_equal(window,old[f"{model}/{t}/window"][:])
                            np.testing.assert_array_equal(seed,old[f"{model}/{t}/seed"][:])
                    r,a,b,length = intervals(window,step)
                    store(work,window=window,seed=seed,interval_ray=r,interval_start=a,
                          interval_end=b,interval_um=length)
                    stats = dict(model=model,version=version,level=t,mode=mode,intervals=len(r),
                        seed_pixels=len(np.unique(ray[seed])),seed_populations=len(np.unique(groups[seed])),
                        seeds_retained=(seed&initial).sum(),seeds_added=(seed&~initial).sum())
                    for label,use in [("all",np.ones(len(r),bool)),("observed",observed[r,0])]:
                        sizes = length[use]
                        interval_rows.append(dict(**stats,denominator=label,total_um=sizes.sum(),
                            intervals_selected=len(sizes),p10=np.percentile(sizes,10),p50=np.median(sizes),
                            p90=np.percentile(sizes,90),maximum=sizes.max()))
                    for method in NAMES:
                        cost = propagate(window,ray,ok,seed,links,links["status"],method=="direct")
                        assignment,num = resolve(cost,ray,SHAPE)
                        pk,z = np.nonzero(np.isfinite(cost))
                        if archived and mode=="reselected":
                            ref = old[f"{model}/{t}/{method}"]
                            for k,val in [("assignment",assignment),("peak",pk),("depth",z),("cost",cost[pk,z])]:
                                np.testing.assert_array_equal(val,ref[k][:])
                        if archived and mode=="fixed" and method=="direct" and model!="hard":
                            fixed = old[model+"/fixed"]
                            use = fixed["bottleneck"][:]>=np.float32(t)
                            np.testing.assert_array_equal(pk,fixed["peak"][:][use])
                            np.testing.assert_array_equal(z,fixed["depth"][:][use])
                            assert len(np.unique(pk))==previous["summary"][model][LEVELS.index(t)]
                        store(work.create_group(method),assignment=assignment,peak=pk,depth=z,cost=cost[pk,z])
                        rows.append(dict(**stats,method=method,reached=len(np.unique(pk)),
                            pixels=len(np.unique(ray[pk])),p05=len(np.unique(pk[ray[pk]==12*252+123])),
                            single_bins=(assignment>=0).sum(),competing_bins=(num>1).sum(),
                            unresolved_bins=(window&(num==0)).sum(),
                            unresolved_observed_bins=(window&observed&(num==0)).sum(),
                            **coverage(assignment,np.ones(SHAPE,bool),count,"region"),
                            **coverage(assignment,observed,count,"observed"),
                            **coverage(assignment,window,count,"ray_gated")))
            print(model,version,"propagation complete",flush=True)
    return rows,interval_rows

def setup():
    meta = verify(ARCHIVE,"phase")
    ray_meta = verify(BASE,"rays")
    depth_meta = verify(PREVIOUS,"depth")
    for key,folder,name in [("rays",BASE,"rays"),("depth",PREVIOUS,"depth")]:
        assert meta["parents"][key]==digest(folder/(name+".json"))
    for key,path in [("fit",FIT),("coordinates",COORDS)]:
        assert ray_meta["parents"][key]==digest(path)
    assert depth_meta["fit"]==ray_meta["parents"]["fit"]
    assert depth_meta["tomo"]==ray_meta["parents"]["tomo3"]==read(PCT/"v1/arrays.json")["tomo3"]
    for name,path in [("refine_phase.py",ROOT/"experiments/refine_phase.py"),
                      ("ray_assignment.py",SRC/"ray_assignment.py")]:
        assert digest(path)==meta["code"][name]
    return meta,ray_meta


def model_arrays(v,soft,before,after):
    return [("hard",(v>17.25)&(v<42),(v>17.25)&(v<42)),
            ("soft",soft,soft),("edge",before,after),
            ("blend",.5*(soft+before),.5*(soft+after))]


def run(out):
    if out.parent!=ROOT/"results" or out.exists():
        raise ValueError("Choose a fresh directory under results")
    meta,ray_meta = setup()
    old_phase = historical_scorer(meta["code"]["phase_paths.py"])
    out.mkdir()
    diffs,counts,components = [],[],[]
    with h5py.File(PREVIOUS/"depth.h5") as b,h5py.File(ARCHIVE/"phase.h5") as old, \
         h5py.File(BASE/"rays.h5") as h,h5py.File(out/"comparison.h5","x") as f:
        section = b["sheet/image"][:]
        np.testing.assert_array_equal(section,old["section45/contrast"][:])
        g = h["C"]
        v,voxel = g["contrast"][:],g["voxel"][:]
        assert len(np.unique(voxel))==len(voxel)
        np.testing.assert_array_equal(h["projection/pixel"][:],PIXEL)
        assert h["projection"].attrs["scan"]=="8.1"
        coords = np.unravel_index(voxel,h.attrs["shape_yxz"])
        local = tuple((a-a.min()).astype("i4") for a in coords)
        shape = tuple(a.max()+1 for a in local)
        volume = np.full(shape,np.nan,"f")
        volume[local] = v
        width = meta["width"]
        assert np.diff(scales(v))[0]/4==width==old.attrs["width"]
        info,fit = read(COORDS),read(FIT)
        pitches,area,step = geometry(info,fit,section.shape)
        f.attrs.update(schema="phase-paths-audit-1",width=width,pct_pitch_um=PITCH,
                       section_pitch_um=pitches,section_pixel_um2=area)
        store(f,ray_step_um=step)
        for region,image,grid,archive,pitch,physical in [
            ("section45",section,None,"section45",pitches,area),
            ("S05",volume,local,"voxels",(PITCH,)*3,PITCH**3),
        ]:
            sof,orig = old_phase(image,width)
            soft,after = phase_scores(image,width)
            if region=="S05":
                sof,orig,soft,after = [a[grid] for a in (sof,orig,soft,after)]
            archived_edge = old[archive+"/edge"][:]
            archived_soft = old[archive+"/soft"][:]
            error = float(np.max(abs(orig-archived_edge)))
            np.testing.assert_allclose(orig,archived_edge,atol=3e-7,rtol=0)
            soft_error = float(np.max(abs(sof-archived_soft)))
            np.testing.assert_allclose(sof,archived_soft,atol=3e-7,rtol=0)
            np.testing.assert_array_equal(soft,sof)
            orig,soft = archived_edge,archived_soft
            f.attrs[region+"_replay_max_error"] = error
            f.attrs[region+"_soft_replay_max_error"] = soft_error
            print(region,"historical replay maximum edge error",error,flush=True)
            masks = morphology(image,pitch)
            if region=="S05":
                masks = tuple(a[grid] for a in masks)
            store(f.create_group(region),soft=soft,edge_original=orig,edge_corrected=after,
                  interface=masks[1],surface=masks[0],thin_beta_proxy=masks[2])
            models = model_arrays(v if grid is not None else section,soft,orig,after)
            score_audit(region,models,v if grid is not None else section,physical,
                        "um3" if grid is not None else "um2",masks,
                        radial_strata(v,coords) if grid is not None else {},
                        (diffs,counts,components),(shape,grid) if grid is not None else None)
        rows,chords = propagation(f.create_group("rays"),old,h,models,step,meta)
    for name,items in [("scores",diffs),("classifications",counts),("components",components),
                       ("propagation",rows),("intervals",chords)]:
        table(out/(name+".csv"),items)
    files = ["comparison.h5","scores.csv","classifications.csv","components.csv","propagation.csv","intervals.csv"]
    save(out/"comparison.json",dict(**identity(),archived_scorer=meta["code"]["phase_paths.py"],
        parents={name:digest(path) for name,path in
                 [("phase",ARCHIVE/"phase.json"),("rays",BASE/"rays.json"),
                  ("depth",PREVIOUS/"depth.json"),("fit",FIT),("coordinates",COORDS)]},
        input_lineage=ray_meta["parents"],
        code={path.name:digest(path) for path in
              [Path(__file__).resolve(),SRC/"phase_paths.py",SRC/"ray_assignment.py"]},
        outputs={name:digest(out/name) for name in files}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    run(parser.parse_args().output.resolve())
