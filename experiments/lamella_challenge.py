"""4C.4e. Geometric controls, exact interval census and unchanged blind reconstruction."""
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.ndimage import label

sys.path.insert(0,str(Path(__file__).resolve().parent))
import cylinder_challenge as study
from cylinder_challenge import RUNS,SRC,SHAPE,D,u,v,store,build,verify,digest,limits
from dfxmproj2layer.lamella import Plates,topology,sample,trace,independent_lengths

CASES = {
    "H30": Plates(30), "Hm30": Plates(-30), "H60": Plates(60),
    "Hm60": Plates(-60), "grazing": Plates(-71),
    "U30": Plates(30,"DU"), "U60": Plates(60,"DU"),
    "short": Plates(spans=((-100.,-19.3),)),
    "aligned": Plates(spans=((-100.,.7),)),
    "staggered": Plates(spans=((-100.,.7),(-.7,100.))),
    "island": Plates(single=True,spans=((-19.3,19.3),),height=20.3),
    "tilted": Plates(30,spans=((-100.,.7),)),
    "tiltAlt": Plates(30,spans=((-100.,.7),(-.7,100.))),
    "slot": Plates(single=True,spans=((-100.,48.6),)),
    "thin": Plates(60,"DU",width=1.25,single=True,origin=.15),
}


def census(segments,n):
    """Map positive-length intersections to ordered beta runs and parent transitions."""
    r,k,p = (segments[i] for i in ("ray","run","piece"))
    start = np.r_[True,(r[1:]!=r[:-1])|(k[1:]!=k[:-1])]
    change = ~start & np.r_[False,p[1:]!=p[:-1]]
    run_id = start.cumsum()-1
    count = np.bincount(run_id[change],minlength=start.sum())+1
    runs = np.bincount(r[start],minlength=n)
    several = np.bincount(r[change],minlength=n)>0
    return runs,several,count,run_id,change


def connectivity(support,physical):
    """Distinguish lost continuous paths from sampled links between separate regions."""
    sampled,n = label(support.reshape(*SHAPE,-1))
    sampled = sampled.reshape(support.shape)
    pairs = np.unique(np.c_[physical[support],sampled[support]],axis=0)
    joined = (np.unique(pairs[:,1],return_counts=True)[1]>1).sum()
    broken = (np.unique(pairs[:,0],return_counts=True)[1]>1).sum()
    return sampled,joined,broken


def zones(spec,local):
    # Distances to the rectangular solid and to the finite tangent faces.
    near = np.zeros_like(local[0],bool)
    tips = near.copy()
    for bounds in spec.intervals():
        gaps = [np.maximum(np.maximum(l-x,x-r),0)**2
                for x,(l,r) in zip(local,np.reshape(bounds,(3,2)))]
        dist = sum(gaps)
        near |= dist<=4.
        for i in (1,2):
            for edge in bounds[2*i:2*i+2]:
                if abs(edge)<80:
                    tips |= dist-gaps[i]+(local[i]-edge)**2<=4.
    return near,tips


def bypass_labels(spec,local,support):
    # Diagnostic barrier at each finite end plane. Never passed to propagation.
    box = np.zeros_like(local[0],int)
    for x,edges in zip(local[1:],spec.edges[1:]):
        box = box*(len(edges)+1)+np.searchsorted(edges,x)
    labels = np.zeros_like(box)
    for i in np.unique(box):
        ids,_ = label(((box==i)&support).reshape(*SHAPE,-1))
        use = ids.ravel()>0
        labels.ravel()[use] = ids.ravel()[use]+labels.max()
    return labels


def cross_gap(support,truth,parts):
    """Samples bracketing each sampled alpha gap on a single ray."""
    i,j = np.nonzero(support)
    a = np.flatnonzero((np.diff(i)==0)&(np.diff(j)>1))
    l,r = (i[a],j[a]),(i[a],j[a+1])
    same = truth[l]==truth[r]
    inherited = parts["parent"][truth[l]]==parts["parent"][truth[r]]
    return l,r,same,inherited


def verified_paths(component,truth,correct,left,right,eligible):
    """Require a connected path of correct samples within one true and predicted piece."""
    pairs = np.c_[truth[left],component[left]]
    count = 0
    for piece,group in np.unique(pairs[eligible],axis=0):
        mask = (truth==piece)&(component==group)&correct
        ids = label(mask.reshape(*SHAPE,-1))[0].reshape(mask.shape)
        a,b = ids[left],ids[right]
        count += np.count_nonzero(eligible&(a>0)&(a==b))
    return count


def analyze(spec,geometry,cells,beta):
    _,paths,c,grain,env,vol = geometry
    parts,lookup,bounds,num = topology(spec,cells)
    h = study.grids(np.sqrt(1-c*c),c)
    xyz = np.array(np.broadcast_arrays(D,u[:,None],h))
    truth,local = sample(spec,lookup,grain,xyz)
    support = truth>=0
    lo,hi = limits(u,v,beta)
    total = (hi-lo)/c
    length,segments = trace(spec,paths,(u,v),c,lookup,parts)
    check = independent_lengths(spec,lo,hi,u,v,c)
    np.testing.assert_allclose(length.sum(1),check,atol=1e-8,rtol=0)
    assert (length[np.nonzero(support)[0],truth[support]]>0).all()
    if not spec.single and spec.spans==((-100.,100.),):
        assert bounds[0]<=.5<=bounds[1]
    runs,multi,counts,run_ids,changes = census(segments,len(u))
    physical = np.where(support,parts["region"][truth],0)
    _,joined,broken = connectivity(support,physical)
    near,tips = zones(spec,local)
    barrier = bypass_labels(spec,local,support)
    left,right,wrap,inherited = cross_gap(support,truth,parts)
    ray = segments["ray"]
    piece = segments["piece"]
    # Mark sampled beta points belonging to genuinely multi-parent intervals.
    many = np.zeros_like(support)
    for i in np.flatnonzero(counts[run_ids]>1):
        many[ray[i]] |= (D>=segments["lo"][i])&(D<segments["hi"][i])
    many &= support
    cont = dict(horizontal=2*np.sqrt(2500-u*u),runs=runs,multi=multi,segments=segments,
                region=physical,near=near,tips=tips,inside_multi=many,normal=spec.axes[0],
                boxes=np.array(list(spec.intervals())),grain=grain)
    data = truth,support,env,parts,length,total,c,vol,bounds.mean(),cont
    pairs = (parts["region"][truth[left]]!=parts["region"][truth[right]])
    metrics = dict(alpha_min=bounds[0],alpha_max=bounds[1],regions=num,
        sampled_joins=joined,sampled_breaks=broken,region_misses=num-len(np.unique(physical[support])),
        split_parents=(np.bincount(parts["parent"],minlength=15)>1).sum(),
        interval_count=len(counts),multi_intervals=(counts>1).sum(),multi_fraction=(counts>1).mean(),
        internal_transitions=changes.sum(),sampled_gaps=len(wrap),wrap_pairs=wrap.sum(),
        separated_pairs=pairs.sum(),separate_same_parent=(~wrap&inherited).sum(),
        near_n=(near&support).sum(),tip_n=(tips&support).sum(),many_n=many.sum())
    def extra(method,component,assignment,correct,hit,seeds,keys):
        def rate(mask,field=correct):
            region = support&mask
            return field[region].mean() if region.any() else ""
        # Was connectivity actually recovered? Same angular signature is insufficient.
        connected = (component[left]>=0)&(component[left]==component[right])
        accurate = correct[left]&correct[right]
        sig = keys[piece]
        ids = np.unique(np.c_[ray,sig,run_ids],axis=0)
        rs,rep = np.unique(ids[:,:2],axis=0,return_counts=True)
        repeat = len(np.unique(rs[rep>1,0]))
        open_ids = np.unique(barrier[seeds][support[seeds]])
        bypass = hit&~np.isin(barrier,open_ids)
        sel = assignment>=0
        # Count false adjacent joins between disconnected physical regions.
        bridges = false = right_false = 0
        for axis in range(3):
            x,y,z = (np.moveaxis(a.reshape(*SHAPE,-1),axis,0)
                     for a in (physical,component,correct))
            edge = (x[1:]*x[:-1]>0)&(x[1:]!=x[:-1])
            bad = edge&(y[1:]>=0)&(y[1:]==y[:-1])
            bridges += edge.sum()
            false += bad.sum()
            right_false += (bad&z[1:]&z[:-1]).sum()
        return dict(**metrics,shared_angles=(np.unique(keys,return_counts=True)[1]>1).sum(),
            repeat_rays=repeat,repeat_share=repeat/(runs>0).sum(),
            multi_inside=rate(many),many_coverage=rate(many,sel),other_correct=rate(~many),
            near_correct=rate(near),near_coverage=rate(near,sel),tip_correct=rate(tips),
            tip_coverage=rate(tips,sel),bypass=bypass.sum()/support.sum(),bypass_correct=rate(bypass),
            wrap_joined=(wrap&connected).sum(),wrap_recovered=(wrap&connected&accurate).sum(),
            wrap_path=verified_paths(component,truth,correct,left,right,wrap&connected&accurate),
            separate_correct=(~wrap&inherited&accurate).sum(),
            wrong_joins=(~wrap&connected).sum(),wrong_angular_ok=(~wrap&connected&accurate).sum(),
            bridge_edges=bridges,false_bridge=false,false_bridge_correct=right_false)
    return data,extra


def run(out,pilot):
    meta,base,noise,parents,draws = study.setup()
    control = RUNS/"4c4d-cylinder-v1"
    ref = verify(control,"study")
    for file in [Path(study.__file__),SRC/"cylinder.py"]:
        assert ref["code"][file.name]==digest(file)
    parents["4c4d"] = digest(control/"study.json")
    _,geometry = study.check_geometry(out,meta,base)
    _,cells = build()
    with h5py.File(out/"study.h5","x") as f:
        output = study.initialize(f,meta,base,draws)
        f.attrs["schema"] = "lamella-1"
        for name,spec in CASES.items():
            if pilot and name not in ("tiltAlt","slot","thin"):
                continue
            data,extra = analyze(spec,geometry,cells,meta["beta_deg"])
            steps = study.bench.STEP if name in ("H30","U60") else (0.,)
            study.simulate(f,name,data,steps,base,noise,draws,output,extra)
            row = output["scores"][-1]
            print(name,"physical/sampled",row["regions"],row["components"],
                  "wrap pairs",row["wrap_pairs"],"bridge edges",row["bridge_edges"],flush=True)
            if name=="slot":
                assert row["regions"]==1 and row["sampled_breaks"]==1
            if name=="thin":
                assert row["regions"]==2 and row["sampled_joins"]>0
    study.finish(out,output,parents,pilot,(Path(__file__),SRC/"lamella.py"))


if __name__=="__main__":
    run(*study.arguments())
