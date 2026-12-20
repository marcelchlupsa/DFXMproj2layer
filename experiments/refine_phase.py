"""4C.4a. Compare PCT segmentation without scoring on layer observations."""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_inclined import (ROOT,SRC,SHAPE,PREVIOUS,verify,read,digest,identity,store,save,table,
                          propagate,resolve)
from dfxmproj2layer.phase_paths import reference,scales,phase_scores,chord_scores,runs

BASE = ROOT/"results/s05-4c-v2"


def analyze(g,rays,score,threshold,mode):
    p = rays["projection"]
    base = rays["C/42"]
    r,ok = p["ray"][:],p["eligible"][:]
    links = {k:v[:] for k,v in p["links"].items()}
    window = (score>=threshold)
    # Keep the historical outer span and the angular eligibility fixed.
    short = base["short"][:]
    npeak = np.bincount(r[ok],minlength=len(window))
    linked = np.zeros(len(ok),bool)
    for k in ("left","right"):
        linked[links[k][links["status"]==1]] = True
    eligible = (npeak==1)&short&(runs(window)==1)&(window.sum(1)>=2)
    seed = eligible[r]&linked&ok
    if mode=="hard":
        np.testing.assert_array_equal(window,base["window"][:])
        np.testing.assert_array_equal(seed,base["seed"][:])
    stats = dict(method=mode,threshold=threshold,rays=window.any(1).sum(),intervals=runs(window).sum(),
                 one_run=(runs(window)==1).sum(),bins=window.sum(),seeds=seed.sum(),
                 reference_seeds_lost=(base["seed"][:]&~seed).sum(),
                 missing=ok[~window.any(1)[r]].sum(),p05_runs=runs(window)[12*252+123])
    store(g,window=window,seed=seed)
    for name in ("population","direct"):
        cost = propagate(window,r,ok,seed,links,links["status"],name=="direct")
        a,num = resolve(cost,r,SHAPE)
        k,z = np.nonzero(np.isfinite(cost))
        ref = base[name+"/assignment"][:]
        if mode=="hard":
            np.testing.assert_array_equal(a,ref)
        store(g.create_group(name),assignment=a,peak=k,depth=z,cost=cost[k,z])
        hit = np.isfinite(cost).any(1)
        stats.update({name+"_"+key:value for key,value in dict(
            reached=hit.sum(),long=(hit&~short[r]).sum(),single=(a>=0).sum(),competing=(num>1).sum(),
            retained=((ref>=0)&(ref==a)).sum(),p05=hit[r==12*252+123].sum()).items()})
    return stats


def distributions(v,coords):
    # Radius relative to the per-z centroid of the 17.25–52.75 band.
    y,x,z = coords
    cls = reference(v)
    inside = (cls==2)|(cls==3)
    n = np.bincount(z,inside)
    cy,cx = [np.bincount(z,a*inside)/np.maximum(n,1) for a in (y,x)]
    radius = .65*np.hypot(y-cy[z],x-cx[z])
    # Exclude tapering z coverage where the strip intercepts only a small cap.
    sel = n[z]>.80*n.max()
    result = []
    for lo,hi in [(0,20),(20,40),(40,60),(60,80),(80,200)]:
        use = sel&(radius>=lo)&(radius<hi)
        m = use&inside
        result.append(dict(radius_start=lo,radius_stop=hi,voxels=use.sum(),
                           band=m.sum(),low=(use&(cls==0)).sum(),high=(use&(cls==4)).sum(),
                           beta_share=(cls[m]==2).mean() if m.any() else "",
                           **(dict(zip(["mode_low","mode_high"],scales(v[m]))) if m.sum()>500 else {})))
    return result


def figure(path,section,soft,edge,hist,stats):
    fig,axes = plt.subplots(2,3,figsize=(15,8),layout="constrained")
    fig.suptitle("PCT material evidence    /    Can edges resolve the overlap near 42?",fontsize=18,weight="bold")
    palette = ListedColormap(["#623887","#e4e9ef","#006f72","#f0be56","#cd513c"])
    for ax,img,title,cmap,lo,hi in [
        (axes[0,0],section,"A    Registered section 45","gray",20,53),
        (axes[0,1],reference(section),"B    Five visual reference bands",palette,0,4),
        (axes[1,0],soft,"D    Soft β score","viridis",0,1),
        (axes[1,1],edge,"E    Edge-based β score","viridis",0,1)]:
        im=ax.imshow(img,aspect="auto",interpolation="nearest",cmap=cmap,vmin=lo,vmax=hi)
        ax.set(xlabel="Native crop column",ylabel="Native depth row")
        ax.set_title(title,loc="left",weight="bold")
        if ax is axes[0,1]:
            from matplotlib.patches import Patch
            ax.legend(handles=[Patch(color=c,label=t) for c,t in zip(palette.colors,
                      ["Low tail","Exterior","β","α","High tail"])],loc="lower center",
                      framealpha=.95,ncol=5,fontsize=8,columnspacing=.6,handlelength=1)
        else:
            fig.colorbar(im,ax=ax,shrink=.8)
    ax=axes[0,2]
    for key,(counts,edges) in hist.items():
        ax.stairs(counts/counts.sum(),edges,label=key,lw=2)
    ax.axvspan(40,44,alpha=.1,color="#192447")
    ax.axvline(42,color="k",ls=":")
    ax.set(xlabel="Grayscale",ylabel="Fraction within plotted band")
    ax.set_title("C    Contrast distributions",loc="left",weight="bold")
    ax.legend(frameon=False)
    ax=axes[1,2]
    for name,c in zip(("soft","edge","blend"),("#29739b","#cb6330","#087464")):
        data=[s for s in stats if s["method"]==name]
        ax.plot([s["threshold"] for s in data],[s["direct_reached"] for s in data],"o-",label=name,color=c)
    ax.axhline(stats[0]["direct_reached"],ls=":",color="k",label="historical")
    ax.set(xlabel="Minimum mean β score per bin",ylabel="Eligible peaks reached")
    ax.set_title("F    S05 direct propagation",loc="left",weight="bold")
    ax.legend(frameon=False)
    fig.savefig(path,dpi=155)
    plt.close(fig)


def run(out):
    if out.parent!=ROOT/"results" or out.exists():
        raise ValueError("New local output required")
    meta=verify(BASE,"rays")
    previous=verify(PREVIOUS,"depth")
    assert meta["parents"]["tomo3"]==previous["tomo"]
    out.mkdir()
    with h5py.File(PREVIOUS/"depth.h5") as h:
        section=h["sheet/image"][:]
    stats=[]
    with h5py.File(BASE/"rays.h5") as h,h5py.File(out/"phase.h5","x") as f:
        g=h["C"]
        v,cell=g["contrast"][:],g["cell"][:]
        coords=np.unravel_index(g["voxel"][:],h.attrs["shape_yxz"])
        local=tuple((a-a.min()).astype("i4") for a in coords)
        vol=np.full(tuple(a.max()+1 for a in local),np.nan,"f")
        vol[local]=v
        assert np.isfinite(vol).sum()==len(v)
        radial=distributions(v,coords)
        table(out/"radius.csv",radial)
        modes=scales(v)
        width=(modes[1]-modes[0])/4
        f.attrs.update(schema="phase-paths-1",width=width)
        soft,edge=phase_scores(vol,width)
        soft,edge=soft[local],edge[local]
        ss,ee=phase_scores(section,width)
        store(f.create_group("section45"),contrast=section,soft=ss,edge=ee)
        store(f.create_group("voxels"),classes=reference(v),soft=soft,edge=edge)
        hist={}
        summary={}
        for key,a in [("S05",v),("Section 45",section)]:
            hist[key]=np.histogram(a,bins=np.arange(32,53,.5))
            summary[key]=dict(bands=np.bincount(reference(a)[np.isfinite(a)],minlength=5),modes=scales(a),
                              shoulder=((a>=42)&(a<42.5)).sum(),below=((a>=41.5)&(a<42)).sum())
        for name,w in [("hard",(v>17.25)&(v<42)),("soft",soft),("edge",edge),("blend",.5*(soft+edge))]:
            group=f.create_group(name)
            score=chord_scores(cell,w,SHAPE)
            store(group,score=score)
            for t in ([.5] if name=="hard" else [.3,.4,.5,.6,.7]):
                stats.append(analyze(group.create_group(str(t)),h,score,t,name))
                print(name,t,stats[-1]["seeds"],stats[-1]["direct_reached"],flush=True)
        for name in ("soft","edge","blend"):
            # Best bottleneck level attained along a path, keeping original seeds.
            # Require contact with their original depth support to avoid teleportation.
            root=f[name]
            p=h["projection"]
            r,ok=p["ray"][:],p["eligible"][:]
            links={k:v[:] for k,v in p["links"].items()}
            base=h["C/42"]
            seed=base["seed"][:]
            orig=base["window"][:]
            best=np.zeros((len(r),SHAPE[1]),"f")
            for t in [.3,.4,.5,.6,.7]:
                window=root[str(t)+"/window"][:]
                # Limit the source rays to their overlap with original bins.
                window[r[seed]] &= orig[r[seed]]
                cost=propagate(window,r,ok,seed,links,links["status"],True)
                best[np.isfinite(cost)]=t
            k,z=np.nonzero(best)
            store(root.create_group("fixed"),peak=k,depth=z,bottleneck=best[k,z])
            summary[name]=[int((best.max(1)>=t).sum()) for t in [.3,.4,.5,.6,.7]]
    table(out/"propagation.csv",stats)
    figure(out/"phase.png",section,ss,ee,hist,stats)
    files=["phase.h5","propagation.csv","radius.csv","phase.png"]
    save(out/"phase.json",dict(**identity(),summary=summary,width=width,
        parents=dict(rays=digest(BASE/"rays.json"),depth=digest(PREVIOUS/"depth.json")),
        code={p.name:digest(p) for p in [Path(__file__).resolve(),SRC/"phase_paths.py",SRC/"ray_assignment.py"]},
        outputs={k:digest(out/k) for k in files}))
    print(summary)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    run(parser.parse_args().out.resolve())
