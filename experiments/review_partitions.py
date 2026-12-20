"""Independent checks and paired comparisons on frozen 4C.4a/b outputs."""
import argparse
from pathlib import Path
import sys
import csv

import h5py
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_inclined import ROOT,SRC,digest,verify,store,table,identity,save
from dfxmproj2layer.partition_cube import overlap

RUNS=ROOT/"results/synthetic"
METHODS=["population","direct","hybrid"]


def checks(f,source,rows,summary,slices):
    u,v,d=f["U"][:],f["V"][:],f["D"][:]
    s,c=np.sin(np.deg2rad(f.attrs["beta_deg"])),np.cos(np.deg2rad(f.attrs["beta_deg"]))
    h=(np.repeat(v,len(u))[:,None]+d*s)/c
    np.testing.assert_array_equal(abs(h)<50,f["envelope"][:])
    with (source/"scores.csv").open() as stream:
        saved=list(csv.DictReader(stream))
    for width in sorted([float(k) for k in f if isinstance(f[k],h5py.Group)],reverse=True):
        g=f[str(width)]
        parts=g["parts"][:]
        truth=g["truth"][:]
        window=g["support"][:]
        assert np.all(truth[~window]==-1)
        # Independent count of full alpha intervals with beta on both sides.
        if width:
            a=np.arange(-100,100)*2*width
            low,high=f["limits"][:].T
            count=((a>low[:,None])&(a+width<high[:,None])).sum(1)
            np.testing.assert_array_equal(count,g["cuts"][:])
        support=np.bincount(truth[window],minlength=len(parts))
        rays=(g["length"][:]>1e-9).sum(0)
        for k,part in enumerate(parts):
            rows.append(dict(width=width,piece=k,parent=part["parent"],band=part["band"],
                             lower=part["lo"],upper=part["hi"],rays=rays[k],sampled=support[k]))
        for step in ([0.,.12,.4] if width else [0.]):
            target=g[str(step)]
            centers=target["centers"][:]
            same=np.diff(parts["parent"])==0
            np.testing.assert_allclose(np.linalg.norm(np.diff(centers,axis=0),axis=1)[same],
                                       step,atol=1e-10,rtol=0)
            for mode in ("clean","empirical"):
                j=target[mode]
                ok,ray,angle=j["eligible"][:],j["ray"][:],j["angle"][:]
                n=np.bincount(ray[ok],minlength=len(window))
                for method in METHODS:
                    a=j[method+"/assignment"][:]
                    pred=j[method+"/component"][:]
                    selected=a>=0
                    assert (selected==(pred>=0)).all()
                    assert not (selected&~window).any()
                    np.testing.assert_array_equal(np.nonzero(selected)[0],ray[a[selected]])
                    right=np.zeros_like(window)
                    right[selected]=np.linalg.norm(angle[a[selected]]-centers[truth[selected]],axis=1)<=.1
                    best=overlap(truth,pred,len(parts))[0]
                    np.testing.assert_allclose(best,j[method+"/score/iou"][:],atol=1e-12,rtol=0)
                    record=next(r for r in saved if float(r["width"])==width and float(r["step"])==step
                                and r["noise"]==mode and r["method"]==method)
                    np.testing.assert_allclose(right.sum()/window.sum(),float(record["correct_fraction"]),atol=1e-12,rtol=0)
                    single=selected&(n[:,None]==1)
                    multi=selected&~single
                    sp=np.flatnonzero(j["seed"][:])
                    seedpix=np.unique(ray[sp])
                    actual=(g["length"][:][seedpix]>1e-8).sum(1)
                    summary.append(dict(width=width,step=step,mode=mode,method=method,seed_rays=len(sp),
                         mixed_seeds=(actual>1).sum(),single=single.sum(),single_correct=right[single].sum(),
                         multi=multi.sum(),multi_correct=right[multi].sum(),sampled=(support>0).sum(),
                         covered=selected.sum()/window.sum(),right=right.sum()/window.sum(),
                         available=record["native_ceiling"],n=len(parts),found=(best>=.5).sum()))
                    if method=="hybrid" and mode=="empirical" and step==(.12 if width else 0.):
                        pick=np.arange(len(v))*len(u)+np.flatnonzero(u==8)[0]
                        state=np.where(window,1,0)
                        state[a==-2]=2
                        state[selected]=3
                        state[right]=4
                        parent=np.where(window,parts["parent"][truth],-1)
                        slices[width]=(parent[pick],state[pick],d,h[pick])


def figure(path,data,slices):
    fig=plt.figure(figsize=(15,10),layout="constrained")
    gs=fig.add_gridspec(3,4,height_ratios=[1,1,.9])
    fig.suptitle("Planar α partitions    /    Angular evidence at U = 8 µm",weight="bold",fontsize=19)
    cmap=ListedColormap(["#ffffff","#cad2dc","#975dac","#d75237","#007c72"])
    for i,(w,(parent,state,d,h)) in enumerate(slices.items()):
        for j,img in enumerate([parent,state]):
            ax=fig.add_subplot(gs[j,i])
            # Pixel corners from linear D,v coordinates.
            dx=d[1]-d[0]
            x=np.r_[d,d[-1]+dx]-dx/2
            dh=h[1,0]-h[0,0]
            slope=(h[0,1]-h[0,0])/dx
            y=h[0,0]+(x-d[0])*slope+(np.arange(len(h)+1)[:,None]-.5)*dh
            ax.pcolormesh(np.broadcast_to(x,y.shape),y,np.ma.masked_equal(img,-1),
                          cmap=cmap if j else "tab20",vmin=0,vmax=4 if j else 19,shading="flat")
            ax.set(xlim=(-50,50),ylim=(-50,50),aspect="equal",xticks=[-40,0,40],yticks=[-40,0,40])
            if j:
                ax.set_xlabel("Depth D (µm)")
            else:
                ax.set_title("β only" if not w else f"{w:g} µm α / {w:g} µm β",weight="bold")
            if not i:
                ax.set_ylabel(("Hybrid" if j else "True parent")+"    ·    H (µm)")
    names=["β only","10","6.25","3.125"]
    x=np.arange(4)
    ax=fig.add_subplot(gs[2,:2])
    ref=[r for r in data if r["method"]=="hybrid" and r["mode"]=="empirical"
         and r["step"]==(.12 if r["width"] else 0.)]
    def series(key):
        return np.array([float(r[key]) for r in ref])*100
    ax.bar(x,series("covered"),width=.5,color=cmap.colors[3],label="Assigned outside 0.10°")
    ax.bar(x,series("right"),width=.5,color=cmap.colors[4],label="Assigned within 0.10°")
    ax.plot(x,series("available"),"o--",color="#34526c",label="Compatible peak on ray")
    ax.set(xticks=x,xticklabels=names,ylim=(0,106),ylabel="% of sampled β",xlabel="Plate thickness (µm)")
    ax.legend(frameon=False,loc="center right",fontsize=9)
    ax.set_title("Coverage and angular agreement across the cube",loc="left",weight="bold")
    ax=fig.add_subplot(gs[2,2:])
    for step,color in zip((0.,.12,.4),("#425d95","#008773","#be5427")):
        sub=[r for r in data if r["method"]=="hybrid" and r["mode"]=="empirical" and (r["step"]==step or not r["width"])]
        ax.plot(x,[100*r["right"] for r in sub],"o-",color=color,label=f"{step:g}°")
    ax.set(xticks=x,xticklabels=names,ylim=(-1,37),ylabel="% of β within 0.10°",xlabel="Plate thickness (µm)")
    ax.legend(frameon=False,title="Adjacent step")
    ax.set_title("Sensitivity to the imposed angular step",loc="left",weight="bold")
    fig.legend(handles=[Patch(color=c,label=t) for c,t in zip(cmap.colors,
          ["α / outside","Unreached β","Ambiguous","Error > 0.10°","Within 0.10°"])],
          ncol=5,loc="outside lower center",frameon=False)
    fig.savefig(path,dpi=140)
    plt.close(fig)


def run(out,beta,plates,phase):
    if out.parent!=RUNS or out.exists() or beta.parent!=RUNS or plates.parent!=RUNS or phase.parent!=ROOT/"results":
        raise ValueError("Use local results paths")
    ma=verify(beta,"challenge")
    mb=verify(plates,"challenge")
    assert ma["parents"]==mb["parents"] and ma["baseline_only"] and not mb["baseline_only"]
    verify(phase,"phase")
    with h5py.File(phase/"phase.h5") as f:
        for k in ("edge","soft"):
            v=f["voxels/"+k][:]
            cls=f["voxels/classes"][:]
            assert ((v>=0)&(v<=1)).all() and not v[(cls==0)|(cls==4)].any()
    rows,stats,slices=[],[],{}
    for folder in (beta,plates):
        with h5py.File(folder/"challenge.h5") as f:
            checks(f,folder,rows,stats,slices)
    out.mkdir()
    table(out/"pieces.csv",rows)
    table(out/"audit.csv",stats)
    figure(out/"partitions.png",stats,slices)
    save(out/"review.json",dict(**identity(),code=digest(Path(__file__).resolve()),
         parents={p.name:digest(p/("phase.json" if p==phase else "challenge.json")) for p in [beta,plates,phase]},
         outputs={k:digest(out/k) for k in ["pieces.csv","audit.csv","partitions.png"]}))
    print("Checked",len(stats),"methods/cases and",len(rows),"pieces across geometries")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ["out","beta","plates","phase"]:
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    run(*(v.resolve() for v in vars(args).values()))
