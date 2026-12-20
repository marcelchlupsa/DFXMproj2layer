"""Figures for the frozen Stage 4C.4c paired comparison."""
import argparse
from pathlib import Path
import sys

import h5py
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
from scipy.ndimage import uniform_filter
from scipy.special import logit

sys.path.insert(0,str(Path(__file__).resolve().parent))
from reassess_phase import BASE, PREVIOUS, ROOT, LEVELS, historical_scorer, verify, digest, save, identity
from build_populations import records
from dfxmproj2layer.phase_paths import phase_scores


def plot_section(f, contrast, path):
    g = f["section45"]
    old,new = g["edge_original"][:],g["edge_corrected"][:]
    bounds = (-.5,contrast.shape[1]-.5,contrast.shape[0]-.5,-.5)
    py,px = f.attrs["section_pitch_um"]
    extent = np.array(bounds)*[px,px,py,py]
    change = (new>=.5).astype(int)-(old>=.5).astype(int)
    fig,ax = plt.subplots(3,3,figsize=(14,10),layout="constrained")
    fig.suptitle("Section 45 PCT   |   Effect of retaining the lowest core entry cost",fontsize=17,weight="bold")
    cm = ListedColormap(["#cc5b27","#f5f5f5","#138783"])
    hard = (contrast>17.25)&(contrast<42)
    items = [(contrast,"PCT grayscale","gray",15,54),
             (hard,"Historical binary window","gray",0,1),
             (old,"Original edge score","viridis",0,1),
             (new,"Corrected edge score","viridis",0,1),
             (new-old,"Corrected − original","RdBu_r",-.5,.5),
             (change,"Classification changes at 0.50",cm,-1,1)]
    selected = (abs(change)>0)&g["interface"][:]
    z,y = np.unravel_index(np.argmax(uniform_filter(selected.astype(float),size=(18,55))),contrast.shape)
    extent_zoom = (max(0,y-32)*px,min(500,y+32)*px,min(200,z+13)*py,max(0,z-13)*py)
    for i,(a,data) in enumerate(zip(ax.ravel(),items+[items[2],items[3],items[5]])):
        image,title,cmap,lo,hi = data
        m = a.imshow(image,extent=extent,interpolation="nearest",vmin=lo,vmax=hi,cmap=cmap)
        if i>=6:
            title = ["Original edge · detail","Corrected edge · detail","Classification changes · detail"][i-6]
        a.set_title(title,loc="left")
        a.set(xlabel="Registered transverse distance (µm)",ylabel="Registered depth (µm)")
        if i>=6:
            a.set_xlim(extent_zoom[:2])
            a.set_ylim(extent_zoom[2:])
        elif i in (2,3,5):
            from matplotlib.patches import Rectangle
            x1,x2,y1,y2 = extent_zoom
            a.add_patch(Rectangle((x1,y2),x2-x1,y1-y2,fill=False,edgecolor="#a337bc",lw=1.8))
        cb = fig.colorbar(m,ax=a,shrink=.74)
        if cmap is cm:
            cb.set_ticks([-1,0,1],labels=["β lost","Same","β gained"])
    fig.savefig(path,dpi=145)
    plt.close(fig)
    return [int(z),int(y)]


def plot_ray(f, previous, path):
    a,b = [f[f"rays/edge/{k}/0.5/reselected/window"][:] for k in ("original","corrected")]
    q = previous["projection"]
    observed = np.bincount(q["ray"][:][q["eligible"][:]],minlength=len(a))
    both = (a.any(1)&b.any(1)&(observed>0))
    i = np.argmax(np.where(both,(a!=b).sum(1),-1))
    absolute_pixel = q["pixel"][i]
    steps = f["ray_step_um"][i]
    arc = np.r_[0,np.cumsum(steps)]
    j = np.flatnonzero((a|b)[i])
    fig,ax = plt.subplots(2,1,figsize=(11,5.8),sharex=True,layout="constrained",
                         gridspec_kw={"height_ratios":[2,1]})
    fig.suptitle(f"S05 pixel ({absolute_pixel%256}, {absolute_pixel//256})   |   Same registered PCT ray",
                 weight="bold",fontsize=16)
    lo,hi = max(0,j[0]-3),min(len(steps),j[-1]+4)
    for k,sc,col,window in [(0,"original","#ba5b2b",a),(1,"corrected","#087d7b",b)]:
        ax[0].stairs(f[f"rays/edge/{sc}/score"][i,lo:hi],arc[lo:hi+1],label=sc.title(),color=col,lw=2)
        for j in np.flatnonzero(window[i]):
            ax[1].barh(k,steps[j],left=arc[j],height=.42,color=col)
    ax[0].axhline(.5,color="#566170",ls=":",label="Threshold 0.50")
    ax[0].set(ylabel="Mean edge score in depth bin",ylim=(0,1),xlim=(arc[lo],arc[hi]))
    ax[0].legend(frameon=False,ncol=3)
    ax[1].set(yticks=[0,1],yticklabels=["Original","Corrected"],xlabel="Distance along registered center ray (µm)")
    fig.savefig(path,dpi=150)
    plt.close(fig)
    return [int(absolute_pixel%256),int(absolute_pixel//256)]


def plot_methods(path,out,meta):
    old = historical_scorer(meta["archived_scorer"])
    rows = records(out/"propagation.csv")
    fig, ax = plt.subplots(1,3,figsize=(15,4.5),layout="constrained")
    width = 1.375
    for k,(core,u) in enumerate([(40.,41.),(44.,43.)]):
        for m,(sc,c) in enumerate([(old,"#ba5b2b"),(phase_scores,"#087d7b")]):
            points = []
            for x in [np.nan,core]:
                sample = np.array([[np.nan,x,np.nan],[core,u,np.nan]])
                edge = sc(sample,width)[1][1,1]*(1+np.exp(-(u-17.25)/width))
                points.append(12+(-1 if k==0 else 1)*2*logit(edge))
            x = np.arange(2)+k*2.6+(m-.5)*.3
            ax[0].bar(x,points,width=.29,color=c,label=("Original" if m==0 else "Corrected") if k==0 else None)
    ax[0].set(xticks=[0,1,2.6,3.6],xticklabels=["1 β","2 β","1 α","2 α"],ylabel="Cost to uncertain voxel",
              title="One or two identical neighbors")
    ax[0].legend(frameon=False)
    for a,mode in zip(ax[1:],["fixed","reselected"]):
        for model,color in [("soft","#555555"),("edge","#117a83"),("blend","#9861a8")]:
            for k,version in enumerate(["original","corrected"] if model!="soft" else ["control"]):
                x = [r for r in rows if r["model"]==model and r["version"]==version and
                     r["mode"]==mode and r["method"]=="direct"]
                a.plot([float(r["level"]) for r in x],[int(r["reached"]) for r in x],
                       ("o-" if k or model=="soft" else ".--"),
                       label=model.title()+(" original" if not k and model!="soft" else ""),color=color)
        a.axhline(150,color="#aaaaaa",ls=":",label="Binary control")
        a.set(title=mode.title()+" seeds",xlabel="Mean score threshold",ylabel="Eligible observations reached",xticks=LEVELS)
    ax[2].legend(frameon=False,fontsize=8)
    fig.savefig(path,dpi=150)
    plt.close(fig)


def run(out):
    if out.parent.parent!=ROOT/"results" or out.exists():
        raise ValueError("Choose a fresh review directory inside the run")
    parent = out.parent
    meta = verify(parent,"comparison")
    for name,folder in [("rays",BASE),("depth",PREVIOUS)]:
        verify(folder,name)
        assert digest(folder/(name+".json"))==meta["parents"][name]
    out.mkdir()
    with h5py.File(parent/"comparison.h5") as f,h5py.File(PREVIOUS/"depth.h5") as d,h5py.File(BASE/"rays.h5") as r:
        zoom = plot_section(f,d["sheet/image"][:],out/"section45.png")
        ray = plot_ray(f,r,out/"inclined-ray.png")
    plot_methods(out/"propagation.png",parent,meta)
    save(out/"review.json",dict(**identity(),parent=digest(parent/"comparison.json"),
         code=digest(Path(__file__).resolve()),zoom_row_column=zoom,ray_column_row=ray,
         outputs={k:digest(out/k) for k in ("section45.png","inclined-ray.png","propagation.png")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output.resolve())
