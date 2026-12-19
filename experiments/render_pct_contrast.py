"""Render 2C validation, multi-section overlays and training threshold diagnostics."""
from pathlib import Path
import json
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from fit_pct_contrast import PARENT, RUN, digest, LAYERS

INK,TEAL,RUST = "#132b43","#007768","#ae4b22"
plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                     "axes.spines.top":False,"axes.spines.right":False})


def save(fig, name):
    with (RUN/name).open("xb") as fp:
        fig.savefig(fp,dpi=140,format="png",facecolor="white")
    plt.close(fig)


def montage(h, scores, layers, title, name):
    fig = plt.figure(figsize=(13,12))
    fig.text(.055,.953,title,weight="bold",size=20)
    fig.text(.055,.918,"Cyan   DFXM log Z-sum      /      Orange   PCT window 17.25–42      /      White   Overlap      /      *   Reserved layer",size=12)
    for j,t in enumerate(["DFXM","2B image fit","2C affine test","PCT in 2C geometry"]):
        fig.text(.185+.225*j,.872,t,ha="center",size=12,weight="bold")
    reserved=sum([v for k,v in scores["groups"].items() if "reserved" in k],[])
    for i,k in enumerate(layers):
        y=.711-.154*i
        fig.text(.042,y+.071,f"Layer {k}" + (" *" if k in reserved else ""),
                 rotation=90,weight="bold",ha="center",va="center")
        a=np.clip(h["log_zsum"][k-1]/7,0,1)
        for j,key in enumerate(["log_zsum","image","wider","wider"]):
            ax=fig.add_axes([.075+.225*j,y,.22,.149])
            b=h[key][k-1]
            if j==0:
                rgb=np.stack([.12*a,.85*a,a],axis=-1)
            elif j==3:
                grey=np.nan_to_num(np.clip((b-31)/21,0,1))
                rgb=np.stack([grey]*3,axis=-1)
            else:
                w=((b>17.25)&(b<42)).astype(float)
                rgb=np.stack([w,.73*a+.27*w,a],axis=-1)
            ax.imshow(np.clip(rgb,0,1),extent=[0,230.34,298.53,0],interpolation="nearest")
            ax.set(xlim=(0,230.34),ylim=(298.53,0))
            if i==0 and j==0:
                ax.plot([8,58],[282,282],color="white",lw=2.4)
                ax.text(8,271,"50 µm",size=9,color="white")
            ax.axis("off")
    fig.text(.055,.058,"One transform for every section. Same physical display window in each panel. PCT grayscale spans 31–52.",size=11)
    fig.text(.055,.029,"Registration diagnostic only. The original contrast thresholds are fixed across both overlays. No phase labels.",size=10)
    save(fig,name)


def widths(m,spacing):
    y,x=np.nonzero(m)
    return np.array([np.ptp(np.quantile(t,[.01,.99])) for t in (x,y)])*spacing


def diagnostics(h,scores,h5):
    fig,axes=plt.subplots(2,2,figsize=(14,9))
    fig.subplots_adjust(top=.83,bottom=.13,left=.075,right=.975,hspace=.54,wspace=.19)
    fig.text(.05,.93,"PCT registration    /    Internal features and threshold sensitivity",size=20,weight="bold")
    fig.text(.05,.88,"Gray   2B image fit       •       Green   2C affine test       •       Each point in the top row is a reserved section",size=12)
    top,dice,curve,span=axes.flat
    tr=np.array(scores["groups"]["train"])-1
    test=np.concatenate([scores["groups"]["reserved_"+k] for k in ("early","mid","high")])
    limits=np.arange(39,57)
    dx,dy,_=h5.attrs["pitch_xyz_um"]
    raw=np.load(PARENT/"zsum.npy",mmap_mode="r")[549:750,199:700].transpose(2,0,1)
    pos=raw>0
    dwidth=np.stack([widths(m,[dx,dy]) for m in pos])
    info=dict(widths_dfxm=dwidth.tolist(),upper=limits.tolist(),candidates={})
    for key,c in (("image","#778ba0"),("wider",TEAL)):
        v=np.array(scores["candidates"][key]["layers"],dtype=float)
        for ax,col in [(top,3),(dice,0)]:
            ax.plot(test,v[test-1,col],"o-",color=c,lw=2)
            ax.set(xticks=test,xlabel="Native layer")
        b=h[key][:]
        pwidth=np.stack([widths(m>17.25,[dx,dy]) for m in b])
        a=pos[tr]
        pct=b[tr]
        valid=h["common"][:][tr]
        y=[]
        for high in limits:
            w=(pct>17.25)&(pct<high)&valid
            y.append(np.mean(2*(a&w).sum((1,2))/((a&valid).sum((1,2))+w.sum((1,2)))))
        curve.plot(limits,y,".-",color=c,lw=2)
        span.plot(LAYERS,pwidth[:,1],color=c,lw=2)
        info["candidates"][key]=dict(widths_pct=pwidth.tolist(),training_dice=y)
    span.plot(LAYERS,dwidth[:,1],color=RUST,ls="--",lw=1.8,label="DFXM")
    span.legend(frameon=False)
    top.set(title="Internal contrast after removing the outline",ylabel="Band-pass Pearson correlation",ylim=(0,.65))
    dice.set(title="Overlap at the original 17.25–42 window",ylabel="Dice coefficient",ylim=(.3,.85))
    curve.set(title="Training only   /   Fixed lower cut of 17.25",ylabel="Mean Dice coefficient",xlabel="PCT upper cut")
    curve.axvline(42,color=INK,alpha=.4,ls=":")
    span.set(title="Apparent Y extent   /   All sections",ylabel="1st–99th percentile span (µm)",xlabel="Native layer")
    for ax in axes.flat:
        ax.grid(axis="y",alpha=.2)
        ax.title.set_weight("bold")
    fig.text(.055,.039,"Width uses positive Z-sum and PCT above 17.25. Layers 1, 41 and 42 are diagnostics only. Higher Dice can include multiple phases.",size=10)
    save(fig,"validation.png")
    info.update(code=digest(Path(__file__)),scores=digest(RUN/"scores.json"),matplotlib=matplotlib.__version__)
    with (RUN/"sensitivity.json").open("x") as fp:
        json.dump(info,fp,indent=2,allow_nan=False)


if __name__=="__main__":
    scores=json.loads((RUN/"scores.json").read_text())
    if digest(RUN/"contrast.h5")!=scores["sha256"]["contrast.h5"]:
        raise ValueError("Changed contrast volume")
    with h5py.File(RUN/"contrast.h5","r") as h, h5py.File(PARENT/"registered.h5","r") as h5:
        montage(h,scores,[40,44,45,46,48],"Lamellar structure    /    Upper layer indices","lamellae_full.png")
        montage(h,scores,[20,21,22,25,35],"Interior features    /    Consecutive sections and controls","features_full.png")
        if sys.argv[1:] != ["--full"]:
            diagnostics(h,scores,h5)
