"""Stage 4A post-freeze diagnostics. No fit selection or updates."""
import argparse
from pathlib import Path
import sys

import h5py
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_s05_panel import DATA, ROOT, digest, records, verify, save, identity, table

INK,BLUE,RED,GREY = "#172f42","#007da1","#c54d22","#637382"
P05,NEAR,GOOD,RES = "2006270013","2008790008","2003460002","2006270007"


def export(fig,path):
    with path.open("xb") as fp:
        fig.savefig(fp, dpi=145, bbox_inches="tight",facecolor="white")
    plt.close(fig)


def location(h,c):
    x,y = c.attrs["x"], c.attrs["y"]
    return h[f"observations/b4/{x}_{y}"]


def profiles(h,dest):
    grid = h["phi_mu_deg"][:].reshape(2,-1)
    fig,axes = plt.subplots(4,5,figsize=(13,10),layout="constrained")
    fig.suptitle("TF57 8.1   /   What does the projection support?",weight="bold",fontsize=16)
    for ax,title in zip(axes[0],["Signed data","Selected model","Component A","Component B","Signed residual"]):
        ax.set_title(title,weight="bold")
    for row,(uid,name) in enumerate([(P05,"P05   #13"),(NEAR,"(125,101)   #8"),(GOOD,"(96,99)   #2"),(RES,"P05   #7–8")]):
        c = h[("patch/" if uid==RES else "domain/")+uid]
        g = c["inference"]
        obs = location(h,c)
        target = obs["peaks"][:]
        center = target[target["id"]==int(uid)]["center_deg"][0]
        roi = c["roi"][:]
        signal = obs["signed"][:]
        p = g["profiles"][:]
        peak = signal[roi].max()
        err = signal-p.sum(0)
        for col,(ax,im) in enumerate(zip(axes[row],[signal,p.sum(0),*p,err])):
            residual = col==4
            if col==3 and not p[1].any():
                ax.text(.5,.5,"Single favored",ha="center",va="center",transform=ax.transAxes,color=GREY)
                ax.set_axis_off()
                continue
            shade = ax.scatter(grid[1,roi],grid[0,roi],c=im[roi]/peak,cmap="RdBu_r" if residual else "magma",
                               vmin=-.5 if residual else 0, vmax=.5 if residual else 1,marker="s",s=218)
            ax.set(xlim=center[1]+np.array([-.42,.42]),ylim=center[0]+np.array([-.42,.42]),aspect="equal")
            if col==0:
                ax.set_ylabel(name+"\nφ (°)")
            else:
                ax.tick_params(labelleft=False)
            if row==3:
                ax.set_xlabel("μ (°)")
            if col==1:
                for k,(phi,mu) in enumerate(g["centers"][0,g["selected"][0]]):
                    ax.plot(mu,phi,marker="+",ms=12,mew=2,color=["cyan","white"][k])
            if col==4:
                ax.text(.98,.03,f"Relative L2  {np.linalg.norm(err[roi])/np.linalg.norm(signal[roi]):.0%}",
                        transform=ax.transAxes,ha="right",fontsize=9,bbox=dict(facecolor="white",edgecolor="none",alpha=.9))
            if row==3 and col in (0,4):
                fig.colorbar(shade,ax=axes[:,0:4] if not residual else axes[:,4],location="bottom",
                             shrink=.7,label="Fraction of measured window maximum" if not residual else "Data − model")
    export(fig,dest/"profiles.png")


def tracks(h,dest):
    fig,axes = plt.subplots(2,3,figsize=(13,6.5),layout="constrained",width_ratios=[1.15,1.15,1])
    fig.suptitle("Spatial support   /   A gap in detection ends the track",weight="bold",fontsize=16)
    for row,(uid,name) in enumerate([(NEAR,"(125,101)  #8"),(GOOD,"(96,99)  #2")]):
        c = h["domain/"+uid]
        g = c["inference"]
        anchors = np.stack([a["center"][:] for a in c["anchors"].values()])
        for axis in range(2):
            ax = axes[row,axis]
            xy = g["xy"][:]
            sel = np.flatnonzero(xy[:,1-axis]==xy[0,1-axis])
            sel = sel[np.argsort(xy[sel,axis])]
            u = xy[sel,axis]
            ax.axvspan(xy[0,axis]-.18,xy[0,axis]+.18,color="#e8eff3")
            for k,col in enumerate([BLUE,RED]):
                trajectory = []
                for i in sel:
                    model = g["selected"][i]
                    good = g["state"][i] in (b"pair",b"single")
                    active = np.flatnonzero(g["variants"][i,model]//9==k)
                    trajectory.append(g["centers"][i,model,active[0],1] if good and len(active) else np.nan)
                ax.plot(u,trajectory,"o-",color=col,label=["A","B"][k],lw=2)
            for i in sel:
                x,y = xy[i]
                p = h[f"observations/b4/{x}_{y}/peaks"][:]
                d = np.linalg.norm(p["center_deg"][:,None]-anchors,axis=2)
                a = p[(d.min(1)<.16)&(p["support"]>=3)]
                ax.scatter(np.full(len(a),xy[i,axis]),a["center_deg"][:,1],marker="x",s=55,
                           color=INK,label="Native" if i==sel[0] else None,zorder=5)
            ax.set_xticks(u)
            ax.set_xlabel(["Detector column","Detector row"][axis])
            ax.set_ylim(anchors[:,1].min()-.16,anchors[:,1].max()+.16)
            if not axis:
                ax.set_ylabel(name+"\nμ (°)")
            if row==axis==0:
                ax.legend(frameon=False,ncol=3,fontsize=9)
        ax = axes[row,2]
        for j,k in enumerate([1,2]):
            hits = c[f"fine/b{k}/hits"][:]
            ax.bar(np.arange(2)+.36*(j-.5),100*hits.mean(0),width=.34,color=[GREY,BLUE][j],label=f"{k}×{k}")
            for i,v in enumerate(hits.sum(0)):
                ax.text(i+.36*(j-.5),100*v/len(hits)+2,f"{v}/{len(hits)}",ha="center",fontsize=9)
        ax.set_xticks([0,1],["A","B"])
        ax.set(ylim=(0,125),ylabel="Fine sites within 0.10° (%)")
        ax.legend(ncol=2,loc="upper right",frameon=False,fontsize=9)
    export(fig,dest/"tracks.png")


def rays(out,dest):
    fig,axes = plt.subplots(3,2,figsize=(13,9),layout="constrained",width_ratios=(1,1.25))
    fig.suptitle("Registered PCT context   /   nominal section geometry",weight="bold",fontsize=16)
    blends = {v["projection_id"]:v for v in records(DATA/"s05_hidden/blends.csv")}
    with h5py.File(out/"context.h5") as h, h5py.File(DATA/"s05_raw/bin4.h5") as catalog:
        for i,uid in enumerate((P05,NEAR,GOOD)):
            pair = blends[uid]
            key = pair["column"]+"_"+pair["row"]
            g = h[key]
            ax,profile = axes[i]
            layer = g["layer"][:]
            ax.imshow(g["image"][:].T,origin="lower",extent=(layer[0],layer[-1],0,200),
                      aspect="auto",cmap="gray",vmin=25,vmax=53)
            ax.plot(layer,g["row"][:],color="#45f3d6",lw=1.5)
            ax.set(ylabel=f"({key.replace('_',',')})\nLayer crop row",ylim=(0,200))
            profile.axhspan(17.25,42,color="#f1f4f7")
            for name,color,style in [("wider",GREY,"--"),("C",BLUE,"-")]:
                profile.plot(layer,g[name][:],style,color=color,lw=1.35,label={"C":"TF57 + scales","wider":"2C affine"}[name])
            for which,col in zip(("main","offset"),("#ffb641","#ec6ef2")):
                L = int(pair[which+"_layer"])
                node = catalog[f"L{L}"]
                peaks = node["peaks"][:]
                pix = int(peaks["pixel"][peaks["id"]==int(pair[which+"_source"])].item())
                row = (pix//256+node.attrs["row_start"])*4+1.5-549
                ax.scatter(L,row,s=75,edgecolor=col,facecolor="none",lw=2)
                profile.axvline(L,color=col,lw=1.6)
                profile.text(L,88,str(L),ha="center",va="top",fontsize=9)
            profile.set(xlim=(layer[0],layer[-1]),ylim=(-35,91),ylabel="PCT intensity")
            if i==0:
                ax.set_title("Oblique slice   /   ray and candidate source rows")
                profile.set_title("Along the ray   /   candidate sheets marked")
                profile.legend(loc="lower center",frameon=False,ncol=2,fontsize=9)
            if i==2:
                for a in (ax,profile):
                    a.set_xlabel("Fractional layer index in measured samz order")
    export(fig,dest/"rays.png")


def summarize(out,dest):
    cases = {r["id"]:r for r in records(out/"development-layers.csv")}
    panel = records(out/"development.csv")
    result = []
    with h5py.File(out/"development.h5") as h:
        for r in panel:
            if r["kind"]!="domain" or r["internal"]!="True":
                continue
            uid = r["id"]
            c = h["domain/"+uid]
            g = c["inference"]
            layer = cases[uid]
            model = g["selected"][0]
            fraction = g["fold_weights"][0,:,model]
            fraction = fraction[:,0]/np.maximum(fraction.sum(1),1e-12)
            center = g["centers"][0,model]
            neighborhood = []
            for i,point in enumerate(g["xy"][:]):
                if np.linalg.norm(point-g["xy"][0])!=1:
                    continue
                p = h[f"observations/b4/{point[0]}_{point[1]}/peaks"][:]
                distance = np.linalg.norm(p["center_deg"][:,None]-center,axis=2)
                neighborhood.append(((distance<.1)&(p["support"][:,None]>=3)&~p["edge"][:,None]).any(0))
            hits = np.sum(neighborhood,axis=0)
            result.append(dict(id=uid,x=r["x"],y=r["y"],patch=next(a["internal"] for a in panel
                           if a["kind"]=="patch" and a["id"]==uid),
                           adjacent_a=hits[0],adjacent_b=hits[1],available=len(neighborhood),
                           at1=c["fine/b1/hits"][:].any(0).all(),at2=c["fine/b2/hits"][:].any(0).all(),
                           fold_fraction_min=fraction.min(),fold_fraction_max=fraction.max(),
                           fold_center_max=r["center_spread"],both_pass=layer["both_pass"],stable=layer["stable"],
                           min_cos=layer["min_cos"],native=layer["native_mean"],fit=layer["fit_mean"]))
    table(dest/"evidence.csv",result)


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Local panel required")
    for name in ("initial","development","layers","context"):
        verify(out,name)
    dest = out/"review"
    dest.mkdir()
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"text.color":INK,
                         "axes.labelcolor":INK,"axes.titlesize":11,"font.size":10})
    with h5py.File(out/"initial.h5") as h:
        profiles(h,dest)
        tracks(h,dest)
    rays(out,dest)
    summarize(out,dest)
    save(dest/"review.json",dict(**identity(),code=digest(Path(__file__).resolve()),
         parents={name:digest(out/(name+".json")) for name in ("initial","development","layers","context")},
         outputs={k:digest(dest/k) for k in ("profiles.png","tracks.png","rays.png","evidence.csv")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve(strict=True))
