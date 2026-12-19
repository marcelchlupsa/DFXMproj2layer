"""Render the 1x1 detector replay and continuous interface experiment."""
import argparse
import json
import sys
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from render_s05_mixture import summarize
from s05_mixture import ROOT, digest, table

INK,GRAY,BLUE,RED,TEAL,PURPLE = "#142c44","#586f84","#1267a0","#c04e20","#04776a","#804eaa"
plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,"axes.titlecolor":INK,
                     "axes.spines.top":False,"axes.spines.right":False,
                     "xtick.color":GRAY,"ytick.color":GRAY})


def save(fig,path):
    with path.open("xb") as fp:
        fig.savefig(fp,format="png",dpi=145,facecolor="white")
    plt.close(fig)


def header(fig,title,line):
    fig.text(.048,.94,title,weight="bold",size=21)
    fig.text(.05,.898,line,size=12,color=GRAY)


def footprint(d,records,out):
    fig=plt.figure(figsize=(13,12))
    header(fig,"One P05 bin, sixteen detector pixels",
           "TF57 redo 8.1    /    S05    /    1×1 saved pixels    /    Each panel shows one measured φ–μ scan at the same intensity scale.")
    phi,mu=d["phi_mu_deg"]
    for i,((x,y),rate) in enumerate(zip(d["pixels"],d["rate"])):
        r,c=divmod(i,4)
        a=fig.add_axes([.069+c*.179,.109+(3-r)*.192,.156,.152])
        rows=[v for v in records if int(v["x"])==x and int(v["y"])==y]
        ok=[v for v in rows if v["eligible"]=="True"]
        im=a.pcolormesh(mu,phi,rate.reshape(mu.shape),shading="nearest",cmap="magma",vmin=0,vmax=d["rate"].max())
        a.set(xlim=(11.25,13.55),ylim=(2.85,5.08),xticks=[11.5,12.5,13.5],yticks=[3,4,5])
        a.set_title(f"({x}, {y})     {len(ok)} / {len(rows)}",weight="bold",size=10,pad=6)
        a.tick_params(labelsize=9,labelbottom=r==3,labelleft=c==0)
        if r==3:
            a.set_xlabel("μ (°)")
        if c==0:
            a.set_ylabel("φ (°)")
        for q in ok:
            a.scatter(float(q["mu"]),float(q["phi"]),s=128,facecolor="none",lw=1.5,
                      edgecolor="#49e4df" if q["supported"]=="True" else "#ffffff")
        if (x,y) in [(503,401),(500,403)]:
            a.text(.94,.87,"27 / 28" if x==503 else "30 / 31",transform=a.transAxes,
                   ha="right",weight="bold",color="#ffdc86",size=9)
    fig.text(.796,.818,"How to read a panel",weight="bold",size=13)
    fig.text(.796,.765,"(column, row)\nEligible / all detections",size=11)
    fig.text(.796,.70,"Turquoise ring",weight="bold",color=TEAL)
    fig.text(.796,.673,"Qualifying layer match")
    fig.text(.796,.622,"White ring",weight="bold")
    fig.text(.796,.595,"Eligible, no strict match")
    fig.text(.796,.543,"No ring",weight="bold")
    fig.text(.796,.516,"Only 1 or 2 angular cells")
    fig.text(.796,.433,"123 local detections",weight="bold",size=13)
    fig.text(.796,.352,"47 with one cell\n32 with two cells\n44 with at least three",linespacing=1.55)
    fig.text(.796,.256,"20 of 44 eligible domains\nhave layer support. These\nare local observations.",linespacing=1.4)
    cb=fig.colorbar(im,cax=fig.add_axes([.796,.148,.16,.015]),orientation="horizontal")
    cb.set_label("Retained counts/s",size=10)
    fig.text(.05,.026,"Gold labels identify the two sites used for layer templates. Unringed signal is retained. Saved pixels include acquisition binning.",size=10.5)
    save(fig,out/"footprint.png")


def crossover(d,meta,rows,out):
    fig=plt.figure(figsize=(15,9.2))
    header(fig,"1×1 replay    /    Same input centers, different apparent motion",
           "A and B are fixed. B’s integrated share rises from 0 to 100% across an illustrative 20 µm line. All angles are measured along A–B.")
    for x,t,c in [(.06,"Whole COM",TEAL),(.25,"●   Largest integral",RED),(.45,"○   Highest sample",BLUE),
                  (.66,"Dashed   Fixed centers",GRAY),(.845,"One domain",PURPLE)]:
        fig.text(x,.842,t,weight="bold",color=c)
    stats={}
    titles=["Projection 2 / 3   •   (503,401)","Layers 27 / 28   •   (503,401)","Layers 30 / 31   •   (500,403)"]
    w=d["fraction_b"]*100
    for j,name in enumerate(["projection","resolved","blend"]):
        case=meta["synthetic"][name]
        stats[name],y=summarize(name,case,d,rows)
        a=fig.add_axes([.063+j*.315,.50,.265,.258])
        b=fig.add_axes([.063+j*.315,.185,.265,.22])
        a.set_title(titles[j],weight="bold",size=12,pad=12)
        for ax in (a,b):
            ax.set(xlim=(-2,102),xticks=[0,25,50,75,100])
            ax.grid(axis="y",alpha=.2)
            ax.set_axisbelow(True)
            if name=="blend":
                ax.axvspan(73.75,98.75,color="#f0e8f8",zorder=-2)
        gap=case["gap_deg"]
        for level in (0,gap):
            a.axhline(level,ls="--",lw=1,color=GRAY)
        a.set(ylim=(-.033,.417))
        a.plot(w,y["integral"],"o",color=RED,ms=4)
        a.plot(w,y["height"],"o",mfc="none",mec=BLUE,ms=7)
        a.plot(w,y["com"],color=TEAL,lw=2.5)
        a.text(.04,.58,f'{case["com_norm_mrad_per_um"]:.3f} mrad/µm',color=TEAL,
               transform=a.transAxes,size=10,weight="bold")
        b.set_title(f'{case["counts_interior"]["2"]}/39 mixtures yield two domains',size=11,pad=9)
        b.plot(w,y["domains"][:,0]*1000,".-",color=BLUE)
        b.plot(w,(y["domains"][:,1]-gap)*1000,".-",color=RED)
        b.axhline(0,lw=.7,color=INK)
        b.set(ylim=(-65,65),xlabel="B fraction (%)")
        if j==0:
            a.set_ylabel("Position from A (°)")
            b.set_ylabel("Signed error (0.001°)")
    fig.text(.059,.079,"Top    Selected centers and whole-profile COM. Equal-integral ties leave a blank at 50%. The shaded region has only one detected center.",size=11)
    fig.text(.059,.037,"Bottom    Errors for two detected centers, ordered along A–B. Blue tracks A and orange tracks B. The true center error is zero.",size=11)
    save(fig,out/"crossover.png")
    return stats


def jump(d,rows,out):
    fig=plt.figure(figsize=(14.5,8.6))
    header(fig,"Why both detected centers jump",
           "1×1 layer profiles 30 and 31   /   Detector site (500,403)   /   White crosses are fixed inputs. Gold rings are measured domain centers.")
    xy=d["phi_mu_deg"].reshape(2,-1).T
    inputs=d["blend_templates"]@xy
    labels=d["blend_labels"]
    changed=np.flatnonzero(labels[22]!=labels[23])
    assert len(changed)==3 and np.all(labels[22,changed]==1) and np.all(labels[23,changed]==2)
    for j,n in enumerate([22,23,29,30]):
        x=.052+.236*j
        a=fig.add_axes([x,.494,.205,.27])
        v=d["blend_mixtures"][n]
        obs=[z for z in rows if z["case"]=="blend" and int(z["site"])==n]
        lab=labels[n]
        rgb=np.tile(to_rgb("#111f31"),(len(v),1))
        for k in np.unique(lab[lab>0]):
            color=PURPLE if len(obs)==1 else (BLUE if k==1 else RED)
            strength=.45+.55*np.sqrt(v[lab==k]/.26)
            rgb[lab==k]=np.clip(strength[:,None]*np.array(to_rgb(color))*1.42,0,1)
        phi,mu=d["phi_mu_deg"]
        a.pcolormesh(mu,phi,rgb.reshape(*phi.shape,3),shading="nearest",edgecolors="#203548",linewidth=.4)
        if j<2:
            for ph,mm in xy[changed]:
                a.add_patch(Rectangle((mm-.049,ph-.049),.098,.098,fc="none",ec="#88ffdd",lw=2))
        a.scatter(inputs[:,1],inputs[:,0],color="white",marker="+",s=110,lw=1.8)
        for q in obs:
            a.scatter(float(q["mu_deg"]),float(q["phi_deg"]),s=170,facecolor="none",edgecolor="#ffe380",lw=2)
        a.set(xlim=(12.055,12.845),ylim=(4.09,4.61),aspect="equal",xlabel="μ (°)",xticks=[12.2,12.4,12.6,12.8])
        if j==0:
            a.set_ylabel("φ (°)")
        a.set_title(f'B input   {d["fraction_b"][n]*100:g}%',weight="bold",size=13)
        text="One domain  •  24 cells" if len(obs)==1 else " / ".join(f'{float(q["integral"]):.1%}' for q in obs)
        fig.text(x+.102,.43,text,ha="center",weight="bold",color=PURPLE if len(obs)==1 else INK)
    fig.text(.05,.807,"Mint outlines show the three angular cells that switch from blue to orange. Values below each panel give the resulting integral shares.",size=11)
    captions=[("1   Reassignment","Blue loses three cells while orange gains\nthem. Both weighted averages move,\neven with fixed input orientations."),
              ("2   Rank change","Orange goes from 38.3% to 51.7% of\nassigned signal. Selecting the largest\nintegral produces a 0.240° jump."),
              ("3   Loss of a maximum","At 75% B only one domain is detected.\nIts center follows the mixture even\nthough A still contributes 25%.")]
    for j,(title,body) in enumerate(captions):
        fig.text(.05+j*.317,.313,title,weight="bold",size=13)
        fig.text(.05+j*.317,.186,body,size=11.5,linespacing=1.5)
    fig.text(.05,.068,"These are synthetic mixtures of measured layer profiles. The two layers lack a joint strict match to a 1×1 projection domain at this site.",size=11,color=GRAY)
    save(fig,out/"jump.png")


def slab(h,meta,out):
    fig=plt.figure(figsize=(15.3,10.2))
    header(fig,"Inclined interface    /    Geometry, scattering and peak separation",
           "100 µm slab   •   Parallel rays   •   20 µm overlap   •   Uniform illumination   •   No sheet sampling   •   r = scattering per unit length of B relative to A")
    x=h["x_um"][:]
    axes=[fig.add_axes([.065+.319*i,.565,.257,.225]) for i in range(3)]
    a,b,c=axes
    a.fill_between([-15,-10,10,15],[0,0,100,100],100,color="#b5d8ee")
    a.fill_between([-15,-10,10,15],0,[0,0,100,100],color="#f5ccb1")
    a.plot([-10,10],[0,100],lw=2.5,color=INK)
    for q in [-7,0,7]:
        a.annotate("",(q,99),(q,0),arrowprops=dict(arrowstyle="->",lw=1.4,color=INK))
    a.text(-12,76,"A",size=17,color=BLUE,weight="bold")
    a.text(11,17,"B",size=17,color=RED,weight="bold")
    a.set(xlim=(-15,15),ylim=(0,100),ylabel="Ray depth z (µm)")
    a.set_title("Section along the rays",weight="bold",pad=12)
    for i,(ratio,color) in enumerate(zip(meta["ratios"],[BLUE,INK,RED])):
        g=h[f"g0/r{i}"]
        b.plot(x,g["fraction_b"][:],color=color,lw=2.3,label=f"r = {ratio:g}")
        c.plot(x,g["total"][:],color=color,lw=2.3)
        b.plot(20*(1/(1+ratio)-.5),.5,"o",color=color)
    b.axhline(.5,color=GRAY,lw=.7,ls=":")
    b.set_title("B share of total intensity",weight="bold",pad=12)
    b.set(ylabel="Integrated fraction",ylim=(-.05,1.05))
    b.legend(frameon=False,fontsize=9,loc="upper left")
    c.set_title("Total projected signal",weight="bold",pad=12)
    c.set(ylabel="Relative intensity",ylim=(35,215))
    for ax in axes:
        ax.set(xlabel="Transverse position x (µm)",xlim=(-15,15),xticks=[-10,0,10])
    fig.text(.05,.442,"Equal scattering   /   Identical geometry for all three cases",size=15,weight="bold")
    fig.text(.05,.402,"Green line   Whole COM        Orange points   Largest-integral center        Shading   Only one domain despite two inputs",size=11)
    for i,(name,title) in enumerate(zip(["wide","close","shifted"],["Layers 29 and 27","Layers 30 and 31","Same close pair, B shifted"])):
        a=fig.add_axes([.065+.319*i,.159,.257,.175])
        data=h[f"g0/r1/{name}"]
        centers=np.array(meta["profiles"][name]["center_deg"])
        delta=centers[1]-centers[0]
        def relative(y):
            return (y-centers[0])@delta/(delta@delta)
        trace=data["detections"][:]
        a.plot(x,relative(data["com_phi_mu"][:]),lw=2.2,color=TEAL)
        a.plot(x,relative(trace[:,1:3]),"o",ms=3.4,color=RED)
        for q in x[(abs(x)<10)&(trace[:,0]==1)]:
            a.axvspan(q-.25,q+.25,facecolor="#f0e8f8",edgecolor="none",zorder=-2)
        info=meta["profiles"][name]
        a.set(xlim=(-15,15),ylim=(-.15,1.15),xticks=[-10,0,10],yticks=[0,.5,1],
              xlabel="Transverse position x (µm)")
        a.set_title(f'{title}   •   {info["gap_deg"]:.3f}°',weight="bold",pad=10,fontsize=11)
        a.text(.04,.79,f'{info["1.0"]["two_domains"]}/39 resolved',weight="bold",transform=a.transAxes)
        if i==0:
            a.set_ylabel("A to B position")
    fig.text(.05,.043,"A = 0 and B = 1. Translating B by seven μ cells preserves its sampled shape. The projected signal is unchanged by reversing the interface slope.",size=10.5)
    save(fig,out/"slab.png")


def main(parent,forward):
    for folder in (parent,forward):
        if folder.parent!=ROOT/"results/synthetic":
            raise ValueError("Unexpected directory")
    meta=json.loads((parent/"summary.json").read_text())
    result=json.loads((forward/"summary.json").read_text())
    if digest(parent/"summary.json")!=result["parent_sha256"] or digest(forward/"projection.h5")!=result["projection_sha256"]:
        raise ValueError("Parent run changed")
    for name,value in meta["outputs"].items():
        if digest(parent/name)!=value:
            raise ValueError(name)
    out=forward/"figures"
    out.mkdir()
    with np.load(parent/"profiles.npz") as d:
        rows=table(parent/"domains.csv")
        footprint(d,table(parent/"observations.csv"),out)
        stats=crossover(d,meta,rows,out)
        jump(d,rows,out)
    with h5py.File(forward/"projection.h5","r") as h:
        slab(h,result,out)
    stats["hashes"]={path.name:digest(path) for path in out.glob("*.png")}
    stats["code"]={p.name:digest(p) for p in (Path(__file__),ROOT/"experiments/render_s05_mixture.py")}
    stats["parent"]=digest(forward/"summary.json")
    with (out/"checks.json").open("x") as fp:
        json.dump(stats,fp,indent=2,allow_nan=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent",type=Path)
    parser.add_argument("forward",type=Path)
    args=parser.parse_args()
    main(args.parent.resolve(strict=True),args.forward.resolve(strict=True))
