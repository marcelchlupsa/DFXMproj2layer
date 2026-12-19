"""Four 3B.4 figures. Read only the synthetic catalog and its audit."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import numpy as np
import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import PercentFormatter

sys.path.insert(0,str(Path(__file__).resolve().parent))
from review_s05_budget import digest, load_checked, RUNS

INK, GRAY, BLUE, RED = "#142f48", "#486079", "#245db0", "#c04132"
TEAL, GOLD, PURPLE = "#007869", "#a85708", "#774a9e"
PAIRS = ["close","resolved","shifted","wide"]
LABELS = ["Close   0.261°","27/28   0.360°","Shifted   0.941°","Wide   0.982°"]


def page(n,title,sub,foot):
    mpl.rcParams.update({"font.size":11, "text.color":INK, "axes.labelcolor":INK,
                         "axes.spines.top":False, "axes.spines.right":False, "axes.edgecolor":"#8797aa",
                         "xtick.color":GRAY, "ytick.color":GRAY, "legend.frameon":False})
    fig = Figure(figsize=(15,10))
    fig.text(.066,.952,f"3B.4    /    {n:02}     SYNTHETIC SLAB",weight="bold",color=TEAL)
    fig.text(.065,.9,title,fontsize=21,weight="bold")
    fig.text(.066,.86,sub,fontsize=12.5,color=GRAY)
    fig.text(.066,.038,foot,fontsize=10.5,color=GRAY)
    axes = fig.subplots(2,2)
    fig.subplots_adjust(top=.77,bottom=.13,left=.088,right=.965,hspace=.58,wspace=.29)
    for ax in axes.flat:
        ax.grid(axis="y",color="#dfe8f0",lw=.8)
        ax.set_axisbelow(True)
    return fig, axes.flat


def caption(ax,title,y="",x="Transverse position U (µm)"):
    ax.set_title(title,fontsize=14,weight="bold",loc="left",pad=12,color=INK)
    ax.set(xlabel=x,ylabel=y)


def read(f,pair,j,scan,plane=2):
    g=f["results/"+pair]
    ix=f["index"][j,plane,scan,1]
    w=f["weights"][:][ix]
    cat={k:g[k][:][ix] for k in ["centers","linked","sums","com","integral","height","ids"]}
    cat["w"]=w[:,1]/w.sum(1)
    cat["assigned"]=np.where(cat["linked"],cat["sums"][np.arange(len(ix)),cat["ids"][:,1]-1]/w.sum(1),np.nan)
    cat["refs"]=g["references"][:]
    return cat


def budget(f,m,r):
    fig,(a,b,c,d)=page(1,"Where does an apparent change in material fraction enter?",
        "A–C   Combined tilt, central row, close peaks. B scatters twice as much per µm. Sheet pitch 5 µm, offset 2.5 µm.",
        "C shows only linked pairs. D counts eight offsets, four mixing planes and three rows. All synthetic layers have full aperture transmission.")
    u=f["u_um"][:]
    true=f["lengths_um"][2,0,1,:,1]/100
    ref=read(f,"close",2,0)
    obs=read(f,"close",2,13)
    for ax in (a,b,c):
        ax.set(xlim=(-13,13),ylim=(-.04,1.04))
        ax.yaxis.set_major_formatter(PercentFormatter(1))
    caption(a,"A    Scattering changes the signal share","B share")
    a.plot(u,true,color=INK,lw=2,label="True chord fraction")
    a.plot(u,ref["w"],color=PURPLE,lw=2.5,label="Continuous signal")
    caption(b,"B    Gaps change the sampled mixture","B share of signal")
    b.plot(u,ref["w"],color=PURPLE,lw=2,label="Continuous")
    b.plot(u,obs["w"],color=TEAL,lw=2,marker=".",label="Weighted sheets")
    caption(c,"C    Peak assignment adds a further error","B fraction")
    c.plot(u,true,color=INK,lw=1.8,label="True chord")
    c.plot(u,obs["assigned"],color=RED,marker=".",label="Assigned signal")
    c.plot(u,obs["assigned"]/(2-obs["assigned"]),color=BLUE,marker=".",label="Corrected for yield")
    for ax in (a,b,c):
        ax.legend(loc="upper left",fontsize=10)
    caption(d,"D    Outcomes at equal scattering","","Mixed cases at 5 µm spacing")
    n=m["sampling"][1]["trials"]
    for j,pair in enumerate(PAIRS):
        stats=r["coverage"][pair]
        start=0
        for key,color,name in [("missing",GOLD,"Missed"),("merged",PURPLE,"Merged"),("resolved",TEAL,"Two linked")]:
            amount=stats[key]
            d.barh(j,amount,left=start,color=color,height=.65,label=name if j==0 else None)
            if amount:
                d.text(start+amount/2,j,str(amount),ha="center",va="center",color="white",weight="bold",fontsize=9)
            start+=amount
        if start!=n:
            raise ValueError("Unexpected unresolved cases")
    d.set(yticks=range(4),yticklabels=["Close","27/28","Shifted","Wide"],ylim=(3.6,-1.2),xlim=(0,n))
    d.legend(loc="upper center",ncol=3,fontsize=10)
    return fig


def gradients(f,m,r):
    fig,(a,b,c,d)=page(2,"Fixed orientations can produce large apparent gradients",
        "Continuous projection, equal scattering, combined tilt, central row. The true gradient within each population is zero.",
        "A–B show the coordinate along the A→B angular direction. C–D use the full φ–μ distance. Differences stop at ties and gaps. No GND conversion.")
    u=f["u_um"][:]
    for ax,pair,head in [(a,"close","A    Close pair   /   0.261°"),(b,"resolved","B    Layer 27 and 28 pair   /   0.360°")]:
        z=read(f,pair,1,0)
        refs=z["refs"]
        step=refs[1]-refs[0]
        def along(center):
            return ((center-refs[0]) @ step)/np.linalg.norm(step)*np.pi/180*1000
        caption(ax,head,"Angular position (mrad)")
        ax.plot(u,along(z["com"]),color=GRAY,lw=2.3,label="COM")
        for key,color,ls in [("integral",TEAL,"-"),("height",GOLD,"--")]:
            y=along(z["centers"][np.arange(len(u)),z[key]-1])
            y[z[key]==0]=np.nan
            ax.plot(u,y,color=color,ls=ls,lw=2.5 if key=="integral" else 1.7,label=key.title())
        for k,color in enumerate([BLUE,RED]):
            y=along(z["centers"][np.arange(len(u)),z["ids"][:,k]-1])
            ax.scatter(u[z["linked"]],y[z["linked"]],s=21,ec=color,fc="white",zorder=4,label="Linked "+"AB"[k])
        ax.set(xlim=(-12,12))
    fig.subplots_adjust(top=.724,hspace=.65)
    fig.legend(*a.get_legend_handles_labels(),loc="center",bbox_to_anchor=(.5,.815),
               ncol=5,fontsize=11)
    caption(c,"C    Adjacent differences for the close pair","Gradient magnitude (mrad/µm)")
    z=read(f,"close",1,0)
    for key,color in [("com",GRAY),("integral",TEAL),("A",BLUE),("B",RED)]:
        if key=="com":
            values=z["com"]
        elif key=="integral":
            values=z["centers"][np.arange(len(u)),z[key]-1]
            values[z[key]==0]=np.nan
        else:
            values=z["centers"][np.arange(len(u)),z["ids"][:,int(key=="B")]-1]
            values[~z["linked"]]=np.nan
        grad=np.linalg.norm(np.diff(values,axis=0),axis=-1)*np.pi/180*1000/np.diff(u)
        c.plot((u[1:]+u[:-1])/2,grad,color=color,marker=".",lw=1.6,
               label={"com":"COM","integral":"Integral","A":"Linked A","B":"Linked B"}[key])
    c.legend(fontsize=10)
    c.set(xlim=(-12,12),ylim=(-.25,9.2))
    caption(d,"D    How often are both centers available?","","Mixed positions with two links (of 39)")
    for i,key in enumerate(PAIRS):
        counts=[f[f"results/{key}/r{j}/resolved"][2,0,1] for j in range(3)]
        for j,(x,color) in enumerate(zip(counts,[BLUE,TEAL,GOLD])):
            y=i+(j-1)*.23
            d.barh(y,x,color=color,height=.21,label=f"r = {f['ratios'][j]:g}" if i==0 else None)
            d.text(x-.5,y,str(x),color="white",weight="bold",ha="right",va="center",fontsize=9)
    d.set(yticks=range(4),yticklabels=["Close","27/28","Shifted","Wide"],xlim=(0,40),ylim=(3.55,-1.18))
    d.legend(loc="upper center",ncol=3,fontsize=10)
    return fig


def heat(ax,values,rows,cols,limit,cmap,digits):
    ax.grid(False)
    norm=mpl.colors.Normalize(-limit if cmap=="RdBu_r" else 0,limit)
    im=ax.imshow(values,cmap=cmap,norm=norm,aspect="auto")
    ax.set(yticks=range(len(rows)),yticklabels=rows,xticks=range(len(cols)),xticklabels=cols)
    ax.tick_params(length=0,pad=6)
    for (i,j),z in np.ndenumerate(values):
        rgb=im.cmap(norm(z))
        color="white" if np.dot(rgb[:3],[.3,.59,.11])<.52 else INK
        ax.text(j,i,f"{z:.{digits}f}" if np.isfinite(z) else "—",color=color,
                ha="center",va="center",fontsize=10.5,weight="bold")


def boundaries(f,m,r):
    fig,(a,b,c,d)=page(3,"The largest integral can switch away from the boundary",
        "Top   Continuous central row. Bottom   Weighted sheets, v = +5 µm, 5 µm pitch, close pair and equal scattering.",
        "Switches use bracket midpoints. Width uses the outer edges of contiguous two-peak bins. D scores linked pairs only, assuming known relative scattering.")
    fig.subplots_adjust(left=.14,right=.966,wspace=.40)
    ratios=["0.5","1","2"]
    values=np.array([[f[f"results/{key}/r{j}/integral_bracket"][2,0,1].mean()
                      for j in range(3)] for key in PAIRS])
    equal=np.array([f[f"results/close/r{j}/equal_signal_um"][2,1] for j in range(3)])
    caption(a,"A    Switch minus geometric center (µm)","","B / A scattering per µm")
    heat(a,values,LABELS,ratios,5,"RdBu_r",2)
    caption(b,"B    Switch minus equal signal (µm)","","B / A scattering per µm")
    heat(b,values-equal,LABELS,ratios,2,"RdBu_r",2)
    labels=["Depth","Height","Combined","Mirror"]
    offsets=[f"{x:g}" for x in f["phase"][:]*5]
    g=f["results/close/r1"]
    width=g["linked_extent"][:4,9:17,2,1]-g["width_um"][:4,2][:,None]
    caption(c,"C    Overlap width error (µm)","","Sheet offset (µm)")
    heat(c,width,labels,offsets,10,"RdBu_r",1)
    caption(d,"D    Mean absolute B length error (µm)","","Sheet offset (µm)")
    heat(d,100*g["corrected_mae"][:4,9:17,2],labels,offsets,15,"YlGnBu",1)
    return fig


def constraints(f,m,r):
    fig,(a,b,c,d)=page(4,"What can the sheets and neighboring rows tell us?",
        "Full aperture transmission, finite Gaussian sheets. A–C follow the shorter chord in each mixed ray, with B selected at equality.",
        "D tests an ideal library of ten planes, including reversed depth order. The final step uses labeled sheet heights. This is a synthetic discrimination test.")
    q=m["sampling"][:4][::-1]
    inds=np.arange(len(q))
    caption(a,"A    Missing counts and missing intensity","Share missed (%)","Sheet spacing (µm)")
    for sign,series,color,text in [(-1,[100*x["missed"]/x["trials"] for x in q],GOLD,"Count"),
                                   (1,[100*x["intensity_loss"] for x in q],TEAL,"Integrated signal, r = 1")]:
        bars=a.bar(inds+sign*.19,series,color=color,width=.36,label=text)
        a.bar_label(bars,fmt="%.2f",padding=3,fontsize=10)
    a.set(xticks=inds,xticklabels=[f"{x['pitch_um']:g}" for x in q],ylim=(0,25))
    a.legend(fontsize=10)
    caption(b,"B    At 5 µm pitch, count alone is ambiguous","True chord length (µm)","Number of intersecting sheets")
    for k,count,lo,hi,_ in r["pitch"][1]["hit_groups"]:
        b.plot([k,k],[lo,hi],color=BLUE,lw=6,solid_capstyle="round")
        b.text(k+.09,(hi+lo)/2,f"{lo:.1f}–{hi:.1f}",fontsize=10,va="center")
    b.set(xticks=range(5),xlim=(-.4,4.98),ylim=(-2,54))
    caption(c,"C    First and last hits bound the chord","Median interval width (µm)","Sheet spacing (µm)")
    seq=r["pitch"][:4][::-1]
    h=c.bar(inds,[x["median_interval_um"] for x in seq],width=.58,color=TEAL)
    c.bar_label(h,fmt="%.2f",padding=3)
    c.set(xticks=inds,xticklabels=[f"{x['pitch']:g}" for x in seq],ylim=(0,42))
    caption(d,"D    Candidate planes matching the height tilt","","Remaining candidates out of ten")
    h=d.barh(np.arange(4),list(map(len,r["reverse_control"])),height=.56,color=[GRAY,GRAY,BLUE,TEAL])
    d.bar_label(h,padding=4)
    d.set(yticks=range(4),yticklabels=["Center pixel","Center row","Three rows","+ sheets"],ylim=(3.6,-.6),xlim=(0,10))
    return fig


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run=parser.parse_args().run.resolve(strict=True)
    if run.parent!=RUNS:
        parser.error("Use the saved synthetic budget directory")
    meta=load_checked(run)
    manifest=dict(source=digest(Path(__file__).resolve()),summary=digest(run/"summary.json"),
                  review=digest(run/"review.json"),matplotlib=mpl.__version__)
    report=json.loads((run/"review.json").read_text())
    if report["budget"]!=meta["output_sha256"] or report["code"]!=digest(Path(__file__).with_name("review_s05_budget.py")):
        raise ValueError("Stale review")
    out=run/"figures"
    out.mkdir()
    with h5py.File(run/"budget.h5","r") as data:
        for i,draw in enumerate([budget,gradients,boundaries,constraints],1):
            path=out/f"{i:02}-{draw.__name__}.png"
            with path.open("xb") as fp:
                draw(data,meta,report).savefig(fp,dpi=150,format="png")
            manifest[path.name]=digest(path)
    with (out/"manifest.json").open("x") as fp:
        json.dump(manifest,fp,indent=2)
