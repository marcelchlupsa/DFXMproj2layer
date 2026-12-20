"""Stage 4B review figures. No selection of fitted parameters."""
import argparse
from pathlib import Path
import sys

import h5py
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from build_populations import ROOT,verify,identity,digest,save,records

INK,BLUE,RED,GRAY = "#142f46","#007ba0","#c34621","#687b89"
COLORS = ["#ad3371","#665cc2","#007a87","#e67b13","#2056ab","#688939","#a3491f","#58585d"]


def export(fig,path):
    with path.open("xb") as fp:
        fig.savefig(fp,dpi=155,facecolor="white",bbox_inches="tight")
    plt.close(fig)


def heading(fig,title,line):
    fig.text(.055,.945,title,fontsize=19,weight="bold")
    fig.text(.055,.897,line,fontsize=11,color=GRAY)


def column(rows,k):
    return np.array([float(r[k]) for r in rows])


def sheet(out,g,dest):
    fig = plt.figure(figsize=(14,8))
    heading(fig,"One illuminated sheet preserves depth order",
            "Layer 45   /   4×4 column 145   /   Downward on this page means increasing saved detector row. Depth zero is the layer crop center.")
    boxes = [(.06,.28,.29,.52),(.405,.28,.115,.52),(.575,.28,.115,.52),(.75,.28,.16,.52)]
    a,b,c,d = [fig.add_axes(v) for v in boxes]
    dy = g["dy"][()]
    a.imshow(g["image"][:],cmap="gray",vmin=25,vmax=53,extent=(49.5,174.75,100.5*dy,-100.5*dy),aspect="auto")
    a.axvline(145,color="#31ffe3",lw=1.8)
    a.set(xlabel="Layer column (4×4)",ylabel="Nominal incident depth D (µm)",title="Registered PCT slice")
    b.plot(g["trace"][:],g["depth"][:],color=INK,lw=1.5)
    b.axvspan(17.25,42,color="#d2ecec")
    b.set(xlabel="PCT intensity",title="Cut at 145",xlim=(10,65))
    rows = records(out/"sheet-peaks.csv")
    labels = list(dict.fromkeys(r["population"] for r in rows))
    handles = []
    for color,k in zip(COLORS,labels):
        group = [r for r in rows if r["population"]==k]
        size = 20+100*np.sqrt(column(group,"counts")/1250)
        depth = column(group,"depth")
        c.scatter(column(group,"phi"),depth,s=size,c=color,edgecolors="white",linewidth=.6)
        d.scatter(column(group,"mu"),depth,s=size,c=color,edgecolors="white",linewidth=.6)
        handles.append(Line2D([],[],marker="o",linestyle="",markersize=8,color=color,label="L"+k))
    c.set(xlabel="φ (°)",title="Peak φ",xlim=(4.04,5.17))
    d.set(xlabel="μ (°)",title="Peak μ",xlim=(10.45,13.55))
    for ax in [a,b,c,d]:
        ax.set_ylim(52,-115)
        ax.set_yticks(np.arange(-100,51,25))
        if ax!=a:
            ax.grid(axis="y",color="#cdd7de",lw=.6)
            ax.set_axisbelow(True)
        ax.set_title(ax.get_title(),pad=15,weight="bold")
    slope,intercept = np.polyfit(g["depth"][:],g["projected"][:,1],1)
    sec = d.secondary_yaxis("right",functions=(lambda v:intercept+slope*v,lambda v:(v-intercept)/slope))
    sec.set_ylabel("Predicted TF57 row (4×4)")
    for ax in [b,c,d]:
        ax.axhline((56-intercept)/slope,color=RED,ls="--",lw=1.2)
    fig.legend(handles=handles,loc="center",bbox_to_anchor=(.5,.16),frameon=False,ncol=8)
    fig.text(.055,.078,"Color = candidate 3D population. Larger symbols indicate more assigned counts. The dashed line maps to projection row 56.",fontsize=11)
    fig.text(.055,.036,"The shaded 17.25–42 PCT window is a contrast check. The incident depth scale is 5.94 µm per 4×4 layer row, or 5.46 µm on the registered PCT path.",fontsize=10,color=GRAY)
    export(fig,dest/"lamella.png")


def ray(out,g,dest):
    fig = plt.figure(figsize=(13,8.3))
    heading(fig,"One projection pixel combines several sheet heights",
            "TF57 redo 8.1   /   Column 163, row 56   /   Layer 45 supplies 23% of the predicted integrated signal here.")
    axes = [fig.add_axes([.065+.315*j,.475,.255,.31]) for j in range(3)]
    grid = g["grid"][:]
    predicted = g["predicted"][:]
    measured = g["measured"][:]
    for j,(ax,signal,title) in enumerate(zip(axes,[measured,predicted.sum(0),predicted[45]],
                        ["Measured projection","Sum of 48 sheets","Layer 45 contribution"])):
        im = signal.reshape(41,40)
        ax.pcolormesh(grid[1].mean(0),grid[0].mean(1),np.sqrt(im/im.max()),
                      shading="nearest",cmap="inferno",vmin=0,vmax=1)
        ax.set(xlim=(10.55,12.85),ylim=(2.35,5.15),xlabel="μ (°)")
        ax.set_title(title,pad=11,weight="bold")
        if j==0:
            ax.set_ylabel("φ (°)")
        for n,r in enumerate(records(out/"ray-peaks.csv")[:3]):
            x,y = float(r["mu"]),float(r["phi"])
            ax.scatter(x,y,s=500,facecolor="none",edgecolor="#59ebfc",lw=1.15)
            ax.text(x+.17,y+.13,str(n+1),color="white",weight="bold")
    ax = fig.add_axes([.075,.135,.42,.215])
    rates = g["rate"][:]
    ax.bar(np.arange(48),rates/rates.sum()*100,color=[RED if i==45 else BLUE for i in range(48)])
    ax.set(xlim=(36.4,47.6),xlabel="Layer index",ylabel="Predicted share (%)")
    ax.set_xticks(range(37,48))
    fig.text(.545,.305,"Measured domains and layer overlap",weight="bold",fontsize=13)
    fig.text(.545,.242,"1     Layers 42 and 43 share the predicted overlap.",fontsize=11)
    fig.text(.545,.19,"2     Four measured cells, no predicted overlap.",fontsize=11,color=RED)
    fig.text(.545,.138,"3     Layer 45 supplies 91% of this domain’s overlap.",fontsize=11)
    fig.text(.065,.035,"Maps use the square root of each panel’s peak-normalized rate. Rings mark measured centers. Bar shares use all 48 sheets in the denominator.",color=GRAY,fontsize=10)
    export(fig,dest/"superposition.png")


def summary(out,dest):
    fig = plt.figure(figsize=(13,8))
    heading(fig,"Shorter paths tend to have fewer angular peaks",
            "S05   /   4×4 detector bins   /   Registered PCT path diagnostic and population correspondence")
    a,b,c,d = [fig.add_axes(box) for box in [(.08,.54,.39,.26),(.58,.54,.36,.26),(.08,.12,.39,.26),(.58,.12,.36,.26)]]
    data = records(out/"edge.csv")
    span = column(data,"C_span")
    use = (span>0)&(column(data,"C_coverage")==1)
    x = column(data,"column")
    n = column(data,"native")
    a.plot(x,span,lw=1.6,color=BLUE,label="PCT envelope")
    a.plot(x,column(data,"C42"),color=GRAY,lw=1,label="Window length")
    a.legend(loc="lower center",ncol=2,fontsize=8,frameon=True)
    a.set(xlim=(74,176),xlabel="Detector column",ylabel="Sampled path (µm)",title="Row 100   /   PCT path lengths")
    b.scatter(span[use],n[use],s=23,alpha=.7,c=BLUE,edgecolor="white",lw=.35)
    b.set(xlabel="PCT envelope (µm)",ylabel="Eligible native peaks",title="88 intersecting rays   /   Spearman ρ = 0.70")
    rows = [v for v in records(out/"coverage.csv") if v["rule"]=="base"]
    for j,region in enumerate(["development","reserve"]):
        group = [r for r in rows if r["region"]==region]
        c.barh(np.arange(3)+.34*(j-.5),100*column(group,"ref_seen")/column(group,"ref_sites"),
               height=.31,color=[BLUE,GRAY][j],label=region.capitalize())
    c.set_yticks([0,1,2],["Dominant","Native","Split"])
    c.set(xlim=(0,72),xlabel="Layer population–site pairs matched (%)",title="Coverage of the projected layer catalog")
    c.legend(loc="lower right",frameon=False,fontsize=9)
    common = [r for r in records(out/"paired.csv") if r["rule"]=="base" and r["support"]=="common"]
    for j,region in enumerate(["development","reserve"]):
        q = [r for r in common if r["region"]==region]
        maps = [{r["layer"]:float(r["equal_deg"]) for r in q if r["method"]==method} for method in ("native","split")]
        ids = sorted(maps[0])
        d.scatter(*[[a[k] for k in ids] for a in maps],s=30,c=[BLUE,RED][j],alpha=.75,label=region.capitalize())
    lim = max(float(r["equal_deg"]) for r in common)*1.06
    d.plot([0,lim],[0,lim],ls="--",lw=1,c=GRAY)
    d.set(xlim=(0,lim),ylim=(0,lim),xlabel="Native mean offset (°)",ylabel="Split mean offset (°)",title="Same layer populations   /   equal site weights")
    d.legend(frameon=False,fontsize=9)
    for ax in (a,b,c,d):
        ax.set_title(ax.get_title(),weight="bold",pad=10)
    export(fig,dest/"comparison.png")


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Local results only")
    for name in ("depth","matches","score"):
        verify(out,name)
    dest = out/"review-v2"
    dest.mkdir()
    plt.rcParams.update({"text.color":INK,"axes.labelcolor":INK,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.titlesize":12,"font.size":10})
    with h5py.File(out/"depth.h5") as h:
        sheet(out,h["sheet"],dest)
        ray(out,h["ray"],dest)
    summary(out,dest)
    save(dest/"review.json",dict(**identity(),parent=digest(out/"score.json"),code=digest(Path(__file__).resolve()),
         outputs={k:digest(dest/k) for k in ("lamella.png","superposition.png","comparison.png")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve(strict=True))
