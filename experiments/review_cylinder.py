"""Replot verified center-ray results without re-running reconstruction."""
import csv
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import h5py

sys.path.insert(0,str(Path(__file__).resolve().parent))
from cylinder_challenge import RUNS,SHAPE,D,U,V,u,v,verify,digest,save

COLORS = ["#fafafa","#262c39","#acb5c4","#8454b0","#ce512e","#009881"]
STATUS = ["Outside","α","Unreached","Competing","Wrong","Correct"]
PARENTS = ListedColormap(COLORS[:2]+list(plt.cm.tab20.colors[:15]))
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})


def write(fig,out,name):
    fig.savefig(out/(name+".png"),dpi=170,facecolor="white")
    plt.close(fig)


def key(fig):
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(COLORS,STATUS)],
               loc="outside lower center",ncol=6,frameon=False)


def detector(ax,x,title,high,cmap="viridis"):
    im = ax.imshow(x.reshape(SHAPE),extent=(-49,49,-63,63),origin="lower",
                   vmin=0,vmax=high,cmap=cmap,interpolation="nearest")
    ax.set(title=title,xlabel="U (µm)",ylabel="v (µm)")
    ax.figure.colorbar(im,ax=ax,shrink=.62)


def fields(root):
    g = root["0.0/empirical"]
    a = g["hybrid/assignment"][:]
    correct = g["hybrid/evaluation/correct"][:]
    t = root["truth"][:]
    parent = root["parts"][:]["parent"]
    truth = np.where(t>=0,parent[t]+2,root["envelope"][:].astype(int))
    score = np.select([correct,a>=0,a==-2,t>=0,truth==1],[5,4,3,2,1],0)
    return g,a,truth,score


def section(ax,data,title,palette=PARENTS,rows=None):
    if rows is None:
        rows = v==0
    ax.imshow(data[rows],extent=(-50,50,-49,49),origin="lower",cmap=palette,
              vmin=0,vmax=palette.N-1,interpolation="nearest")
    ax.set(title=title,xlabel="D (µm)",ylabel="U (µm)")


def comparisons(ax,rows,labels):
    x = np.arange(len(labels))
    for k,(field,title,color) in enumerate([("geometric","Accessible","#6f6e99"),
                ("coverage","Assigned","#2d729e"),("correct","Correct / β","#009881"),
                ("mean_iou","Mean IoU","#ce512e")]):
        ax.bar(x+(k-1.5)*.19,[float(r[field]) for r in rows],.18,label=title,color=color)
    ax.set_xticks(x,labels)
    ax.set(ylim=(0,1.04),ylabel="Fraction",title="Empirical noise · inherited angles · hybrid")
    ax.legend(ncol=4,loc="upper center",bbox_to_anchor=(.5,-.15),frameon=False)


def review(out,f,rows):
    fig,axes = plt.subplots(2,3,figsize=(10,7),layout="constrained")
    for ax,name in zip(axes,["cube0.0","cyl0.0"]):
        root = f[name]
        parents = root["truth"][:]+2
        section(ax[0],parents,name[:3]+" · v = 0 µm")
        ax[1].imshow(parents[u==0],origin="lower",extent=(-50,50,-63,63),
                     cmap=PARENTS,vmin=0,vmax=16,interpolation="nearest")
        ax[1].set(title="Central longitudinal section",xlabel="D (µm)",ylabel="v (µm)")
        detector(ax[2],root["total"][:],"Inclined length (µm)",106)
    fig.suptitle("The same 15 grains on the matched detector grid")
    fig.legend(handles=[Patch(color=PARENTS(i+2),label=f"G{i}") for i in range(15)],
               loc="outside lower center",ncol=8,frameon=False)
    write(fig,out,"specimens")
    fig,axes = plt.subplots(2,4,figsize=(12,7),layout="constrained")
    for ax,name in zip(axes,["cyl0.0","cyl6.25"]):
        root = f[name]
        g,a,t,score = fields(root)
        detector(ax[0],g["audit/ntrue"][:],"True signatures",6)
        detector(ax[1],g["audit/detected"][:],"Detected · + seeds",6)
        seed = g["ray"][:][g["seed"][:]]
        ax[1].scatter(u[seed],v[seed],c="white",s=6,marker="+",linewidths=.6)
        section(ax[2],t,"True parent")
        section(ax[3],score,"Hybrid",ListedColormap(COLORS))
    key(fig)
    fig.suptitle("β only (top) and 6.25 µm plates (bottom) · empirical noise · sections at v = 0 µm")
    write(fig,out,"recovery")
    fig,axes = plt.subplots(2,2,figsize=(12,6.5),layout="constrained")
    comparisons(axes[0,0],rows,[r["case"].replace("cube","Box\n").replace("cyl","Cyl\n") for r in rows])
    for name in ["cube0.0","cyl0.0"]:
        x = f[name+"/total"][:]
        axes[0,1].hist(x[x>0],bins=np.arange(0,111,5),histtype="step",lw=2,label=name)
    axes[0,1].set(xlabel="Inclined path (µm)",ylabel="Occupied rays")
    axes[0,1].legend()
    root = f["cyl0.0"]
    g,a,t,score = fields(root)
    for ax,mask in zip(axes[1],[(score==5).sum(1),(score==4).sum(1)]):
        i = mask.argmax()
        centers = g.parent["centers"][:]
        for k,color,axis in [(0,"#226f9a","φ"),(1,"#b25030","μ")]:
            ax.step(D,np.where(t[i]>=2,centers[t[i]-2,k],np.nan),where="mid",
                    color=color,label=axis+" true",lw=2.5)
            ax.plot(D,np.where(a[i]>=0,g["angle"][:][a[i],k],np.nan),"--",color="black",
                    label="Hybrid" if not k else None,lw=1.1)
        ax.set(xlabel="D (µm)",ylabel="Angle (°)",title=f"U = {u[i]:g}, v = {v[i]:g} µm   ·   "
               f"{(score[i]==5).sum()} correct, {(score[i]==4).sum()} wrong")
        ax.legend(ncol=3,fontsize=8)
    write(fig,out,"diagnostics")


def main(source,target,plot):
    if source.parent!=RUNS or target.parent!=source:
        raise ValueError("Use a fresh subdirectory of the study")
    verify(source,"study")
    target.mkdir()
    with h5py.File(source/"study.h5") as f, (source/"scores.csv").open() as csvfile:
        rows = [r for r in csv.DictReader(csvfile) if r["method"]=="hybrid"
                and r["step"]=="0.0" and r["noise"]=="empirical"]
        plot(target,f,rows)
    save(target/"figures.json",dict(study=digest(source/"study.json"),script=digest(Path(sys.argv[0]).resolve()),
         common=digest(Path(__file__)),outputs={p.name:digest(p) for p in target.iterdir()}))


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),review)
