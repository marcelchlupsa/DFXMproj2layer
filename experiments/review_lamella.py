"""Review morphology against the frozen cylinder and record replay inputs."""
from pathlib import Path
import sys
import csv
import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

sys.path.insert(0,str(Path(__file__).resolve().parent))
import review_cylinder as plot
from cylinder_challenge import RUNS,CUBE,U,D,u,v,SHAPE,digest,verify,save,table
from lamella_challenge import cross_gap,verified_paths

CONTROL = RUNS/"4c4d-cylinder-v1"


def freeze(out,f,control):
    cases = []
    def add(split,folder,case,step,level):
        cube = folder in CUBE
        root = f"{case}/{step}"
        for kind in ("clean","empirical"):
            source = "challenge" if cube else "study"
            file = folder/(source+".h5")
            cases.append(dict(split=split,level=level,file=file.relative_to(RUNS).as_posix(),
                 sha256=hashes[folder],case=case,step=step,noise=kind,
                 inputs=root+"/"+kind if cube else "inputs/"+root+"/"+kind))
    folders = [CUBE[0],CONTROL,out.parent]
    hashes = {folder:verify(folder,kind)["outputs"][kind+".h5"]
              for folder,kind in zip(folders,["challenge","study","study"])}
    add("development",CUBE[0],"0.0",0.,"reference")
    add("development",CONTROL,"cyl0.0",0.,"reference")
    add("development",CONTROL,"cyl6.25",0.,"intermediate")
    add("development",out.parent,"short",0.,"tip")
    add("development",out.parent,"H30",.12,"intermediate")
    add("development",out.parent,"tiltAlt",0.,"hard")
    add("reserved",CONTROL,"cyl3.125",0.,"no seeds")
    add("reserved",out.parent,"U60",.4,"distinct")
    add("reserved",out.parent,"grazing",0.,"hard")
    add("reserved",out.parent,"tilted",0.,"combined")
    add("reserved",out.parent,"slot",0.,"lost connection")
    add("reserved",out.parent,"thin",0.,"false connection")
    save(out/"suite.json",dict(schema="frozen-1",cases=cases,future_noise_seed=440405,
         warning="Baseline scored all cases. Reserve prospectively. Cube uses explicit allowlist in report."))
    rows = []
    for key in ("cyl0.0","cyl6.25","cyl10.0","cyl3.125"):
        root = control[key]
        parts,length = root["parts"][:],root["length"][:]
        ids = root["truth"][:]
        many = np.zeros_like(ids,bool)
        n = m = 0
        for band in np.unique(parts["band"]):
            which = parts["band"]==band
            count = (length[:,which]>1e-8).sum(1)
            n += (count>0).sum()
            m += (count>1).sum()
            many |= (count[:,None]>1)&(ids>=0)&which[ids]
        for kind in ("clean","empirical"):
            for method in ("population","direct","hybrid"):
                g = root["0.0/"+kind+"/"+method]
                rows.append(dict(case=key,noise=kind,method=method,runs=n,multi=m,
                          fraction=m/n,samples=many.sum(),correct=g["evaluation/correct"][:][many].mean()))
    table(out/"reference_intervals.csv",rows)


def panels(out,f,control):
    fig,axes = plt.subplots(4,4,figsize=(13,12),layout="constrained")
    for row,root,title in zip(axes,[control["cyl6.25"],f["H30"],f["aligned"],f["tiltAlt"]],
                              ["Full D","Full +30°","Aligned","Staggered +30°"]):
        g,_,truth,score = plot.fields(root)
        plot.section(row[0],truth,title+" · parents")
        accessible = g["audit/accessible"][:].sum(1)
        size = root["support"][:].sum(1)
        fraction = accessible/np.maximum(1,size)
        plot.detector(row[1],fraction,"Material access · + seeds",1)
        seeds = g["ray"][:][g["seed"][:]]
        row[1].scatter(u[seeds],v[seeds],c="#ef472f",marker="+",linewidths=.7,s=9)
        plot.detector(row[2],root["runs"][:],"β intervals",9)
        plot.section(row[3],score,"Hybrid",ListedColormap(plot.COLORS))
    fig.suptitle("Sections at v = 0 µm and detector maps  /  inherited angles · empirical noise")
    plot.key(fig)
    plot.write(fig,out,"morphology")


def paths(out,f):
    fig,axes = plt.subplots(2,3,figsize=(12,7),layout="constrained")
    for col,key in enumerate(["short","slot","thin"]):
        root = f[key]
        g,a,truth,score = plot.fields(root)
        t = root["truth"][:]
        support = t>=0
        left,right,wrap,_ = cross_gap(support,t,root["parts"][:])
        pred = g["hybrid/component"][:]
        match = (pred[left]>=0)&(pred[left]==pred[right])
        both = (score[left]==5)&(score[right]==5)
        keep = (wrap&match&both if key=="short" else wrap if key=="slot" else ~wrap&match&both)
        ids = np.flatnonzero(keep)
        i = ids[np.argmin(abs(v[left[0][ids]]))]
        r = left[0][i]
        if key=="short":
            assert verified_paths(pred,t,score==5,left,right,np.arange(len(wrap))==i)==1
        rows = v==v[r]
        plot.section(axes[0,col],truth,f"{key} · v = {v[r]:g} µm",rows=rows)
        plot.section(axes[1,col],score,["Correct detour","Lost detour","False continuity"][col],
                     ListedColormap(plot.COLORS),rows)
        for ax in axes[:,col]:
            ax.scatter(D[[left[1][i],right[1][i]]],[u[r]]*2,facecolors="none",
                       edgecolors="black",linewidths=1.2,s=45)
            if key=="slot":
                ax.axhline(48.6,ls="--",color="black",lw=1)
    fig.suptitle("Rings mark paired β samples across α  /  connectivity is scored in 3D")
    plot.key(fig)
    plot.write(fig,out,"connections")
    fig,axes = plt.subplots(2,1,figsize=(10,5),layout="constrained")
    root = f["grazing"]
    g,a,truth,score = plot.fields(root)
    row = ((score==4)&root["inside_multi"][:]).sum(1).argmax()
    centers = g.parent["centers"][:]
    t = root["truth"][row]
    for j,ax in enumerate(axes):
        for p in np.unique(t[t>=0]):
            mask = t==p
            h = root["parts"][p]["parent"]
            ax.axvspan(D[mask].min()-.3125,D[mask].max()+.3125,color=plot.PARENTS(h+2),alpha=.28)
            ax.text(D[mask].mean(),.91,f"G{h}",ha="center",transform=ax.get_xaxis_transform())
        ax.step(D,np.where(t>=0,centers[t,j],np.nan),where="mid",label="True center",color="#203357")
        ax.plot(D,np.where(a[row]>=0,g["angle"][:][a[row],j],np.nan),ls="--",
                label="Hybrid",color="#bf4628",lw=2)
        ax.margins(y=.25)
        ax.set(ylabel=["φ (°)","μ (°)"][j],xlabel="D (µm)",xlim=(-50,50))
    axes[0].legend(loc="lower right",ncol=2)
    fig.suptitle(f"Near-parallel plates  /  U = {u[row]:g}, v = {v[row]:g} µm  /  "
                 f"{root['runs'][row]} β interval, {g['audit/eligible'][row]} eligible peaks")
    plot.write(fig,out,"interval")


def review(out,f,rows):
    verify(CONTROL,"study")
    with h5py.File(CONTROL/"study.h5") as control:
        freeze(out,f,control)
        panels(out,f,control)
    paths(out,f)
    with (CONTROL/"scores.csv").open() as src:
        ref = [r for r in csv.DictReader(src) if r["method"]=="hybrid" and r["step"]=="0.0"
               and r["noise"]=="empirical" and r["case"] in ("cyl0.0","cyl6.25")]
    fig,axes = plt.subplots(2,1,figsize=(11,6.5),layout="constrained")
    for ax,group in zip(axes,[ref+rows[:7],ref+rows[7:]]):
        names = [r["case"].replace("cyl0.0","β only").replace("cyl6.25","Full D") for r in group]
        plot.comparisons(ax,group,names)
    plot.write(fig,out,"performance")


if __name__=="__main__":
    plot.main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),review)
