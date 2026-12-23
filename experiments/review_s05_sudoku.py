"""Paired check of S05 order proposals, registration and held-out observations."""
from pathlib import Path
import sys
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_sudoku import (RESULTS, RAYS, local, digest, read, save, identity, checked)
from sudoku_scene import key


def load(name):
    path = local(RESULTS/name)
    if path.parent!=RESULTS:
        raise ValueError("Expected a local S05 study")
    for file in ("baseline.h5","sweep.h5"):
        checked(path/file)
    meta = read(path/"sweep.json")
    for k,v in meta["outputs"].items():
        assert v==digest(local(path/k))
    with h5py.File(path/"baseline.h5") as f,h5py.File(path/"sweep.h5") as h:
        assert h.attrs["baseline"]==digest(path/"baseline.h5")
        data = {k:f[k][:] for k in ("ray","angle","envelope","eligible_index","six_peak_owner")}
        data["owner"] = [h[str(i)+"/owner"][:] for i in [0,5]]
    return meta,data


def review(left,right,output):
    a,d = load(left)
    b,e = load(right)
    assert a["parents"]==b["parents"]
    np.testing.assert_array_equal(d["six_peak_owner"],e["six_peak_owner"])
    count = np.bincount(d["ray"],minlength=6300)
    rows = []
    for x,y in zip(d["owner"],e["owner"]):
        both = (x>=0)&(y>=0)
        crowded = both & (count[:,None]>6)
        rows.append(dict(common=both.sum(),same=(x[both]==y[both]).sum(),
                         crowded=crowded.sum(),same_crowded=(x[crowded]==y[crowded]).sum()))
    path = RESULTS/left
    assert digest(local(path/"reference.h5"))==read(path/"baseline.json")["outputs"]["reference.h5"]
    with h5py.File(path/"reference.h5") as f:
        ref = {k:f[k][:] for k in ("site","ray","depth","angle","held","index")}
    forward = local(RESULTS/"s05-4b-v1/forward.h5")
    assert digest(forward)==read(forward.with_name("matches.json"))["outputs"]["forward.h5"]
    with h5py.File(forward) as f:
        old = f["layer_index"][:]*2000+f["pixel"][:]
    core = ref["ray"]-2520
    use = (core>=0)&(core<1260)
    assert np.isin(ref["index"][use]*2000+core[use],old).all()
    ix = ref["held"]
    checks = []
    for owner in d["owner"]:
        j = owner[ref["ray"][ix],ref["depth"][ix]]
        dist = np.linalg.norm(d["angle"][j]-ref["angle"][ix],axis=1)
        checks.append((j>=0)&(dist<=.1))
    for matches,k in zip(checks,(0,5)):
        assert matches.sum()==a["tests"][k]["held"]["hits"]
    with h5py.File(RAYS) as h:
        assert digest(RAYS)==a["parents"]["rays"]
        ranks = h["projection/local_rank"][:][d["eligible_index"]]
    output.mkdir()
    draw(a["tests"][:6],d,ref,ranks,output/"s05.png")
    save(output/"review.json",dict(**identity(),parents=[digest(RESULTS/k/"sweep.json") for k in (left,right)],
         stability=rows,core_footprints=use.sum(),lost=(checks[0]&~checks[1]).sum(),
         gained=(~checks[0]&checks[1]).sum(),figure=digest(output/"s05.png")))
    print(rows)


def draw(t,d,ref,ranks,path):
    navy,teal,orange = "#132e47","#00786e","#bc5919"
    plt.rcParams.update({"font.size":10,"text.color":navy,"axes.labelcolor":navy,
                         "axes.titlecolor":navy,"axes.titleweight":"bold","axes.spines.top":False,
                         "axes.spines.right":False,"axes.edgecolor":"#c5d0d9"})
    fig = plt.figure(figsize=(13,8.4))
    fig.text(.06,.95,"S05   /   How much do measured layers help?",weight="bold",fontsize=21)
    fig.text(.06,.91,"TF57 redo 8.1    •    4×4    •    25 detector rows    •    7,509 held-out layer peaks    •    0.10° angular tolerance")
    ax,bx = fig.add_axes([.075,.54,.40,.29]),fig.add_axes([.55,.54,.41,.29])
    ax.set_title("A    Coverage and agreement",loc="left",pad=13)
    for val,color,label in [([r["fill"] for r in t],navy,"Envelope filled"),
                           ([r["held"]["agree"] for r in t],teal,"Agreement among predictions"),
                           ([r["held"]["recovery"] for r in t],orange,"Matches / all test peaks")]:
        ax.plot(range(6),100*np.array(val),"-o",color=color,label=label,lw=2)
    ax.set(xticks=range(6),xticklabels=[len(r["layers"]) for r in t],ylim=(0,80),
           ylabel="Percent",xlabel="Supplied sheets · placement varies")
    ax.grid(axis="y",alpha=.15)
    ax.legend(frameon=False,fontsize=9,ncol=1,loc="center left",bbox_to_anchor=(.01,.49))
    bx.set_title("B    Same test peaks, four predictions",loc="left",pad=13)
    c = t[-1]["controls"]
    for i,(k,label) in enumerate(zip(["prior","dominant","baseline","reverse"],
                                    ["Nine priors","Dominant peak","Projection only","Reversed depth"])):
        x = 100*c[k]["agree"]
        bx.barh(3-i,x,color=[teal,navy,navy,"#8096a5"][i],height=.73)
        bx.text(.6,3-i,label,color="white",va="center",weight="bold")
        bx.text(x+.4,3-i,f"{x:.1f}%",va="center")
    bx.set(yticks=[],xlim=(0,31),xlabel=f"Agreement on {c['prior']['total']:,} shared observations (%)")
    cx = fig.add_axes([.075,.16,.885,.23])
    cx.set_title("C    P05 · Nine peaks, one retained order, zero matches on six withheld observations",loc="left",pad=21)
    p = 3147
    ix = np.flatnonzero(ref["ray"]==p)
    colors = key()/255.
    def rgb(ang):
        i,j = np.clip(((ang-[1.5,10.45])*255/[4.,3.9]).astype(int),0,255)
        return colors[i,j]
    for row,owner in enumerate(d["owner"]):
        x = np.flatnonzero(d["envelope"][p])
        cx.bar(x,np.ones(len(x))*.65,bottom=1-row-.325,width=1,
               color=[rgb(d["angle"][j]) if j>=0 else "#e4ebef" for j in owner[p,x]])
        for j in np.unique(owner[p,x]):
            if j>=0:
                cx.text(np.mean(x[owner[p,x]==j]),1-row,str(ranks[j]),ha="center",va="center",
                        fontsize=8,bbox=dict(fc="white",ec="none",alpha=.84,pad=1))
    for i in ix:
        k = ref["site"][i,2]
        dep = ref["depth"][i]
        pair = ix[ref["depth"][ix]==dep]
        y = 2+.32*(list(pair).index(i)-(len(pair)-1)/2)
        cx.scatter(dep,y,s=110,marker="s" if k%2 else "o",c=[rgb(ref["angle"][i])],edgecolors=navy)
        if i==pair[0]:
            cx.text(dep,2.45,str(k),ha="center",fontsize=9)
            cx.axvline(dep,color="#c5d0d9",lw=.7,zorder=-1)
    cx.set(yticks=[0,1,2],yticklabels=["Nine priors","Projection","Layers"],xlim=(x[0]-1,x[-1]+1),
           ylim=(-.5,2.8),xlabel="Depth bin D along incident beam · 2.655 µm per bin along the registered ray")
    fig.text(.075,.054,"Squares show supplied layers. Circles show withheld layers. Gray bins are unresolved. Numbers on segments are projection peak IDs.")
    fig.text(.075,.027,"Darfix colors encode measured angles. Agreement is a sparse experimental check. The outer envelope includes internal phase gaps.",color="#4a6477")
    fig.savefig(path,dpi=160)
    plt.close(fig)


if __name__=="__main__":
    folder = local(RESULTS/sys.argv[3])
    if folder.parent!=RESULTS:
        raise ValueError("Expected fresh local results directory")
    review(sys.argv[1],sys.argv[2],folder)
