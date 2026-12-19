"""Explain S05 evidence and the three 3A estimators from the frozen saved outputs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/legacy-stage-0b4"
INK, GRAY, A, B, ONE = "#152942", "#4a6177", "#086898", "#bc491c", "#7853a0"
GREEN = "#007768"
plt.rcParams.update({"font.size":11, "text.color":INK, "axes.labelcolor":INK,
                     "axes.titlecolor":INK, "xtick.color":GRAY, "ytick.color":GRAY,
                     "axes.spines.top":False, "axes.spines.right":False})


def sha(path):
    if path.resolve(strict=True) != path or not path.is_relative_to(ROOT):
        raise ValueError("Unexpected input path")
    with path.open("rb") as fp:
        return hashlib.file_digest(fp,"sha256").hexdigest()


def table(path):
    with path.open(encoding="utf8",newline="") as fp:
        return list(csv.DictReader(fp))


def save(fig,path):
    with path.open("xb") as fp:
        fig.savefig(fp,format="png",dpi=145)
    plt.close(fig)


def evidence(d,out):
    def at_p05(name):
        return [row for row in table(DATA/"s05_hidden"/name)
                if (int(row["column"]),int(row["row"]))==(125,100)]
    peaks = at_p05("projection_peaks.csv")
    overlaps = at_p05("overlaps.csv")
    blend, = at_p05("blends.csv")
    np.testing.assert_array_equal([int(r["projection_id"]) for r in peaks],d["projection_ids"])
    links = {}
    for row in peaks:
        i = int(row["local_id"])
        matches = sorted(set(int(q["layer"]) for q in overlaps
                             if q["projection_id"]==row["projection_id"] and q["match"]=="True"))
        if bool(matches) != (row["supported"]=="True"):
            raise ValueError("Overlap evidence differs from saved peak flags")
        links[i] = matches
    if (blend["local_id"],blend["main_layer"],blend["offset_layer"]) != ("13","30","31"):
        raise ValueError("Unexpected candidate")
    offset, = [r for r in overlaps if r["local_id"]=="13" and r["source_id"]==blend["offset_source"]]
    if offset["match"]!="False" or float(offset["center_distance_deg"])<=.15:
        raise ValueError("Unexpected offset evidence")
    v = d["projection_domains_counts"]
    np.testing.assert_array_equal((v>0).sum(1),[int(r["support"]) for r in peaks])
    eligible = [i for i,r in enumerate(peaks,1) if r["eligible"]=="True"]
    supported = [i for i in eligible if links[i]]
    tallest = int(v.max(1).argmax()+1)
    largest = int(v.sum(1).argmax()+1)
    if (len(peaks),len(eligible),len(supported),tallest,largest)!=(15,10,9,8,7):
        raise ValueError("P05 selection changed")

    fig=plt.figure(figsize=(14,9.4))
    fig.text(.05,.936,"P05    /    What the layer scans support",size=22,weight="bold")
    fig.text(.05,.888,"TF57 redo 8.1    •    S05 detector bin (125, 100)    •    15 measured projection domains    •    10 eligible    •    9 supported",size=12)
    ax=fig.add_axes([.071,.251,.433,.544])
    phi,mu=d["phi_mu_deg"]
    ax.pcolormesh(mu,phi,d["projection_rate"].reshape(mu.shape),shading="nearest",cmap="magma")
    ax.set(xlim=(11.22,13.59),ylim=(2.78,5.18),aspect="equal",xlabel="μ (°)",ylabel="φ (°)")
    ax.set_title("Projection intensity  /  labels at sampled maxima",weight="bold",pad=12)
    positions=[(11.32,3.18),(13.4,3.05),(12.68,3.23),(11.83,3.34),(13.42,3.39),
               (12.48,3.63),(13.43,3.77),(13.21,4.21),(12.21,3.81),(12.78,4.21),
               (11.88,4.03),(11.41,4.46),(12.65,4.62),(12.1,4.69),(13.12,4.97)]
    for i,(p,xy) in enumerate(zip(v,positions),1):
        k=p.argmax()
        ax.annotate(str(i),(mu.flat[k],phi.flat[k]),xy,ha="center",va="center",weight="bold",
                    color="white",arrowprops=dict(arrowstyle="-",lw=1.1,color="white",shrinkB=5))
    fig.text(.057,.151,"Peak 8 has the tallest sample. Peak 7 has the largest integral.",weight="bold",size=11)
    fig.text(.057,.116,"Under the S05 height rule, 8 of 9 eligible secondaries have layer support.",size=10)
    fig.text(.057,.082,"Five small domains have only one or two cells. Peak 9 passes the",size=10)
    fig.text(.057,.055,"eligibility checks and has no qualifying layer match.",size=10)
    cols=[.555,.625,.697,.837]
    for x,title in zip(cols,["Peak","Cells","Layer match","Role in 3A"]):
        fig.text(x,.818,title,weight="bold",size=11)
    roles={7:"Control A",8:"Control B",13:"Blend candidate"}
    for i in range(1,16):
        y=.773-(i-1)*.039
        if i in roles:
            fig.add_artist(plt.Rectangle((.54,y-.01),.43,.038,transform=fig.transFigure,
                                         color="#e4f3f1",zorder=-1))
        flag=",".join(map(str,links[i])) if links[i] else ("Unmatched" if i in eligible else "Ineligible")
        for x,t in zip(cols,[str(i),peaks[i-1]["support"],flag,roles.get(i,"")]):
            fig.text(x,y,t,color=GREEN if i in roles else (GRAY if not links[i] else INK),
                     weight="bold" if i in roles else "normal")
    fig.text(.55,.166,"Why peak 13 has two source templates",weight="bold",size=12)
    fig.text(.55,.127,"Layer 30 passes the standard match. A separate blend test",size=10.5)
    fig.text(.55,.096,"also identifies layer 31. Its center is 0.200° from peak 13,",size=10.5)
    fig.text(.55,.065,"outside the standard 0.150° cutoff.",size=10.5)
    save(fig,out/"p05_evidence.png")
    return dict(eligible=eligible,supported=supported,links=links,tallest=tallest,
                largest_integral=largest,offset_deg=float(offset["center_distance_deg"]))


def mechanisms(d,rows,out):
    w=d["fraction_b"]
    xy=d["phi_mu_deg"].reshape(2,-1).T
    truth=d["blend_templates"]@xy
    delta=truth[1]-truth[0]
    gap=np.linalg.norm(delta)
    def position(q):
        return (q-truth[0])@(delta/gap)
    com=position(d["blend_com"])
    np.testing.assert_allclose(com,w*gap,atol=1e-12,rtol=0)
    integral=position(d["blend_integral"])
    chosen=[]
    for n in range(len(w)):
        obs=[r for r in rows if r["case"]=="blend" and int(r["site"])==n]
        centers=np.array([[float(r["phi_deg"]),float(r["mu_deg"])] for r in obs])
        mass=np.array([float(r["integral"]) for r in obs])
        np.testing.assert_allclose(mass@centers,d["blend_com"][n],atol=1e-12,rtol=0)
        np.testing.assert_allclose(centers[mass.argmax()],d["blend_integral"][n],atol=1e-12,rtol=0)
        chosen.append((centers,mass))
    two=d["blend_count"]==2
    tracks=np.array([np.sort(position(v[0])) for v in chosen if len(v[0])==2])
    merged=(~two)&(w>0)&(w<1)
    step=int(np.argmax(abs(np.diff(integral))))
    jump=np.linalg.norm(np.diff(d["blend_integral"],axis=0)[step])
    moved=int(np.count_nonzero(d["blend_labels"][step]!=d["blend_labels"][step+1]))
    if (step,moved,merged.sum())!=(23,3,11):
        raise ValueError("Unexpected blend crossover")
    fig=plt.figure(figsize=(15,10.4))
    fig.text(.05,.94,"Three readings of the same two fixed profiles",size=23,weight="bold")
    fig.text(.05,.895,"S05   /   P05 peak 13 candidate    •    A = layer 30    •    B = layer 31    •    Only B’s share of integrated intensity changes",size=12.5)
    fig.text(.05,.849,"Vertical axis    Angular position along the A–B line in (φ, μ). Dashed lines mark the two fixed input centers, 0.2725° apart.",size=11,color=GRAY)
    titles=["1    Whole-profile COM","2    Largest-integral domain","3    All detected domains"]
    for j in range(3):
        x=.066+.315*j
        a=fig.add_axes([x,.56,.267,.228])
        a.set(xlim=(-2,102),ylim=(-.035,.335),xticks=[0,25,50,75,100],yticks=[0,.1,.2,.3],
              xlabel="B fraction (%)")
        a.set_title(titles[j],weight="bold",loc="left",pad=12,size=13)
        if j==0:
            a.set_ylabel("Position from A (°)")
        for value,tag in [(0,"A"),(gap,"B")]:
            a.axhline(value,color="#94a6b7",ls="--",lw=1.1)
            a.text(3,value+(.044 if tag=="B" else .022),tag,weight="bold",color=GRAY)
        if j==0:
            a.plot(w*100,com,".-",lw=2,color=GREEN,ms=6)
            a.text(43,.075,"0.238 mrad/µm",color=GREEN,weight="bold")
        if j==1:
            a.plot(w*100,integral,"o",ms=4,color=INK)
            a.annotate("",(58.75,integral[24]),(58.75,integral[23]),
                       arrowprops=dict(arrowstyle="<->",lw=2,color=B))
            a.text(30,.164,"0.234° jump",ha="center",weight="bold",color=B)
        if j==2:
            a.axvspan(71.25,98.75,color="#f1eaf9",zorder=-1)
            a.plot(w[two]*100,tracks[:,0],"o",ms=4,color=A)
            a.plot(w[two]*100,tracks[:,1],"o",ms=4,color=B)
            a.plot(w[merged]*100,com[merged],"o",ms=4,color=ONE)
            a.plot([0,100],[0,gap],"o",ms=4,color=INK)
            a.text(84,.089,"One\ndomain",ha="center",color=ONE,weight="bold",size=10)
    captions=["The weighted mean moves smoothly.\nBoth input gradients are zero.",
              "Three cells change assignment between\n57.5% and 60%. The winner switches.",
              "Detected centers drift before merging.\n11 of 39 mixed sites return one label."]
    for j,t in enumerate(captions):
        fig.text(.066+.315*j,.458,t,linespacing=1.4,size=11)
    fig.text(.05,.397,"What changes on the angular grid?",size=15,weight="bold")
    fig.text(.05,.36,"Color identifies the detected domain. Brighter cells carry more signal. White crosses mark the fixed inputs. Rings show detected centers.",size=10.8)
    for j,n in enumerate([20,23,24,32]):
        a=fig.add_axes([.052+j*.237,.132,.205,.16])
        centers,mass=chosen[n]
        lab=d["blend_labels"][n]
        values=d["blend_mixtures"][n]
        rgb=np.tile(to_rgb("#111f31"),(len(lab),1))
        for k in np.unique(lab[lab>0]):
            indices=lab==k
            c=np.average(xy[indices],weights=values[indices],axis=0)
            color=ONE if len(mass)==1 else (A if position(c)<gap/2 else B)
            strength=.41+.59*np.sqrt(values[indices]/.32)
            rgb[indices]=np.clip(strength[:,None]*np.array(to_rgb(color))*1.38,0,1)
        phi,mu=d["phi_mu_deg"]
        domain_grid=rgb.reshape(*phi.shape,3)
        a.pcolormesh(mu,phi,domain_grid,shading="nearest",edgecolors="#243448",linewidth=.3)
        a.scatter(truth[:,1],truth[:,0],marker="+",color="white",s=78,lw=1.7)
        a.scatter(centers[:,1],centers[:,0],s=160,facecolors="none",edgecolors="#ffde69",lw=1.8)
        a.set(xlim=(11.97,12.93),ylim=(4.095,4.68),aspect="equal",xticks=[12.1,12.4,12.7],
              yticks=[4.2,4.4,4.6],xlabel="μ (°)")
        if j==0:
            a.set_ylabel("φ (°)")
        a.set_title(f"B fraction   {100*w[n]:g}%",weight="bold",size=12,pad=9)
        label="One domain  •  29 cells" if len(mass)==1 else f"Blue {mass[0]:.1%}   /   Orange {mass[1]:.1%}"
        fig.text(.154+j*.237,.052,label,ha="center",size=10.5,color=ONE if len(mass)==1 else INK)
    save(fig,out/"three_effects.png")
    return dict(jump_deg=jump,changed_cells=moved,one_domain_sites=int(merged.sum()),
                crossover_integrals=[chosen[i][1].tolist() for i in (23,24)])


def main(parent):
    if parent.parent!=ROOT/"results/synthetic":
        raise ValueError("Use the local 3A run")
    out=parent/"explanation-v3"
    meta=parent/"summary.json"
    hashes={"summary.json":sha(meta)}
    record=json.loads(meta.read_text())
    inputs=record["inputs_sha256"].copy()
    inputs["s05_hidden/projection_peaks.csv"]="8980f1305017c46ac3789090fbe54f32c88e1629464deff425e7a6b75913fb06"
    for key,expected in inputs.items():
        if sha(DATA/key)!=expected:
            raise ValueError(key)
    for key,expected in record["outputs_sha256"].items():
        hashes[key]=sha(parent/key)
        if hashes[key]!=expected:
            raise ValueError(key)
    out.mkdir()
    with np.load(parent/"profiles.npz") as d:
        fields=evidence(d,out)
        result=mechanisms(d,table(parent/"domains.csv"),out)
    with (out/"checks.json").open("x") as fp:
        json.dump(dict(inputs=inputs,parents=hashes,script=sha(Path(__file__)),
                       versions=[np.__version__,matplotlib.__version__],evidence=fields,
                       blend=result,outputs={k:sha(out/k) for k in ["three_effects.png","p05_evidence.png"]}),
                  fp,indent=2,allow_nan=False)
    print(fields,result)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path)
    main(p.parse_args().run.resolve(strict=True))
