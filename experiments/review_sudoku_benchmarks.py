"""Review frozen Work Package B outputs and nominate replay routes."""
from pathlib import Path
import sys
import csv

import h5py
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from cylinder_challenge import RUNS,digest,save,verify,store,table,build
from scipy.ndimage import label
from dfxmproj2layer.lamella import Plates,topology
from lamella_challenge import CASES
from s05_panel import read
from review_cylinder import COLORS,STATUS,PARENTS

METHODS = ["6/6","3/3","6/3-unique","6/signed"]


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(fig,out,name):
    fig.savefig(out/(name+".png"),dpi=165,facecolor="white")
    plt.close(fig)


def factorial(out,records,intensity):
    use = [r for r in records if r["method"]=="hybrid" and r["noise"]=="empirical"]
    cases = ["cylinder","fullD","tiltAlt"]
    fig,axes = plt.subplots(2,3,figsize=(11,6),layout="constrained",sharey="row")
    for col,name in enumerate(cases):
        group = sorted([r for r in use if r["case"]==name],key=lambda x:(-int(x["bin"]),-int(x["cut"])))
        plots = [("seed_reliability","access","ceiling"),("coverage","correct","incorrect")]
        colors = ("#547db3","#069676","#cb654b")
        for i,metrics in enumerate(plots):
            ax = axes[i,col]
            for k,(key,color) in enumerate(zip(metrics,colors)):
                ax.bar(np.arange(len(group))+(k-1)*.25,[float(r[key]) for r in group],
                       .24,label=key.replace("_"," ").capitalize(),color=color)
            ax.set(ylim=(0,1.07),xticks=np.arange(len(group)),
                   xticklabels=[f"{r['bin']}×{r['bin']}\n{r['cut']}σ" for r in group])
            if col==0:
                ax.set_ylabel("Fraction")
            if i==0:
                ax.set_title(name)
            ax.legend(loc="upper center",fontsize=8,ncol=2,frameon=False)
    fig.suptitle("Calibrated detector sampling and thresholds · empirical noise")
    write(fig,out,"factorial")
    fig,axes = plt.subplots(1,2,figsize=(11,4.5),layout="constrained",sharey=True)
    for j,k in enumerate(["4","1"]):
        ax = axes[j]
        for m,method in enumerate(METHODS):
            selections = [x for x in intensity if x["case"]=="tiltAlt" and x["bin"]==k
                          and x["noise"]=="empirical" and x["method"]==method
                          and x["stratum"].startswith("chord")]
            x = np.array([int(r["stratum"][-1]) for r in selections])+(m-1.5)*.1
            median = np.array([float(r["median"]) for r in selections])
            lo = np.array([float(r["p10"]) for r in selections])
            hi = np.array([float(r["p90"]) for r in selections])
            ax.errorbar(x,median,yerr=[median-lo,hi-median],marker="o",capsize=2,
                        linestyle="none",label=method)
        ax.axhline(0,color=".6",linewidth=1)
        ax.set(xlabel="True contributing path (µm)",xticks=range(4),
               xticklabels=["<5","5–15","15–30","≥30"],
               title=f"Inclined staggered lamellae · {k}×{k}")
        ax.legend(fontsize=8)
    axes[0].set_ylabel("Estimated / true intensity − 1")
    fig.suptitle("Common matched peaks · median and 10th–90th percentiles")
    write(fig,out,"censoring")


def sections(h,out):
    fig,axes = plt.subplots(3,3,figsize=(11,9),layout="constrained")
    for row,name in zip(axes,["tiltAlt","spheres10","spheres8"]):
        s = f"{name}/4x"
        g = h["inputs/"+s]
        truth = h["truth/"+s]
        ny,nx = len(g["V"]),len(g["U"])
        v = ny//2
        section = slice(v*nx,(v+1)*nx)
        t = truth["truth"][section]
        p = truth["piece_parent"][:]
        env = g["envelope"][section]
        true = np.where(t>=0,p[t]+2,env.astype(int))
        a = h["evaluation/"+s+"/empirical/cut6/hybrid/assignment"][section]
        angle = g["empirical/cut6/angle"][:]
        center = truth["angular_centers"][:]
        good = (a>=0)&(np.linalg.norm(angle[a]-center[p[t]],axis=2)<=.1)
        state = np.select([good,a>=0,a==-2,t>=0,env],[5,4,3,2,1])
        e = (-50,50,-nx/2*g.attrs["pitch_um"],nx/2*g.attrs["pitch_um"])
        image = [true,state,None]
        l = truth["footprint_length"][:].sum(1).reshape(ny,nx)
        u,vel = g["U"][:],g["V"][:]
        for i,ax in enumerate(row):
            if i==2:
                pixels = ax.imshow(l,origin="lower",extent=[u[0],u[-1],vel[0],vel[-1]],cmap="viridis",
                                   vmin=0,vmax=105,interpolation="nearest")
                fig.colorbar(pixels,ax=ax,shrink=.68,label="β path (µm)")
                ray = g["empirical/cut6/ray"][:][g["empirical/cut6/seed"][:]]
                ax.scatter(u[ray%nx],vel[ray//nx],c="white",marker="+",linewidths=.5,s=8)
                ax.set(title="Paths and seeds",xlabel="U (µm)",ylabel="v (µm)")
            else:
                ax.imshow(image[i],origin="lower",extent=e,cmap=PARENTS if not i else ListedColormap(COLORS),
                          vmin=0,vmax=PARENTS.N-1 if not i else 5,interpolation="nearest")
                ax.set(title=name+" · "+("parent truth" if not i else "hybrid recovery"),
                       xlabel="D (µm)",ylabel="U (µm)")
    fig.legend(handles=[Patch(color=c,label=t) for c,t in zip(COLORS,STATUS)],
               loc="outside lower center",ncol=6,frameon=False)
    fig.suptitle("Finite lamellae and internal spheres · matched inherited angles and empirical noise")
    write(fig,out,"morphology")


def boundaries(h,out):
    fig,axes = plt.subplots(2,3,figsize=(12,6.4),layout="constrained")
    for axrow,key in zip(axes,["inclined","mirrored"]):
        root = key+"/4x"
        g = h["inputs/"+root]
        t = h["truth/"+root]
        nx,ny = len(g["U"]),len(g["V"])
        p = ny//2
        r = slice(p*nx,(p+1)*nx)
        u = g["U"][:]
        depth = g["D"][:]
        x = [depth[0],depth[-1],u[0],u[-1]]
        axrow[0].imshow(t["truth"][r],extent=x,origin="lower",cmap="coolwarm",
                        vmin=0,vmax=1,interpolation="nearest")
        axrow[0].plot(t["boundary_D_um"][r],u,c=".15",lw=1)
        axrow[0].set(xlabel="D (µm)",ylabel="U (µm)",title=key+" order")
        length = t["footprint_length"][r]
        for k,color in enumerate(["#457b9d","#df6156"]):
            axrow[1].plot(u,length[:,k],color=color,label="AB"[k])
        axrow[1].set(xlabel="U (µm)",ylabel="Chord (µm)",title="Identical projected lengths")
        axrow[1].legend()
        q = h["evaluation/"+root+"/empirical/integrals"]
        exact = q["true_ratio"][:]
        ratio = q["estimated_ratio"][:]
        for k in (0,2):
            use = np.isfinite(ratio[:,k])&(ratio[:,k]>0)
            axrow[2].scatter(exact[use],ratio[use,k],s=6,alpha=.24,label=METHODS[k])
        axrow[2].plot([.01,100],[.01,100],c=".3",lw=1)
        axrow[2].set(xlim=(.01,100),ylim=(.01,100),xscale="log",yscale="log",
                     xlabel="True length A / B",ylabel="Signal A / B",title="Resolved pairs")
        axrow[2].legend()
    fig.suptitle("Intensity constrains length but leaves depth order ambiguous")
    write(fig,out,"boundary")


def topology_review(h,out):
    """Measure correct connectivity across same-ray alpha gaps by a 3D check."""
    _,cells = build()
    physical = {}
    for key,spec in [("fullD",Plates()),("tiltAlt",CASES["tiltAlt"])]:
        parts,_,_,_ = topology(spec,cells)
        physical[key] = parts["region"]
    entries = []
    with h5py.File(out/"topology.h5","x") as dest:
        for key in ("fullD","tiltAlt","spheres10","spheres8"):
            root = key+"/4x"
            g = h["inputs/"+root]
            truth = h["truth/"+root]
            sampled = truth["truth"][:]
            parts = truth["piece_parent"][:]
            region_ids = physical.get(key,np.ones(len(parts),int))
            shape = (len(g["V"]),len(g["U"]),-1)
            present = sampled>=0
            mask_components = label(present.reshape(shape))[1]
            regions = np.where(present,region_ids[sampled],0)
            r,z = np.nonzero(present)
            jumps = (np.diff(r)==0)&(np.diff(z)>1)
            k = np.flatnonzero(jumps)
            a,b = (r[k],z[k]),(r[k+1],z[k+1])
            same = sampled[a]==sampled[b]
            store(dest.create_group(key),piece_parent=parts,piece_material_region=region_ids,
                  material_region=regions,gap_ray=r[k],left_depth=z[k],right_depth=z[k+1],same_piece=same)
            for kind in ("clean","empirical"):
                for cut in (3,6):
                    source = h["evaluation/"+root+f"/{kind}/cut{cut}"]
                    catalog = g[f"{kind}/cut{cut}"]
                    angle = catalog["angle"][:]
                    centers = truth["angular_centers"][:]
                    for method in ("population","direct","hybrid"):
                        comp = source[method+"/component"][:]
                        p = source[method+"/assignment"][:]
                        rec = p>=0
                        correct = np.zeros(p.shape,bool)
                        if rec.any():
                            correct[rec] = np.linalg.norm(angle[p[rec]]-centers[parts[sampled[rec]]],axis=1)<=.10
                        joined = (comp[a]>=0)&(comp[a]==comp[b])
                        endpoint = correct[a]&correct[b]
                        eligible = joined&endpoint&same
                        verified = 0
                        for piece,pred in np.unique(np.c_[sampled[a][eligible],comp[a][eligible]],axis=0):
                            hit = (sampled==piece)&(comp==pred)&correct
                            connected = label(hit.reshape(shape))[0].reshape(hit.shape)
                            verified += (eligible&(connected[a]>0)&(connected[a]==connected[b])).sum()
                        entries.append(dict(case=key,noise=kind,cut=cut,method=method,
                            physical_regions=len(np.unique(region_ids)),sampled_regions=mask_components,
                            gaps=len(k),same_piece_gaps=same.sum(),both_right_and_connected=eligible.sum(),
                            verified_paths=verified,false_gap_joins=(~same&joined).sum(),
                            angularly_correct_false_joins=(~same&joined&endpoint).sum()))
    table(out/"topology.csv",entries)


def integration_counts(h,out):
    """Summarize native integral bias by exact true contributor count."""
    records = []
    for case,scene in h["evaluation"].items():
        for grid,pitch in scene.items():
            for kind,node in pitch.items():
                group = node["integrals"]
                if "contributors" not in group:
                    continue
                n,error = group["contributors"][:],group["fractional_error"][:]
                for count in np.unique(n):
                    for k,method in enumerate(METHODS):
                        a = error[n==count,k]
                        a = a[np.isfinite(a)]
                        if len(a):
                            q = np.percentile(a,[10,50,90])
                            records.append(dict(case=case,bin=grid,noise=kind,
                                 contributors=count,method=method,n=len(a),p10=q[0],median=q[1],p90=q[2]))
    table(out/"integration_by_contributors.csv",records)


def freeze(run,out,manifest,h):
    cases = []
    selections = [("development","cylinder",4,6),("development","fullD",4,6),
                  ("development","tiltAlt",1,3),("development","inclined",4,6),
                  ("development","weak",4,6),("reserved","tiltAlt",4,3),
                  ("reserved","spheres8",4,6),("reserved","mirrored",4,6)]
    for split,key,k,cut in selections:
        name = f"{key}/{k}x"
        for noise in ("clean","empirical"):
            src = f"inputs/{name}/{noise}"
            target = f"truth/{name}"
            assert "signed_counts" in h[src] and f"cut{cut}" in h[src]
            assert not set(h[src]).intersection({"truth","center_length","footprint_length","angular_centers"})
            assert "truth" in h[target]
            cases.append(dict(split=split,file=run.name+"/study.h5",sha256=manifest["outputs"]["study.h5"],
                 solver_input=src,parent_support=f"inputs/{name}",cut_group=f"cut{cut}",
                 scorer_truth=target,frozen_baseline=f"evaluation/{name}/{noise}/cut{cut}"))
    historical = RUNS/"4c4e-lamella-v1/review-v1/suite.json"
    save(out/"suite.json",dict(schema="sudoku-benchmarks-replay-1",cases=cases,
         prior_suite=historical.relative_to(RUNS).as_posix(),prior_suite_sha256=digest(historical),
         prospective_noise_seed=462502,
         warning="All current cases have baseline scores. Reserve prospectively for future solvers."))


def main(run,out):
    if run.parent!=RUNS or out.parent!=run:
        raise ValueError("Use a fresh review directory under a local synthetic run")
    manifest = verify(run,"study")
    out.mkdir()
    factorial(out,rows(run/"scores.csv"),rows(run/"intensity.csv"))
    with h5py.File(run/"study.h5","r") as h:
        sections(h,out)
        boundaries(h,out)
        topology_review(h,out)
        integration_counts(h,out)
        freeze(run,out,manifest,h)
    save(out/"figures.json",dict(study=digest(run/"study.json"),code=digest(Path(__file__).resolve()),
                                outputs={p.name:digest(p) for p in out.iterdir()}))


if __name__=="__main__":
    main(*[Path(a).resolve() for a in sys.argv[1:]])
