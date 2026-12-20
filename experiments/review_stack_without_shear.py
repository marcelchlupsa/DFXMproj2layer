"""Verify and compare Stage 2D.2 fits using the saved common support."""
import argparse
import csv
from pathlib import Path
import sys

import h5py
from matplotlib.figure import Figure
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter

sys.path.insert(0,str(Path(__file__).resolve().parent))
from fit_stack_without_shear import PARENT, PARENT_2D, ANCHOR, digest, read, save, table, target_points

LABELS = {"A":"Native","Bx":"+samx column","revBy":"−samx row",
          "C":"TF57 excess","D":"PCT depth shear",
          "tilt_pos":"+samx and +3.5°","tilt_neg":"+samx and −3.5°",
          "rigid_A":"Native / rigid","rigid_C":"TF57 / rigid","rigid_D":"PCT / rigid",
          "wider_affine":"Wider affine"}


def summary(path, fit, errors):
    with (path/"sections.csv").open() as fp:
        records = list(csv.DictReader(fp))
    result = []
    for model,label in LABELS.items():
        row = {int(r["section"]):r for r in records if r["model"]==model}
        assert len(row)==48
        def score(layers):
            return np.mean([float(row[k]["pearson"]) for k in layers])
        reserved = fit["reserved"]
        fit_stats = fit["best"].get(model)
        rms = np.sqrt(np.mean(np.sum(np.array(errors[model])**2,axis=1))) if model in errors else ""
        scales = fit_stats["params"][6:9] if fit_stats else [""]*3
        result.append(dict(model=model,label=label,mean=score(reserved),early=score(reserved[:4]),
                           middle=score(reserved[4:8]),high=score(reserved[8:]),
                           flagged=score(fit["flagged"]),train=score(fit["train"]),
                           coverage=np.mean([float(r["coverage"]) for r in row.values()]),
                           rms_um=rms,scale_col_pct=scales[0],scale_row_pct=scales[1],
                           scale_z_pct=scales[2]))
    return result,records


def spotcheck(path, fit, reslices):
    from scipy.linalg import inv

    info = read(PARENT_2D/"coordinates.json")
    pitch,dy = info["dx"],info["dy"]
    z = np.array(info["z"])-np.mean(info["z"])
    tomo = np.load(PARENT/"tomo3.npy",mmap_mode="r")
    section = np.asarray(fit["reserved"])-1
    row,col = np.meshgrid(np.arange(3,201,19),np.arange(3,501,23),indexing="ij")
    points = np.empty((*row.shape,3))
    points[...,0],points[...,1] = (col-250)*pitch,(row-100)*dy
    errors,checked = [],0
    for name,T in fit["fits"].items():
        shifts,tilt = fit["models"][name]
        for j,i in enumerate(section):
            points[...,2] = z[i]
            physical = target_points(points,np.array(shifts[i]),tilt,fit["beta_layer_deg"])
            flat = physical.reshape(-1,3)/pitch+ANCHOR
            pull = np.column_stack((flat,np.ones(len(flat))))@inv(T)
            coords = pull[:,[1,0,2]]+[-1.,-1.,348.]
            inside = np.all((coords>=0)&(coords<=np.asarray(tomo.shape)-1),axis=1)
            lo = np.floor(coords[inside].min(0)).astype(int)
            hi = np.minimum(np.ceil(coords[inside].max(0)).astype(int)+1,tomo.shape)
            sub = tomo[tuple(slice(a,b) for a,b in zip(lo,hi))]
            fn = RegularGridInterpolator(tuple(np.arange(a,b) for a,b in zip(lo,hi)),sub)
            expected = np.full(len(coords),np.nan)
            expected[inside] = fn(coords[inside])
            actual = reslices[name][j][row,col].ravel()
            np.testing.assert_allclose(actual,expected,atol=1e-5,rtol=0,equal_nan=True)
            errors.append(np.nanmax(abs(actual-expected)))
            checked += len(actual)
    return dict(count=checked,max_abs=max(errors),atol=1e-5)


def figure(reslices,fit,records,stats):
    info = read(PARENT_2D/"coordinates.json")
    ink = "#183449"
    fig = Figure(figsize=(15,12),facecolor="#fbfcfe")
    fig.text(.06,.956,"PCT registration with fixed DFXM corrections",weight="bold",fontsize=23,color=ink)
    fig.text(.061,.923,"Every new fit uses one rotation, three translations and three axis scales. Internal contrast is scored on the same pixels.",fontsize=12,color=ink)
    ax = fig.add_axes([.14,.668,.78,.202])
    colors = {"A":"#687987","Bx":"#4177aa","tilt_neg":"#996f28",
              "rigid_C":"#9f4b2e","C":"#b54c25","D":"#008271","wider_affine":"#153c56"}
    for k in colors:
        label = LABELS[k]
        r = [v for v in records if v["model"]==k and v["reserved"]=="True"]
        ax.plot([int(v["section"]) for v in r],[float(v["pearson"]) for v in r],
                "o-" if k not in ("tilt_neg","rigid_C") else "o--", lw=1.5,ms=4,
                color=colors[k],label=label)
    ax.axhline(0,color="#aaa",lw=.7)
    ax.set(xlabel="Reserved section (one-based)",ylabel="Internal correlation")
    ax.set_xticks(fit["reserved"])
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.015),frameon=False,ncol=7,fontsize=9)
    ax.spines[["top","right"]].set_visible(False)
    stats_by_key = {x["model"]:x for x in stats}
    fig.text(.06,.604,"Reserved sections   /   cyan DFXM, red inverted PCT, white shared bright detail",fontsize=13,color=ink,weight="bold")
    def bp(a):
        return (gaussian_filter(a,(1/info["dy"],1/info["dx"]))-
                gaussian_filter(a,(6/info["dy"],6/info["dx"])))
    for i,section in enumerate([8,30,45]):
        l = fit["reserved"].index(section)
        native = np.clip(.4+bp(reslices["log_zsum"][l])*.36,0,1)
        for j,k in enumerate(["A","C","D","wider_affine"]):
            ax = fig.add_axes([.075+j*.223,.052+(.161*(2-i)),.21,.148])
            raw = reslices[k][l]
            pct = np.clip(.4+bp(-np.clip(np.nan_to_num(raw,nan=53),33,53))*.13,0,1)
            rgb = np.stack([pct,native,native],axis=-1)
            rgb[~np.isfinite(raw)] = .72
            ax.imshow(rgb,extent=(-250.5*info["dx"],250.5*info["dx"],100.5*info["dy"],-100.5*info["dy"]))
            ax.set(ylim=(68,-132),xticks=[],yticks=[])
            if i==0:
                ax.set_title(f"{LABELS[k]}   (mean {stats_by_key[k]['mean']:.3f})",fontsize=10,weight="bold",color=ink)
            if j==0:
                ax.set_ylabel(f"Section {section}",fontsize=10,color=ink)
            ax.plot([48,98],[54,54],color="white",lw=2)
            ax.text(73,45,"50 µm",ha="center",color="white",fontsize=8)
    return fig


def review(path, review_name):
    if path.parent!=PARENT.parent:
        raise ValueError(path)
    fit = read(path/"fit.json")
    for k,v in fit["outputs"].items():
        if digest(path/k)!=v:
            raise ValueError(k)
    if Path(review_name).name!=review_name or not review_name.startswith("review"):
        raise ValueError("Use a fresh review directory name")
    out = path/review_name
    out.mkdir()
    stats,records = summary(path,fit,read(path/"landmark_errors_um.json"))
    with h5py.File(path/"reslices.h5","r") as reslices:
        evidence = spotcheck(path,fit,reslices)
        with (out/"internal_features.png").open("xb") as fp:
            figure(reslices,fit,records,stats).savefig(fp,format="png",dpi=155)
    with (out/"comparison.csv").open("x",newline="",encoding="utf-8") as fp:
        writer = csv.DictWriter(fp,list(stats[0]))
        writer.writeheader()
        writer.writerows(stats)
    save(out/"verification.json",dict(interpolation=evidence,script=digest(Path(__file__)),
              parent=digest(path/"fit.json"),outputs={p.name:digest(p) for p in out.iterdir()}))
    print(evidence)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("--review",default="review")
    args = parser.parse_args()
    review(args.run.resolve(strict=True),args.review)
