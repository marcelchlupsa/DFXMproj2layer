"""Summarize rank changes, including steps across tied sites, and plot 3A."""
import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_mixture import ROOT, digest, verify

INK,BLUE,RUST,GREEN,GRAY = "#162e48","#2167a1","#b33f16","#007764","#536c7d"
NAMES = ["projection","resolved","blend"]
HEADINGS = ["P05 peaks 7 and 8","Layers 27 and 28","Layers 30 and 31"]
plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                     "axes.spines.right":False,"axes.spines.top":False,
                     "xtick.color":GRAY,"ytick.color":GRAY})


def summarize(name,record,d,rows):
    xy = np.array(record["endpoint_phi_mu_deg"])
    delta = xy[1]-xy[0]
    axis = delta/np.linalg.norm(delta)
    w,x = d["fraction_b"],d["x_um"]
    # Project the motor coordinates onto the line joining the two input COMs.
    def position(centers):
        return (centers-xy[0]) @ axis
    tracks = np.full((len(x),2,2),np.nan)
    for i in range(len(x)):
        domains = [r for r in rows if r["case"]==name and int(r["site"])==i]
        if len(domains) != d[name+"_count"][i]:
            raise ValueError("Inconsistent label count")
        np.testing.assert_allclose(sum(float(r["integral"]) for r in domains),1.,rtol=1e-12)
        if len(domains)==2:
            centers = np.array([[float(r["phi_deg"]),float(r["mu_deg"])] for r in domains])
            tracks[i] = centers[np.argsort(position(centers))]
    slope = np.polyfit(x,d[name+"_com"],1)[0]
    np.testing.assert_allclose(slope,delta/(x[-1]-x[0]),rtol=0,atol=1e-12)
    one = (d[name+"_count"]==1)&(w>0)&(w<1)
    stats = dict(single_domain_interior_w=w[one].tolist(),slope_deg_per_um=slope.tolist(),
                 max_two_domain_center_error_deg=np.nanmax(np.linalg.norm(tracks-xy,axis=2),axis=0).tolist())
    traces = dict(domains=position(tracks),com=position(d[name+"_com"]))
    for metric in ("integral","height"):
        a = d[name+"_"+metric]
        traces[metric] = position(a)
        valid = np.flatnonzero(np.isfinite(a).all(1))
        steps = np.linalg.norm(np.diff(a[valid],axis=0),axis=1)
        j = np.argmax(steps)
        bracket = valid[j:j+2]
        stats[metric] = dict(max_step_between_unique_winners_deg=float(steps[j]),
                             bracket_w=w[bracket].tolist(),width_um=float(np.diff(x[bracket])[0]))
    return stats,traces


def save(out,fig,name):
    with (out/name).open("xb") as fp:
        fig.savefig(fp,dpi=155,facecolor="white",format="png")
    plt.close(fig)


def plot(out,d,meta,stats,traces):
    fig,axs = plt.subplots(2,3,figsize=(15,8.6),gridspec_kw={"height_ratios":[1.6,1]})
    fig.subplots_adjust(left=.074,right=.975,top=.76,bottom=.17,wspace=.17,hspace=.26)
    fig.text(.052,.93,"Two fixed angular profiles can produce a moving centroid",size=22,weight="bold")
    fig.text(.052,.88,"TF57   /   S05 at P05     •     Synthetic line, 20 µm     •     B’s share of integrated intensity rises linearly from 0 to 100%",size=13)
    fig.text(.052,.826,"Whole-profile COM",color=BLUE,weight="bold")
    fig.text(.245,.826,"Largest integral",color=RUST,weight="bold")
    fig.text(.414,.826,"Tallest sample",color=GREEN,weight="bold")
    fig.text(.57,.826,"Fixed input centers A and B",color=GRAY,weight="bold")
    fig.text(.81,.826,"One detected domain",color="#865216",weight="bold")
    x = d["x_um"]
    for j,name in enumerate(NAMES):
        a,b = axs[:,j]
        case = meta["synthetic"][name]
        y = traces[name]
        gap = case["gap_deg"]
        a.set_title(HEADINGS[j],weight="bold",pad=11)
        for ax in (a,b):
            ax.set_xlim(-.4,20.4)
            ax.set_xticks([0,5,10,15,20])
            ax.grid(axis="y",alpha=.18)
            ax.set_axisbelow(True)
            ax.axvline(10,color="#ccd4db",lw=1,ls=":")
            mixed = (d["fraction_b"]>0)&(d["fraction_b"]<1)
            for n in np.flatnonzero(mixed & (d[name+"_count"]==1)):
                ax.axvspan((x[n-1]+x[n])/2,(x[n]+x[n+1])/2,
                           facecolor="#ffedd4",edgecolor="none",zorder=-2)
        for level,label in [(0,"A"),(gap,"B")]:
            a.axhline(level,color=GRAY,ls="--",lw=1)
            a.text(2,level+.028,label,color=GRAY,weight="bold")
        a.plot(x,y["com"],lw=2.8,color=BLUE,zorder=4)
        a.plot(x,y["integral"],"o",color=RUST,ms=4.7)
        a.plot(x,y["height"],"o",mec=GREEN,mfc="none",ms=7,mew=1)
        a.set(ylim=(-.036,.423),yticks=np.arange(0,.41,.1))
        a.tick_params(labelbottom=False)
        a.text(.07,.54,f'{case["com_norm_mrad_per_um"]:.3f} mrad/µm',ha="left",
               color=BLUE,weight="bold",transform=a.transAxes,fontsize=10)
        b.plot(x,y["domains"][:,0]*1000,"o-",color=BLUE,ms=3,lw=1.4)
        b.plot(x,(y["domains"][:,1]-gap)*1000,"o-",color=RUST,ms=3,lw=1.4)
        b.set(ylim=(-46,46),yticks=[-40,-20,0,20,40],xlabel="Synthetic distance (µm)")
        b.axhline(0,lw=.7,color=GRAY)
        b.text(.04,.09,f'{case["counts_interior"]["2"]}/39 mixed sites give two domains',
               transform=b.transAxes,size=10,weight="bold")
        if j:
            for ax in (a,b):
                ax.tick_params(labelleft=False)
    axs[0,0].set_ylabel("Angular position from A (°)")
    axs[1,0].set_ylabel("Detected center error (m°)")
    fig.text(.053,.085,"Top   Positions along the A–B direction in (φ, μ). Circles show the selected domain center. An integral tie leaves the filled dot blank.",size=11)
    fig.text(.053,.043,"Bottom   Signed errors for two detected centers, ordered along A–B. Blue tracks A, orange tracks B. True gradients are zero. 1 m° = 0.001°.",size=11)
    save(out,fig,"gradient.png")


def profiles(out,d):
    phi,mu = d["phi_mu_deg"]
    fig = plt.figure(figsize=(15,8.3))
    fig.text(.05,.924,"From a measured projection to two synthetic mixtures",size=21,weight="bold")
    fig.text(.05,.87,"TF57 redo 8.1    /    S05    /    P05 at (125, 100)    /    4 × 4 detector bin    /    Angular positions in degrees",size=12)
    main=fig.add_axes([.062,.24,.305,.55])
    v=d["projection_rate"].reshape(phi.shape)
    mesh=main.pcolormesh(mu,phi,v,shading="nearest",cmap="magma",vmin=0)
    main.set(xlabel="μ (°)",ylabel="φ (°)",xlim=(11.15,13.85),ylim=(2.65,5.25),aspect="equal")
    main.set_title("Measured P05   •   15 domains",weight="bold",pad=13)
    for rank,(tx,ty) in zip([7,8,13],[(13.48,3.48),(13.5,4.21),(12.04,4.7)]):
        row=d["projection_domains_counts"][rank-1]
        peak=np.argmax(row)
        main.annotate(str(rank),(mu.flat[peak],phi.flat[peak]),(tx,ty),
                      color="white",weight="bold",size=12,
                      arrowprops=dict(color="white",arrowstyle="-",lw=1.3,shrinkB=6))
    cb=fig.colorbar(mesh,cax=fig.add_axes([.083,.16,.26,.018]),orientation="horizontal")
    cb.set_label("Retained measured signal (counts/s)")
    for i,(name,title) in enumerate(zip(NAMES[1:],HEADINGS[1:])):
        y=.52-.354*i
        fig.text(.433,y+.272,title+"    /    Synthetic B fraction",weight="bold",size=12)
        means=d[name+"_templates"] @ d["phi_mu_deg"].reshape(2,-1).T
        yc,xc=means.mean(0)
        for j,n in enumerate([10,20,32]):
            a=fig.add_axes([.425+.185*j,y,.161,.21])
            v=d[name+"_mixtures"][n].reshape(phi.shape)
            m=a.pcolormesh(mu,phi,v,shading="nearest",cmap="magma",vmin=0,vmax=.40)
            a.scatter(means[:,1],means[:,0],marker="+",color="#6deaff",s=112,lw=1.6)
            a.set(xlim=(xc-.51,xc+.51),ylim=(yc-.46,yc+.46),aspect="equal")
            a.tick_params(labelsize=9)
            a.set_title(f'{d["fraction_b"][n]:.0%}   ·   {d[name+"_count"][n]} detected',size=10,pad=5)
    cb=fig.colorbar(m,cax=fig.add_axes([.44,.083,.25,.014]),orientation="horizontal")
    cb.set_label("Fraction of total synthetic signal per cell",size=10)
    fig.text(.735,.066,"+   Fixed input centers",size=11,weight="bold")
    fig.text(.735,.035,"Horizontal μ   /   Vertical φ",size=10)
    save(out,fig,"profiles.png")


def main(out):
    meta=json.loads((out/"summary.json").read_text())
    if meta["inputs_sha256"]!=verify() or any(digest(out/k)!=v for k,v in meta["outputs_sha256"].items()):
        raise ValueError("Changed parent data")
    with (out/"domains.csv").open(newline="") as fp:
        rows=list(csv.DictReader(fp))
    stats,traces={},{}
    with np.load(out/"profiles.npz") as d:
        for name in NAMES:
            stats[name],traces[name]=summarize(name,meta["synthetic"][name],d,rows)
        figures=out/"figures"
        figures.mkdir()
        plot(figures,d,meta,stats,traces)
        profiles(figures,d)
    stats["sha256"]={k:digest(out/k) for k in ["figures/gradient.png","figures/profiles.png","summary.json"]}
    stats["code_sha256"]=digest(Path(__file__))
    with (figures/"switches.json").open("x") as fp:
        json.dump(stats,fp,indent=2,allow_nan=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    out=parser.parse_args().output.resolve(strict=True)
    if out.parent != ROOT/"results/synthetic":
        parser.error("Choose a run under results/synthetic")
    main(out)
