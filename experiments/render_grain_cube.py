"""Verify saved 3B.5 inputs and render construction and sampling figures."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

import h5py
import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.patches import Polygon
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from build_grain_cube import RUNS, SRC, digest
from dfxmproj2layer.grain_cube import Cell, section, trace

INK,TEAL,ORANGE,MUTED = "#132e47","#007969","#bd501a","#52697d"
COLORS = ["#c74824","#148979","#d3944e","#b2a8dd","#145e9a","#d57c99","#84bfbd",
          "#91b978","#99c8ef","#883eaa","#6c858c","#debb81","#7579be","#79b3cd","#a17312"]


def inputs(run):
    headers = {k:digest(run/(k+".json")) for k in ("geometry","row","slab")}
    geom,row,slab = (json.loads((run/(k+".json")).read_text()) for k in headers)
    checks = {run/"grains.h5":geom["sha256"],run/"slab.npz":slab["sha256"],
              run/"geometry.json":row["geometry"],HERE/"orient_grain_cube.py":row["script"],
              HERE/"review_s05_slab.py":slab["script"],RUNS/"3b3-v1/summary.json":slab["parent"],
              SRC/"grain_cube.py":geom["code"]["grain_cube.py"],
              HERE/"build_grain_cube.py":geom["code"]["build_grain_cube.py"]}
    checks.update({run/k:v for k,v in row["outputs"].items()})
    for k,v in slab["inputs"].items():
        checks[(SRC.parent if k.startswith("dfxmproj2layer/") else RUNS)/k] = v
    for path,sha in checks.items():
        if digest(path)!=sha:
            raise ValueError(f"Changed input {path.name}")
    if row["sheets_header"]!=slab["parent"]:
        raise ValueError("Different sheet parents")
    with h5py.File(run/"grains.h5","r") as f:
        seeds = f["seeds_um"][:]
        def read(group,i):
            g = f[f"{group}/{i}"]
            faces = tuple(np.split(g["vertex_ids"][:],g["face_offsets"][1:-1]))
            return Cell(seeds[i],g["vertices_um"][:],faces,g["planes"][:],g.attrs["volume_um3"])
        start,cube = ([read(k,i) for i in range(15)] for k in ("initial","extended"))
        # Independent nearest-neighbor lookup, one height plane at a time.
        from scipy.spatial import cKDTree
        tree = cKDTree(seeds)
        x = f["centers_um"][:]
        d,u = np.meshgrid(x,x)
        for j,h in enumerate(x):
            points = np.stack((d,u,np.full_like(d,h)),axis=-1)
            dist,idx = tree.query(points,k=2)
            if np.any(dist[...,0]==dist[...,1]):
                raise ValueError("Unexpected voxel tie on this grid")
            np.testing.assert_array_equal(f["labels"][j],idx[...,0])
    rays = trace(cube,8,0,geom["beta_deg"])
    with np.load(run/"row.npz") as data:
        i = np.flatnonzero(data["u_um"]==8).item()
        weights = np.zeros(15)
        for g,a,b in rays:
            weights[g] = b-a
        np.testing.assert_allclose(weights,data["lengths_um"][i],rtol=0,atol=1e-10)
        np.testing.assert_allclose(data["lengths_um"] @ data["profiles"].reshape(15,-1),
                                   data["intensity"].reshape(len(data["u_um"]),-1),atol=1e-12,rtol=0)
        np.testing.assert_array_equal(data["counts"],data["labels"].max((1,2)))
        # Independent eight-neighbor maxima on the three illustrated signals.
        from scipy.ndimage import maximum_filter
        def modes(signal):
            return np.count_nonzero((signal>0) & (signal==maximum_filter(signal,size=3)))
        for pair,count in zip(row["pairs"],row["isolated_counts"]):
            isolated = (weights[pair,None,None]*data["profiles"][pair]).sum(0)
            np.testing.assert_equal(modes(isolated),count)
        np.testing.assert_equal(modes(data["intensity"][i]),4)
        peaks = [np.unravel_index(p.argmax(),p.shape) for p in data["profiles"]]
        ids = [data["labels"][i][peaks[g]] for g,_,_ in rays]
        if ids[1]!=ids[2] or len(set(ids))!=4 or 0 in ids:
            raise ValueError("Unexpected assignment of component maxima")
        if data["counts"][i]!=4 or row["isolated_counts"]!=[2,1]:
            raise ValueError("Selected domains changed")
    with np.load(run/"slab.npz") as data:
        slabdata = dict(data)
    return headers,start,cube,rays,slabdata


def page(title,subtitle):
    mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":INK,
                         "axes.labelcolor":INK,"axes.edgecolor":"#99adbf","xtick.color":MUTED,
                         "ytick.color":MUTED,"axes.spines.top":False,"axes.spines.right":False})
    fig = Figure(figsize=(15,10),facecolor="#f8fafc")
    fig.text(.055,.945,title,fontsize=23,weight="bold")
    fig.text(.056,.902,subtitle,fontsize=13,color=MUTED)
    return fig


def solid(ax,cells):
    a,e = np.deg2rad([36,30])
    basis = np.array([[np.cos(a),-np.sin(a)*np.sin(e)],[np.sin(a),np.cos(a)*np.sin(e)],
                      [0,np.cos(e)]])
    eye = np.cross(*basis.T)
    # A shared bisector puts the nearer seed on the viewer side.
    for i,c in sorted(enumerate(cells),key=lambda p:p[1].seed@eye):
        for ids,eq in zip(c.faces,c.equations):
            n = eq[:3]
            if n@eye>1e-9:
                rgb = np.array(mpl.colors.to_rgb(COLORS[i]))
                color = np.clip(rgb*(.89+.19*n[2]-.10*n[1])+.04,0,1)
                ax.add_patch(Polygon(c.vertices[ids]@basis,fc=color,ec=INK,lw=.85))
    ax.autoscale_view()
    ax.set_aspect("equal")
    ax.set_axis_off()


def construction(start,cube,rays,beta):
    fig = page("A 15-grain cluster extended to a cube",
               "The center keeps all 14 neighbors. Shared bisectors bound the outer grains as they extend to the six walls.")
    for k,(cells,title) in enumerate([(start[:1],"01   Center   ·   14 faces"),
                                      (start,"02   First shell   ·   15 grains"),
                                      (cube,"03   Filled cube   ·   100 µm per side")]):
        x = .055+.31*k
        fig.text(x,.84,title,weight="bold",fontsize=13)
        solid(fig.add_axes([x,.535,.266,.283]),cells)
    fig.text(.055,.49,"04   Section at U = 8 µm",weight="bold",fontsize=14)
    ax = fig.add_axes([.072,.085,.29,.36])
    for i,c in enumerate(cube):
        poly = section(c,1,8)[:,[0,2]]
        if len(poly):
            ax.add_patch(Polygon(poly,fc=COLORS[i],alpha=.78,ec=INK))
            pos = poly.mean(0) if i else (-2,7)
            ax.text(*pos,str(i),ha="center",va="center",weight="bold",
                    bbox=dict(boxstyle="round,pad=.16",fc="white",ec="none",alpha=.9))
    s,c = np.sin(np.deg2rad(beta)),np.cos(np.deg2rad(beta))
    for h in range(-45,50,5):
        ax.axhline(h,color="white",lw=.65,alpha=.68,zorder=2)
    ax.plot([-50,50],np.array([-50,50])*s/c,lw=2.5,color=INK)
    hs = np.arange(-15,16,5)
    ax.scatter(hs*c/s,hs,fc="white",ec=INK,zorder=4,s=27)
    ax.set(xlim=(-50,50),ylim=(-50,50),aspect="equal",xlabel="Incident depth D (µm)",ylabel="Height H (µm)")
    fig.text(.42,.49,"05   One ray crosses five grains",weight="bold",fontsize=14)
    fig.text(.42,.445,"The dark line follows v = 0 at 18.01727°. Dots mark 5 µm sheet centers.",color=MUTED)
    ax = fig.add_axes([.42,.287,.525,.117])
    for i,lo,hi in rays:
        ax.axvspan(lo,hi,fc=COLORS[i],ec="white")
        ax.text((lo+hi)/2,.5,f"G{i}\n{hi-lo:.2f}",ha="center",va="center",color="white",weight="bold")
    ax.set(xlim=(rays[0][1],rays[-1][2]),yticks=[],xlabel="Distance t along the ray (µm)    /    labels give chord lengths in µm")
    fig.text(.42,.18,"Four angular maxima",weight="bold",fontsize=14)
    fig.text(.42,.138,"G4 and G1 stay distinct at 0.9823° separation. G9 and G0 share a maximum",fontsize=12)
    fig.text(.42,.105,"at 0.2611°. G14 supplies the fourth. Colors identify grains across the panels.",fontsize=12)
    fig.text(.42,.05,"The three solids are scaled individually. Sheet positions illustrate sampling only.",color=MUTED)
    return fig


def slab_review(d):
    fig = page("When a short chord falls between sheets",
               "Two-grain control   /   Equal yield, full acceptance, 0.5 µm beam FWHM. Only the sheet lattice shifts between estimates.")
    for x,y,title in [(.064,.83,"01   Rays at U = −9 µm"),(.56,.83,"02   Close pair on the central ray"),
                      (.064,.434,"03   Sampling error at 5 µm pitch"),(.56,.434,"04   Worst case over slopes and offsets")]:
        fig.text(x,y,title,fontsize=14,weight="bold")
    ax = fig.add_axes([.068,.559,.405,.226])
    s,c = np.sin(np.deg2rad(d["beta_deg"])),np.cos(np.deg2rad(d["beta_deg"]))
    rot = np.array([[c,s],[-s,c]])
    polygon = np.array([[-50,-9],[50,-9],[50,9],[-50,9]])@rot
    body = Polygon(polygon,fc="#c3e5e1",ec=TEAL,lw=1.2)
    ax.add_patch(body)
    cut = float(d["u"]/d["b"])
    ax.axhspan(-30,cut,fc="#f9b481").set_clip_path(body)
    ax.axhline(cut,color=ORANGE,lw=1.4).set_clip_path(body)
    for v in d["v"]:
        ax.plot(*(np.array([[-50,v],[50,v]])@rot).T,color=INK,lw=2 if v==0 else .8)
    for k,color in enumerate([TEAL,ORANGE]):
        hs = d["heights"]+2.5*k
        for h in hs:
            ax.axhline(h,color=color,ls="--" if k else "-",lw=.75,alpha=.65)
        h = hs[abs(hs)<50*s]
        ax.scatter(h*c/s,h,s=30,c=color,marker="D" if k else "o",ec="white",lw=.6,zorder=4)
    ax.annotate("B   /   5 µm",xy=(-47.5*c,-47.5*s),xytext=(-28,-23),color=INK,weight="bold",
                arrowprops=dict(arrowstyle="->",color=INK))
    ax.text(21,12,"A",weight="bold")
    ax.set(xlim=(-54,54),ylim=(-27,27),aspect="equal",xlabel="Incident depth D (µm)",ylabel="Height H (µm)")
    ax = fig.add_axes([.566,.56,.385,.233])
    for y,col,marker,label in zip(d["intensity"],[INK,TEAL,ORANGE],[".","o","D"],
                                  ["Continuous","0 µm offset","+2.5 µm offset"]):
        ax.plot(d["mu"],y,color=col,marker=marker,ms=4,label=label,lw=1.8)
    ax.set(xlim=(11.98,13.02),xlabel="μ (°)   /   summed over φ",ylabel="Relative intensity")
    ax.legend(loc="upper left",frameon=False,fontsize=10)
    ax = fig.add_axes([.08,.14,.351,.243])
    err = d["mae"]*100
    im = ax.imshow(err[1],origin="lower",cmap="YlGnBu",aspect="auto",vmin=0)
    ax.set_xticks(np.arange(8),[f"{q*5:g}" for q in d["phases"]],fontsize=9)
    ax.set_yticks(np.arange(7),[f"{a:.1f}" for a in np.rad2deg(np.arctan(d["slopes"]))])
    ax.set(xlabel="Sheet offset (µm)",ylabel="Inclination in t–U plane (°)")
    fig.colorbar(im,cax=fig.add_axes([.444,.14,.011,.243])).set_label("MAE (pp)")
    ax = fig.add_axes([.574,.14,.373,.243])
    p = d["pitches"]
    worst = err.max((1,2))
    ax.loglog(p,worst,"o-",lw=2,color=TEAL)
    ax.set_xticks(p,[f"{x:g}" for x in p])
    ax.minorticks_off()
    ax.set(xlabel="Sheet pitch (µm)",ylabel="Maximum MAE (pp)")
    ax.grid(axis="y",alpha=.23)
    ax.annotate(f"{worst[-1]:.2g} pp",xy=(p[-1],worst[-1]),xytext=(2,26),textcoords="offset points")
    ax.annotate(f"{worst[1]:.2f} pp",xy=(5,worst[1]),xytext=(-60,-24),textcoords="offset points")
    fig.text(.065,.036,"MAE is the mean absolute error in B signal share across 61 columns at v = 0. One percentage point (pp) is 0.01 of total signal.",color=MUTED)
    return fig


def render(run):
    out = run/"figures"
    if out.exists():
        raise FileExistsError(out)
    headers,start,cube,rays,d = inputs(run)
    figures = {"construction":construction(start,cube,rays,d["beta_deg"]),"review":slab_review(d)}
    import scipy
    record = dict(created=datetime.now(timezone.utc).isoformat(),inputs=headers,
                  script=digest(Path(__file__).resolve()),python=sys.version,scipy=scipy.__version__,
                  numpy=np.__version__,matplotlib=mpl.__version__,h5py=h5py.__version__,
                  checks=["all voxel IDs","row intensity","domain counts","component peak labels"],
                  outputs={})
    out.mkdir()
    for name,fig in figures.items():
        path = out/(name+".png")
        with path.open("xb") as fp:
            fig.savefig(fp,format="png",dpi=175)
        record["outputs"][path.name] = digest(path)
    with (out/"verification.json").open("x") as fp:
        json.dump(record,fp,indent=2,allow_nan=False)
    print("Verified cube, row and upstream hashes. Saved",*record["outputs"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    path = parser.parse_args().run.resolve(strict=True)
    if path.parent!=RUNS:
        parser.error("Expected a run in results/synthetic")
    render(path)
