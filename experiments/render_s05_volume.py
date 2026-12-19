"""Render exact 3B.4 geometry using the project Darfix HSV convention. Darfix venv."""
import argparse
import base64
import hashlib
import io
import json
from importlib.metadata import version
from pathlib import Path
import sys

from colorstamps import apply_stamp
import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.patches import Polygon
import numpy as np
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"experiments"))
from s05_volume_viewer import HTML

RUNS=ROOT/"results/synthetic"
INK,GRAY,TEAL,GOLD="#102c43","#435e74","#006960","#b85616"


def digest(path):
    if path.resolve(strict=True)!=path or not path.is_relative_to(ROOT):
        raise ValueError("Expected an unlinked project file")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def palette(refs):
    w=np.linspace(0.,1.,1001)[:,None]
    q=(1-w)*refs[0]+w*refs[1]
    rgb,key=apply_stamp(q[:,0,None],q[:,1,None],"hsv",
                        vmin_0=refs[:,0].min(),vmax_0=refs[:,0].max(),
                        vmin_1=refs[:,1].min(),vmax_1=refs[:,1].max(),
                        sat=40,clip="none",l=1000)
    if not np.isfinite(rgb).all():
        raise ValueError("Nonfinite color")
    return rgb[:,0],key.cmap


def page(title, subtitle):
    mpl.rcParams.update({"font.size":11,"font.family":"DejaVu Sans","text.color":INK,
        "axes.labelcolor":INK,"xtick.color":GRAY,"ytick.color":GRAY,"axes.edgecolor":"#8294a3",
        "axes.spines.right":False,"axes.spines.top":False})
    fig=Figure(figsize=(15,10),facecolor="#fbfcfe")
    fig.text(.056,.946,"DFXM    /    SYNTHETIC SLAB      •      3B.4",color=TEAL,weight="bold",fontsize=12)
    fig.text(.055,.89,title,fontsize=23,weight="bold")
    fig.text(.056,.85,subtitle,fontsize=13,color=GRAY)
    return fig


def draw_slab(ax,s,c,lut):
    # Orthographic view from negative t, positive U, positive v. The three
    # visible exterior faces are planar. Project their exact corner coordinates.
    a,e=np.deg2rad([37,42])
    basis=np.array([[np.cos(a),np.sin(a)*np.sin(e)],
                    [np.sin(a),-np.cos(a)*np.sin(e)],[0,np.cos(e)]])
    def p(t,u,v):
        return np.array([t,u,v]) @ basis
    def cut(t,v):
        return p(t,s*t+c*v,v)
    def face(points,color):
        ax.add_patch(Polygon(points,fc=color,ec=INK,lw=1.2,joinstyle="round"))
    for j,col in enumerate([lut[0],lut[-1]]):
        u=(-15,15)[j]
        face([p(-50,u,-5),cut(-50,-5),cut(-50,5),p(-50,u,5)],col)
        face([p(-50,u,5),p(50,u,5),cut(50,5),cut(-50,5)],col)
    face([p(-50,15,-5),p(50,15,-5),p(50,15,5),p(-50,15,5)],lut[-1])
    ax.plot(*np.array([cut(-50,-5),cut(-50,5),cut(50,5)]).T,c=INK,lw=2.1)
    for t,u,label in [(16,-6,"A"),(-18,7,"B")]:
        ax.text(*p(t,u,5),label,fontsize=20,weight="bold",ha="center",va="center")
    def dimension(start,end,offset,label):
        for point in [start,end]:
            ax.plot(*np.stack([point,point+offset]).T,c="#9aabba",lw=.9)
        ax.annotate("",xy=start+offset,xytext=end+offset,
                    arrowprops=dict(arrowstyle="<->",lw=1.1,color=GRAY,shrinkA=0,shrinkB=0))
        angle=np.degrees(np.arctan2(*(end-start)[::-1]))
        ax.text(*((start+end)/2+offset),label,ha="center",va="center",rotation=angle,
                fontsize=11,bbox=dict(fc="#fbfcfe",ec="none",pad=1.5))
    dimension(p(-50,15,-5),p(50,15,-5),np.array([2.5,-5]),"100 µm   /   outgoing ray t")
    dimension(p(-50,-15,-5),p(-50,15,-5),np.array([-4,-3]),"U   /   30 µm")
    ax.annotate("v   /   10 µm",xy=p(50,15,0),xytext=(55,19),ha="center",fontsize=11,
                arrowprops=dict(arrowstyle="->",color=GRAY))
    ax.annotate("Inclined interface",xy=cut(-10,5),xytext=(-38,21),fontsize=12,
                arrowprops=dict(arrowstyle="->",color=INK,lw=1.2))
    ax.set(xlim=(-56,64),ylim=(-40,34),aspect="equal")
    ax.set_axis_off()


def volume(d,m,lut,key):
    fig=page("Two uniform subgrains give a continuous mosaicity ramp",
             "Combined boundary tilt    /    Close pair 30–31    /    Equal scattering per µm    /    One shared min–max color scale")
    refs=d["refs"]
    s,c=[m["planes"]["both"][k] for k in ("s","c")]
    draw_slab(fig.add_axes([.016,.343,.645,.485]),s,c,lut)
    ax=fig.add_axes([.739,.525,.177,.252])
    lo,hi=refs.min(0),refs.max(0)
    ax.imshow(key,origin="lower",extent=(lo[1],hi[1],lo[0],hi[0]),aspect="auto")
    ax.plot(refs[:,1],refs[:,0],ls="--",lw=1,color=INK)
    ax.scatter(refs[:,1],refs[:,0],c=lut[[0,-1]],s=100,ec=INK,clip_on=False,zorder=3)
    for xy,label,offset in [(refs[0,::-1],"A",(-18,8)),(refs[1,::-1],"B",(9,-18))]:
        ax.annotate(label,xy,xytext=offset,textcoords="offset points",weight="bold",fontsize=13)
    ax.set(xticks=np.linspace(lo[1],hi[1],3),yticks=np.linspace(lo[0],hi[0],3),
           xlabel="μ center (°)",ylabel="φ center (°)")
    ax.set_title("Darfix HSV key",fontsize=14,weight="bold",pad=14)
    for i,y in enumerate([.425,.389]):
        fig.text(.693,y,"AB"[i],weight="bold",ha="center",
                 bbox=dict(boxstyle="round,pad=.3",ec="none",fc=lut[1000*i]))
        fig.text(.716,y,f"μ {refs[i,1]:.5f}°     φ {refs[i,0]:.5f}°",fontsize=12)
    u=np.linspace(-15,15,901)
    for i,(name,x,y) in enumerate([
        ("True section through v = 0",u,np.linspace(-50,50,401)),
        ("Projected angular COM",u,np.linspace(-5,5,301))]):
        ax=fig.add_axes([.072+.475*i,.132,.392,.157])
        if i==0:
            color=lut[((x>=s*y[:,None])*1000).astype(int)]
            ax.plot(s*y,y,lw=1.25,c=INK)
        else:
            w=np.clip(.5+(x-c*y[:,None])/(100*s),0,1)
            color=lut[np.rint(w*1000).astype(int)]
        ax.imshow(color,extent=(-15,15,y[0],y[-1]),origin="lower",aspect="auto",interpolation="nearest")
        ax.set(yticks=[y[0],0,y[-1]],ylabel=["t (µm)","v (µm)"][i],xlabel="Transverse position U (µm)")
        ax.set_title(name,loc="left",fontsize=14,weight="bold",pad=10)
    fig.text(.056,.024,"Lower panels use separate vertical scales. White in the projection means equal contributions from A and B. The model has no intermediate orientation.",
             fontsize=11,color=GRAY)
    return fig


def correction(d):
    fig=page("How much of the angular gradient comes from mixing?",
             "Central row    /    Signed differences over 0.5 µm    /    Both input orientations are fixed throughout the slab")
    axes=fig.subplots(2,2)
    fig.subplots_adjust(left=.09,right=.955,bottom=.135,top=.76,wspace=.27,hspace=.58)
    u=d["u"]
    x=(u[1:]+u[:-1])/2
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e0e7ef")
        ax.set(xlim=(-15,15),xlabel="Transverse position U (µm)",ylabel="Angular slope (mrad/µm)")
    a,b,c,e=axes.flat
    for i,(name,color) in enumerate([("φ","#305dbc"),("μ","#9e3277")]):
        a.plot(x,d["raw1"][:,i],color=color,lw=2.2,label=name+" measured")
        a.plot(x,d["term1"][:,i],color=INK,lw=1.3,ls="--",label=name+" predicted")
        b.plot(x,(d["raw1"]-d["term1"])[:,i],color=color,lw=2,label=name+" residual")
    a.set_ylim(-.27,.2)
    b.set_ylim(a.get_ylim())
    a.legend(ncol=2,fontsize=9,loc="upper center")
    b.text(0,.08,"Both residuals below 10⁻¹² mrad/µm",ha="center",weight="bold",color=TEAL)
    b.legend(loc="lower center",ncol=2)
    direction=d["refs"][1]-d["refs"][0]
    direction/=np.linalg.norm(direction)
    c.plot(x,d["raw2"]@direction,color=INK,lw=2,label="Actual gradient at r = 2")
    c.plot(x,d["equal2"]@direction,color=GOLD,lw=2,label="Residual assuming r = 1")
    for z in d["proxy1"]:
        e.plot(x,z@direction,color=GRAY,lw=1,alpha=.22)
    e.plot(x,d["proxy1"][4]@direction,lw=1.8,color=GOLD,label="Residual at 2.5 µm offset")
    e.plot(x,d["raw1"]@direction,color=INK,ls="--",lw=2,label="Before subtraction")
    for ax in (c,e):
        ax.legend(loc="upper right",fontsize=9)
    e.set_ylim(-1.32,.82)
    for ax,title in zip(axes.flat,["A    Measured COM and geometric prediction","B    Subtract the signed mixing term",
                                    "C    Wrong scattering ratio","D    Weights from sparse 5 µm sheets"]):
        ax.set_title(title,loc="left",weight="bold",fontsize=14,pad=11)
    fig.text(.059,.035,"A–B use equal scattering. C–D show signed slope along A → B. Gray lines show all eight offsets. This test concerns the whole-map COM only.",
             fontsize=11,color=GRAY)
    return fig


def render(run, dest):
    parent_hash=digest(run/"check.json")
    m=json.loads((run/"check.json").read_text())
    if (m["schema"]!="s05-geometric-gradient-1" or m["arrays"]!=digest(run/"gradients.npz")
            or m["budget"]!=digest(RUNS/"3b4-v1/budget.h5")
            or m["script"]!=digest(ROOT/"experiments/s05_geometric_gradient.py")):
        raise ValueError("Changed numerical inputs")
    dest.mkdir()
    record=dict(parent=parent_hash,source=digest(Path(__file__).resolve()),
                python=sys.version,versions={k:version(k) for k in ["darfix","colorstamps","matplotlib","numpy"]})
    with np.load(run/"gradients.npz") as d:
        lut,key=palette(d["refs"])
        record["phi_mu_deg"]=d["refs"].tolist()
        for name,fig in [("volume",volume(d,m,lut,key)),("correction",correction(d))]:
            path=dest/(name+".png")
            with path.open("xb") as fp:
                fig.savefig(fp,dpi=170,format="png")
            record[path.name]=digest(path)
        key_file=io.BytesIO()
        Image.fromarray(np.rint(key[::-1]*255).astype("uint8")).save(key_file,format="PNG")
        content=dict(refs=d["refs"].tolist(),planes=m["planes"],
                     lut=np.rint(lut*255).astype(int).tolist(),
                     key=base64.b64encode(key_file.getvalue()).decode("ascii"))
        record["viewer_template"]=digest(ROOT/"experiments/s05_volume_viewer.py")
        with (dest/"volume.html").open("x",encoding="utf-8") as stream:
            stream.write(HTML.replace("__MODEL__",json.dumps(content,separators=(",",":"))))
        record["volume.html"]=digest(dest/"volume.html")
    with (dest/"manifest.json").open("x") as fp:
        json.dump(record,fp,indent=2)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run=parser.parse_args().run.resolve(strict=True)
    if run.parent!=RUNS:
        parser.error("Use a synthetic gradient run")
    render(run,run/"figures")
