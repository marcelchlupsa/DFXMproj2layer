"""Check crop order and render the completed Stage 2D diagnostics."""
import argparse
import csv
from pathlib import Path
import sys

import h5py
import matplotlib as mpl
from matplotlib.figure import Figure
import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0,str(Path(__file__).resolve().parent))
from stack_displacement import RUN,PARENT,TF,N,read,save,table,digest,ANCHOR,grid

INK,TEAL,RED,BLUE,GRAY = "#17324b","#007567","#b24723","#28639b","#647889"
COL = dict(A=GRAY,Bx=BLUE,C=RED,D=TEAL)
mpl.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.titleweight":"bold","axes.titlecolor":INK,"text.color":INK})


def page(title,sub,rows,cols,size=(14,9)):
    fig = Figure(figsize=size,facecolor="#f8fafc")
    fig.text(.06,.939,title,weight="bold",fontsize=21)
    fig.text(.061,.893,sub,color=GRAY,fontsize=12)
    axes = fig.subplots(rows,cols)
    fig.subplots_adjust(left=.085,bottom=.09,right=.96,top=.81,hspace=.42,wspace=.24)
    return fig,axes


def verify(out,h,folder):
    for k,v in read(out/"scores.json")["files"].items():
        if digest(out/k)!=v:
            raise ValueError(k)
    raw = np.load(PARENT/"zsum.npy",mmap_mode="r")
    y = np.stack([raw[552:748,200:700,i].reshape(49,4,125,4).sum((1,3)) for i in N])
    with h5py.File(TF/"full/layer_volume.h5") as f:
        x = f["native"][:,138:187,50:175]
    corr = np.corrcoef(np.log1p(x.reshape(48,-1)),np.log1p(y.reshape(48,-1)))[:48,48:]
    np.testing.assert_array_equal(corr.argmax(1),N)
    np.savetxt(folder/"crop_correlations.csv",corr,delimiter=",")
    z = np.array(h["z"])
    q = grid(np.column_stack([125+0*N,150+0*N,N]))
    np.testing.assert_allclose(grid(q,True)[:,2],N)
    w = np.array(h["mats"]["wider"])
    pct = np.column_stack([q,np.ones(48)])@np.linalg.inv(w)
    np.testing.assert_allclose((pct@w)[:,:3],q,atol=1e-10,rtol=0)
    # Project the same PCT points through the separated rotation and stretch.
    basis = h["basis"]["wider"]
    pc = (np.r_[ANCHOR,1]@np.linalg.inv(w))[:3]
    rotated = (pct[:,:3]-pc)@basis["rotation"]*.65
    ell = np.array(basis["lower"])
    stripped = ell.copy()
    stripped[2,:2] = 0
    delta = rotated@(stripped-ell)
    np.testing.assert_allclose(delta[:,:2],h["shifts"]["D"],atol=1e-9,rtol=0)
    np.savetxt(folder/"probe.csv",np.column_stack([N,N+1,z,q,pct[:,:3],delta[:,:2]]),
               delimiter=",",header="index0,section1,samz_um,iso_x,iso_y,iso_z,pct_x,pct_y,pct_crop_z,delta_col_um,delta_row_um")
    s = np.array(h["shifts"]["C"])
    diff = (s-delta[:,:2])
    dots = np.diff(s[[0,-1]],axis=0)[0]
    other = np.diff(delta[[0,-1],:2],axis=0)[0]
    return dict(min_crop_correlation=np.diag(corr).min(),C=dots,D=other,
                discrepancy_um=np.linalg.norm(dots-other),max_centered_error=np.linalg.norm(diff,axis=1).max(),
                angle_deg=np.rad2deg(np.arccos(dots@other/np.linalg.norm(dots)/np.linalg.norm(other))))


def summary(out,h,m,folder):
    with (out/"sections.csv").open() as f:
        rr = list(csv.DictReader(f))
    ang,err = read(out/"angular.json"),read(out/"landmark_errors_um.json")
    reserved = np.array(h["reserved"])-1
    fl = np.array(h["flagged"])-1
    pairs = np.where(~(np.isin(N[:-1],fl)|np.isin(N[1:],fl)))[0]
    scores = {}
    for k in ["legacy","wider"]+list(ang):
        r = [x for x in rr if x["model"]==k]
        assert all(x["old_n"]==x["core_n"] for x in r)
        a = np.array([float(x["internal"]) for x in r])
        data = dict(name=k,train=a[np.array(h["train"])-1].mean(),reserved=a[reserved].mean(),
                    early=a[reserved[:4]].mean(),middle=a[reserved[4:8]].mean(),high=a[reserved[8:]].mean(),
                    flagged=a[fl].mean(),coverage=np.mean([float(x["coverage"]) for x in r]))
        if k in ang:
            v = np.array(m["pair"][k])[:,1]
            data.update(local=ang[k]["local"],joint=ang[k]["joint"],
                        RMS_um=np.sqrt(np.mean(np.sum(np.array(err[k])**2,axis=1))),
                        adjacency=v[pairs].mean(),high_adjacency=v[pairs[pairs>=36]].mean(),
                        slope_col=m["train_slopes"][k][0],slope_row=m["train_slopes"][k][1])
        scores[k] = data
    table(folder/"comparison.csv",[scores[k] for k in list(ang)+["legacy","wider"]])
    return scores


def trajectory(h,scores):
    fig,ax = page("Two fits predict similar shifts between sections",
        "All shifts add to the measured DFXM coordinates. The two fits share DFXM data. Each uses a different reference image.",2,2)
    z = np.array(h["z"])
    s = {k:np.array(v) for k,v in h["shifts"].items()}
    x = s["Bx"][:,0]
    u = z-z[0]
    for a in ax[0]:
        a.axvline(u[41],ls=":",color=GRAY)
        a.set_xlabel("Measured samz from first section (µm)")
    a = ax[0,0]
    a.plot(u,x-x[0],"o",ms=4,color=BLUE,label="samx")
    a.plot(u,np.polyval(np.polyfit(u,x-x[0],1),u),color=INK,lw=1,label="Linear fit")
    a.set(title="Motor excursion   /   +14.03 µm",ylabel="Δsamx (µm)")
    a.legend(frameon=False)
    a = ax[0,1]
    a.plot(u,x-np.polyval(np.polyfit(u,x,1),u),".-",color=BLUE)
    a.axhline(0,color=GRAY,lw=.7)
    a.set(title="Departure from linear motion",ylabel="samx residual (µm)")
    a.text(.98,.04,"Dotted line marks restart",ha="right",transform=a.transAxes)
    a = ax[1,0]
    for k,label in [("Bx","Motor → column"),("C","TF57 excess"),("D","PCT section shear")]:
        q = s[k]-s[k][0]
        a.plot(*q.T,color=COL[k],ls="--" if k=="D" else "-",lw=2,label=label)
        a.scatter(*q[-1],c=COL[k])
    for k,label in zip(["pitch","image","rigid"],["Landmarks","2B image","2C rigid"]):
        p = np.array(h["refs"][k])
        a.scatter(*(p[-1]-p[0])[:2],marker="x",color=GRAY)
        a.annotate(label,(p[-1]-p[0])[:2],xytext=(4,5),textcoords="offset points",fontsize=9)
    a.set(xlim=(-7,27),ylim=(-70,14),xlabel="Column shift (µm)",ylabel="Row shift (µm)",title="First to last section   /   crosses use rigid references")
    a.legend(frameon=False,fontsize=9,loc="lower left")
    a = ax[1,1]
    for k,name in [("A","Original"),("Bx","+samx column"),("revBy","−samx row"),("C","TF57"),("D","PCT"),("revC","Reverse TF57"),("revD","Reverse PCT")]:
        pt = (scores[k]["local"],scores[k]["reserved"])
        a.scatter(*pt,color=COL.get(k,GRAY))
        offset = {"C":(-42,-12),"D":(-35,6),"revD":(5,-12),"revBy":(-82,4),"A":(5,-9)}.get(k,(5,4))
        a.annotate(name,pt,xytext=offset,textcoords="offset points",fontsize=9)
    a.axhline(scores["wider"]["reserved"],ls="--",color=TEAL)
    a.text(.38,.45,"Wider affine PCT reference",color=TEAL)
    a.set(xlim=(.35,.75),ylim=(0,.51),xlabel="TF57 held-out local angular cosine",
          ylabel="Reserved PCT correlation",title="Agreement after a new rigid PCT fit")
    return fig


def morphology(h,m,log):
    fig,ax = page("A shear tilts the visible centerline",
        "Log Z-sum, averaged through 12 µm at fixed physical offsets. White denotes missing coverage. Points show section-wide midranges.",2,2)
    z = np.array(h["z"])
    extent = np.r_[z[0]-(z[1]-z[0])/2,(z[:-1]+z[1:])/2,z[-1]+(z[-1]-z[-2])/2]
    step = [h["dx"],h["dy"]]
    axes = [(np.arange(n)-n//2)*v for n,v in zip([501,201],step)]
    mid = np.median(np.array(m["centers"])[np.array(h["train"])-1],axis=0)
    for row,k in enumerate(["A","C"]):
        s = np.array(h["shifts"][k])
        for j in range(2):
            a = ax[row,j]
            for i in N:
                strip = abs(axes[1-j]+s[i,1-j]-mid[1-j])<=6
                line = log[i][strip].mean(0) if j==0 else log[i][:,strip].mean(1)
                edges = axes[j]+s[i,j]
                a.pcolormesh(extent[i:i+2],np.r_[edges-step[j]/2,edges[-1]+step[j]/2],
                             line[:,None],vmin=0,vmax=7,cmap="magma",shading="flat")
            center = np.array(m["centers"])[:,j]+s[:,j]
            a.scatter(z,center,s=10,c="#51eff6",edgecolors=INK,lw=.3)
            fl = np.array(h["flagged"])-1
            a.scatter(z[fl],center[fl],s=47,facecolors="none",edgecolors="white")
            a.set(xlabel="samz (µm)",ylabel=["Column (µm)","Row (µm)"][j],
                  title=["Original","TF57 correction"][row]+"   /   "+["column","row"][j]+
                  f" center slope {m['train_slopes'][k][j]:+.3f}",ylim=[(-132,132),(-180,140)][j])
    return fig


def overlay(h,arrays,scores):
    fig,ax = page("Internal contrast after rigid registration",
       "Cyan shows log Z-sum. Red shows inverted PCT contrast. White indicates agreement in bright detail. Gray marks missing PCT.",3,4,(15,11))
    fig.subplots_adjust(left=.06,right=.985,bottom=.05,wspace=.07,hspace=.15,top=.815)
    for i,l in enumerate([8,30,45]):
        a = arrays["log"][l-1]
        def bp(a):
            return gaussian_filter(a,(1/h["dy"],1/h["dx"]))-gaussian_filter(a,(6/h["dy"],6/h["dx"]))
        val = np.clip(.4+bp(a)*.36,0,1)
        for j,k in enumerate(["A","C","D","wider"]):
            p = arrays[k][l-1]
            red = np.clip(.4+bp(-np.clip(np.nan_to_num(p,nan=53),33,53))*.13,0,1)
            rgb = np.stack([red,val,val],-1)
            rgb[~np.isfinite(p)] = .72
            axis = ax[i,j]
            axis.imshow(rgb,extent=(-250.5*h["dx"],250.5*h["dx"],100.5*h["dy"],-100.5*h["dy"]))
            axis.set(ylim=(68,-132),xticks=[],yticks=[])
            if i==0:
                axis.set_title(["Original + rigid","TF57 + rigid","PCT shear + rigid","Wider affine"][j]+
                               f"\nReserved mean {scores[k]['reserved']:.3f}",fontsize=12)
            if j==0:
                axis.set_ylabel(f"Section {l}",weight="bold")
            axis.plot([48,98],[54,54],lw=3,color="white")
            axis.text(73,45,"50 µm",ha="center",color="white",fontsize=9)
    return fig


def render(out):
    if out.parent!=RUN.parent:
        raise ValueError(out)
    folder = out/"review"
    folder.mkdir()
    h,m = read(out/"coordinates.json"),read(out/"morphology.json")
    record = verify(out,h,folder)
    scores = summary(out,h,m,folder)
    with h5py.File(out/"diagnostics.h5") as f:
        for name,fig in [("motion",trajectory(h,scores)),("profiles",morphology(h,m,f["log"][:])),
                         ("overlays",overlay(h,f,scores))]:
            with (folder/(name+".png")).open("xb") as fp:
                fig.savefig(fp,format="png",dpi=165)
    save(folder/"verification.json",dict(checks=record,parent=digest(out/"scores.json"),
         script=digest(Path(__file__)),matplotlib=mpl.__version__,
         outputs={p.name:digest(p) for p in folder.iterdir()}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    render(parser.parse_args().run.resolve(strict=True))
