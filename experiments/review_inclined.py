"""Independent projection checks, row-continuity control and S05 review figure."""
import argparse
from pathlib import Path
import sys

import h5py
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_inclined import (ROOT,PIXEL,SHAPE,COORDS,FIT,read,pull,transform,digest,
                           verify,identity,save,propagate,resolve)


def check_map(h,model):
    # Construct piecewise affine bases solely from the old inverse reslicer.
    # Recover XY and fractional height without calling the 4C forward function.
    info,fit = read(COORDS),read(FIT)
    levels = np.arange(47)
    basis = np.array([[125.,100.,0.],[126.,100.,0.],[125.,101.,0.],[125.,100.,1.]])
    pts = (basis[None]+levels[:,None,None]*[0,0,1]).reshape(-1,3)
    projected = transform(pts[:,:2],np.interp(pts[:,2],np.arange(48),info["d"]),
                          info["tf"]["registered"],True)
    coords = pull(info,fit,projected,pts[:,2],model).reshape(-1,4,3)
    inv = np.linalg.inv(coords[:,1:]-coords[:,:1])
    g = h[model]
    sample = np.linspace(0,len(g["voxel"])-1,4096,dtype=int)
    voxel = np.array(np.unravel_index(g["voxel"][:][sample],h.attrs["shape_yxz"])).T
    delta = (voxel[:,None]-coords[:,0])[:,:,None,:] @ inv
    delta = delta[:,:,0,:]
    i,j = np.nonzero((delta[:,:,2]>=0)&(delta[:,:,2]<1))
    np.testing.assert_array_equal(i,np.arange(len(sample)))
    xy = delta[i,j,:2]+[125,100]
    layer = delta[i,j,2]+j
    native = transform(xy,np.interp(layer,np.arange(48),info["d"]),info["tf"]["registered"],True)
    r,z = np.divmod(g["cell"][:][sample],SHAPE[1])
    np.testing.assert_array_equal(np.floor(xy+.5),np.c_[PIXEL[r]%256,PIXEL[r]//256])
    np.testing.assert_array_equal(np.floor((4*native[:,1]+1.5-549)/2+.5),z)
    return len(sample)


def audit(h):
    p,g = h["projection"],h["C/42"]
    ray,ok,seed = p["ray"][:],p["eligible"][:],g["seed"][:]
    pop = p["population"][:]
    n = np.bincount(ray[ok],minlength=len(PIXEL))
    diag = dict(voxel_checks={m:check_map(h,m) for m in ("C","wider")},
                all_peaks_at_seeds=np.bincount(ray)[ray[seed]],
                seed_groups=np.unique(pop[seed]),in_seed_groups=np.isin(pop,pop[seed]).sum())
    edges = {k:v[:] for k,v in p["links"].items()}
    same = ray[edges["left"]]//252==ray[edges["right"]]//252
    horizontal = {k:v[same] for k,v in edges.items()}
    window = g["window"][:]
    for name in ("population","direct"):
        a = g[name+"/assignment"][:]
        parent,z = g[name+"/peak"][:],g[name+"/depth"][:]
        cost = propagate(window,ray,ok,seed,horizontal,horizontal["status"],name=="direct")
        along = resolve(cost,ray,SHAPE)[0]
        stable = a>=0
        for other in ("C/40","C/44","wider/42"):
            stable &= a==h[f"{other}/{name}/assignment"][:]
        # Independently enumerate the exact voxel labels using flat YXZ ids.
        # Only voxels in the window AND a qualifying bin can receive one.
        site = h["C/cell"][:]
        values = h["C/contrast"][:]
        chosen = (values>17.25)&(values<42)&(a.ravel()[site]>=0)
        cell = site[chosen]
        index = h["C/voxel"][:][chosen]
        label = a.ravel()[cell]
        assert len(np.unique(index))==len(index)
        np.testing.assert_array_equal(ray[label],cell//SHAPE[1])
        diag[name] = dict(x_only_reached=np.isfinite(cost).any(1).sum(),x_only_alone=(along>=0).sum(),
                          xy_rays=len(np.unique(ray[parent])),xy_single_rays=(a>=0).any(1).sum(),
                          single_on_multipeak=((a>=0)&(n[:,None]>1)).sum(),
                          stable_bins=stable.sum(),stable_voxels=stable.ravel()[cell].sum(),
                          single_voxels=len(index))
    for x,y in [(125,100),(95,111)]:
        r = (y-88)*252+x-2
        examples = {}
        for name in ("population","direct"):
            k = g[name+"/peak"][:]
            ix = np.unique(k[ray[k]==r])
            examples[name] = dict(ids=p["uid"][:][ix],angles=p["angle_deg"][:][ix],groups=pop[ix])
        diag[f"{x}_{y}"] = dict(n=n[r],runs=len(np.unique(g["runs"][r]))-1,**examples)
    return diag


def figure(h,path):
    p,g = h["projection"],h["C/42"]
    r,ok,seed = p["ray"][:],p["eligible"][:],g["seed"][:]
    n = np.bincount(r[ok],minlength=len(PIXEL))
    fig,axs = plt.subplots(2,2,figsize=(14,8.6))
    fig.subplots_adjust(top=.85,left=.07,right=.97,bottom=.15,wspace=.22,hspace=.48)
    fig.text(.07,.945,"S05   /   How far do edge observations reach?",fontsize=21,weight="bold",color="#142944")
    fig.text(.07,.902,"TF57 8.1    •    4×4 detector bins    •    model C    •    PCT contrast 17.25–42    •    conditional assignments",fontsize=12,color="#385573")
    a,b = [g[k+"/assignment"][:] for k in ("population","direct")]
    for ax,data,title,cmap in zip(axs[0],[n,(b>=0).sum(1)],
                                  ["A    Eligible peaks per pixel","B    Direct method, bins with one reachable peak"],
                                  ["viridis","magma"]):
        im = ax.imshow(np.ma.masked_equal(data.reshape(25,252),0),extent=(1.5,253.5,112.5,87.5),
                       aspect="auto",interpolation="nearest",cmap=cmap,vmin=0)
        ax.set_facecolor("#eaeef1")
        ax.set(xlim=(74,174),xlabel="Projection column",ylabel="Projection row")
        ax.set_yticks([88,94,100,106,112])
        ax.set_title(title,loc="left",weight="bold",pad=10)
        fig.colorbar(im,ax=ax,pad=.02,aspect=28)
        ax.scatter(PIXEL[r[seed]]%256,PIXEL[r[seed]]//256,s=48,lw=1.6,facecolors="none",edgecolors="#20d4ef")
        ax.scatter(125,100,marker="+",s=70,color="#f05837",lw=2)
        ax.text(127,100,"P05",va="center",color="#b53218",weight="bold",bbox=dict(fc="white",ec="none",pad=1))
    palette = ["#f7f8f9","#ced7e0","#197f80","#d45036"]
    pitch = h.attrs["depth_pitch_um"]
    for ax,assign,title in zip(axs[1],[a,b],["C    Population first    /    row 111","D    Direct assignment    /    row 111"]):
        state = np.where(assign==-2,3,np.where(assign>=0,2,g["window"][:].astype(int)))
        image = state.reshape(25,252,101)[23].T
        ax.imshow(image,origin="lower",extent=(1.5,253.5,-50.5*pitch,50.5*pitch),aspect="auto",
                  cmap=ListedColormap(palette),vmin=0,vmax=3,interpolation="nearest")
        ax.set(xlim=(84.5,103.5),ylim=(-112,45),xlabel="Projection column",ylabel="Nominal beam depth (µm)")
        ax.set_xticks(np.arange(85,104,2))
        ax.set_title(title,loc="left",weight="bold",pad=10)
        ax.annotate("x = 95",xy=(95,-54),xytext=(98,-90),arrowprops=dict(arrowstyle="->",color="#20314c"),weight="bold")
    for ax in axs.ravel():
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.legend(handles=[Patch(color=c,label=t) for c,t in zip(palette[1:],["PCT window, no path","One reachable peak","Competing peaks"])],
               loc="lower center",bbox_to_anchor=(.5,.044),ncol=3,frameon=False)
    fig.text(.5,.022,"Cyan rings mark the nine seeds. Each lower panel cuts across inclined bundles at one detector row, spanning multiple sample heights.",
             ha="center",fontsize=10,color="#385573")
    fig.savefig(path,dpi=165)
    plt.close(fig)


def run(out):
    if out.parent.parent!=ROOT/"results" or out.exists():
        raise ValueError("Choose a new review directory inside the run")
    meta = verify(out.parent,"rays")
    assert digest(FIT)==meta["parents"]["fit"] and digest(COORDS)==meta["parents"]["coordinates"]
    with h5py.File(out.parent/"rays.h5") as h:
        diag = audit(h)
        out.mkdir()
        figure(h,out/"reach.png")
    save(out/"review.json",dict(**identity(),checks=diag,parent=digest(out.parent/"rays.json"),
         code=digest(Path(__file__).resolve()),outputs={"reach.png":digest(out/"reach.png")}))
    print(diag)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("review",type=Path)
    run(parser.parse_args().review.resolve())
