"""Export PCT on the native DFXM crop and inspect both candidates on reserved sections."""
import argparse
import json
import sys
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"experiments"))
from refine_pct import grid, read, pull_xyz, proxy, correlate, RESERVED, XS, YS, ZS


def warp(tomo, points, matrix, cropped=False):
    q = pull_xyz(points,matrix)
    valid = (q[...,2]>=1)&(q[...,2]<=681)
    q[...,2] += 349
    v = map_coordinates(tomo,np.moveaxis(q[...,[1,0,2]]-1,-1,0),
                        order=1,cval=np.nan,prefilter=False)
    if cropped:
        v[~valid] = np.nan
    return v


def export(run):
    summary = json.loads((run/"registration.json").read_text())
    transforms = np.array(summary["transforms"])
    d,z,_ = read(run)
    tomo = np.load(run/"tomo3.npy",mmap_mode="r")
    names = ["original_crop","original_extended","fixed_pitch","image_refined"]
    metrics = []
    with h5py.File(run/"registered.h5","x") as f:
        f.attrs.update(schema="pct-registration-v1",axis_order="layer, row, column",
                       units="PCT reconstructed intensity, NaN outside source",
                       crop="DFXM zsum(550:750,200:700,1:48), MATLAB one-based",
                       convention="[x y z 1] PCT crop @ T = DFXM isotropic. tomo3 z = crop z + 349",
                       pitch_xyz_um=[float(d["dx"]),float(d["dy"]),float(d["dz"])],
                       reconstruction="preliminary_segmentation.mat / tomo3",
                       dfxm="log(1+zsum), native sampling", pct_pitch_um=float(d["dxP"]))
        f["log_zsum"] = z
        for key,values in zip("xyz",[XS,YS,ZS]):
            f["isotropic_"+key] = values
        f["reserved_layers_one_based"] = RESERVED
        for key,mat in zip(names,transforms[[0,0,1,2]]):
            ds = f.create_dataset(key,shape=z.shape,dtype="f",chunks=(1,201,501),compression="lzf")
            ds.attrs["T"] = mat
            scores=[]
            for k in range(1,49):
                v = warp(tomo,grid([k])[0],mat,key=="original_crop")
                ds[k-1] = v
                if k in RESERVED:
                    b = proxy(v)
                    scores.append([float(np.isfinite(v).mean()),correlate(z[k-1],b) if b.any() else np.nan])
            metrics.append(scores)
        f["validation_coverage_and_correlation"] = metrics
        f["validation_coverage_and_correlation"].attrs["order"] = ",".join(names)
    print("Full-source sensitivity, coverage and mean correlations",np.nanmean(metrics,axis=1))
    print("Original crop unsupported layers",RESERVED[np.isnan(np.array(metrics)[0,:,1])])
    draw(run,summary)


def draw(run,summary):
    ink,teal,rust = "#172d45","#00766e","#b34a23"
    plt.rcParams.update({"font.size":11,"text.color":ink,"axes.labelcolor":ink})
    fig = plt.figure(figsize=(15,12.6),facecolor="white")
    fig.text(.046,.953,"Quenched CuAlMn    /    DFXM and phase-contrast tomography",size=21,weight="bold")
    fig.text(.046,.916,"Four reserved sections    •    Native 2× DFXM crop    •    Same physical scale in every panel    •    White indicates overlap",size=12)
    head=["DFXM log Z-sum","Saved transform¹","Pitch corrected","Image refinement","Refined PCT"]
    for j,title in enumerate(head):
        fig.text(.142+.184*j,.865,title,size=12,weight="bold",ha="center")
    which=[8,21,30,45]
    with h5py.File(run/"registered.h5") as f:
        for i,k in enumerate(which):
            y=.69-i*.174
            fig.text(.026,y+.08,f"Layer {k}",rotation=90,weight="bold",ha="center",va="center")
            signal=np.clip(f["log_zsum"][k-1]/7,0,1)
            for j,key in enumerate(["log_zsum","original_extended","fixed_pitch","image_refined","image_refined"]):
                a=fig.add_axes([.055+.184*j,y,.174,.161])
                vol=f[key][k-1]
                if j==0:
                    rgb=np.stack([signal*.16,signal*.84,signal],axis=-1)
                elif j==4:
                    grey=np.nan_to_num(np.clip((vol-29)/24,0,1))
                    rgb=np.stack([grey]*3,axis=-1)
                else:
                    b=proxy(vol)
                    rgb=np.stack([b,.75*signal+.25*b,signal],axis=-1)
                    rgb[~np.isfinite(vol)]=[.14,.17,.21]
                a.imshow(rgb,interpolation="nearest",extent=[0,230.34,298.53,0])
                a.axis("off")
                if i==0 and j==0:
                    a.plot([8,58],[285,285],color="white",lw=2.6)
                    a.text(8,274,"50 µm",color="white",size=9)
    fig.text(.046,.130,"Cyan   DFXM signal",weight="bold",color="#006589")
    fig.text(.236,.130,"Orange   PCT intensity 17.25–42",weight="bold",color=rust)
    fig.text(.522,.130,"Gray margin   Outside PCT",color=ink)
    fig.text(.76,.130,"Right column   PCT 29–53",color=ink)
    fig.text(.046,.091,"¹ Same MATLAB transform with the source depth extended into tomo3. The original cropped result is also saved separately.")
    fig.text(.046,.056,"The PCT window is a contrast proxy. Dark DFXM regions can have several causes. No phase labels were assigned.")
    with (run/"overlays.png").open("xb") as fp:
        fig.savefig(fp,format="png",dpi=140)
    plt.close(fig)

    fig,axes=plt.subplots(1,2,figsize=(13.6,5.8),gridspec_kw={"width_ratios":[1,1.55]})
    fig.subplots_adjust(left=.07,right=.974,top=.77,bottom=.23,wspace=.25)
    fig.text(.055,.91,"Rigid registration    /    Landmarks and reserved layers",size=20,weight="bold")
    a,b=axes
    colors=["#8292a6",teal,rust]
    titles=["Saved","Pitch corrected","Image refined"]
    for i,(v,c,title) in enumerate(zip(summary["landmark_rms_um"],colors,titles)):
        a.bar(i,v,color=c,width=.65)
        a.text(i,v+.65,f"{v:.2f}",ha="center",weight="bold")
        b.plot(RESERVED,[t["metrics"][i][0] for t in summary["reserved"]],marker="o",
               lw=2,color=c,label=title)
    a.set(xticks=range(3),xticklabels=titles,ylim=(0,27),ylabel="RMS separation (µm)")
    a.tick_params(axis="x",labelsize=9)
    a.set_title("15 original landmark pairs",weight="bold",pad=12)
    b.set(xticks=RESERVED,ylim=(.15,.71),ylabel="Pearson correlation",xlabel="Native layer number")
    b.set_title("11 layers excluded from fitting",weight="bold",pad=12)
    b.legend(ncol=3,fontsize=9,frameon=False,loc="lower left")
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.2)
        ax.set_axisbelow(True)
    fig.text(.055,.054,"Landmarks were used for initialization. Correlation compares log Z-sum with a PCT contrast window and includes the sample outline.",size=10)
    with (run/"validation.png").open("xb") as fp:
        fig.savefig(fp,format="png",dpi=140)
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run=parser.parse_args().run.resolve(strict=True)
    if run.parent!=ROOT/"results/pct_registration":
        parser.error("Choose a local registration run")
    export(run)
