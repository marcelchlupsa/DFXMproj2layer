"""Evaluate frozen global 2C fits. Save per-layer masks, scores and threshold sensitivity."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from scipy.ndimage import binary_erosion, distance_transform_edt, gaussian_filter, map_coordinates

sys.path.insert(0,str(Path(__file__).resolve().parent))
from fit_pct_contrast import PARENT, RUN, LAYERS, digest, support, validate, inverse

CUTS = np.array([0,50,80,120,200,400])
LOW = np.array([12,17.25,25,32,36])
HIGH = np.arange(39,49)
DEFAULT = (0,1,3)


def masks(raw, pct, choice):
    i,j,k = choice
    return raw > CUTS[i], (pct > LOW[j]) & (pct < HIGH[k])


def sweep(raw, pct, common):
    a = raw[common]
    b = pct[common]
    # Counts use strict lower and upper limits, including values exactly at a cut.
    def count(values):
        order = np.sort(values)
        return (np.searchsorted(order,HIGH,side="left")[None,:] -
                np.searchsorted(order,LOW,side="right")[:,None])
    area = count(b)
    return np.array([2*count(b[a>cut]) / np.maximum(1,area+(a>cut).sum()) for cut in CUTS])


def boundary(a,b,common,spacing):
    def edge(m):
        return (m & ~binary_erosion(m)) & binary_erosion(common)
    x,y = edge(a),edge(b)
    if not x.any() or not y.any():
        raise ValueError("Empty edge")
    return .5*(distance_transform_edt(~x,sampling=spacing)[y].mean() +
               distance_transform_edt(~y,sampling=spacing)[x].mean())


def internal(a,b,core,spacing):
    # Band-pass both channels inside a fixed common mask to suppress the outline.
    def filt(v):
        def smooth(width):
            sigma = width/np.asarray(spacing)
            return gaussian_filter(np.where(core,v,0.),sigma)/np.maximum(
                gaussian_filter(core.astype(float),sigma),1e-8)
        return (smooth(1.)-smooth(6.))[core]
    return np.corrcoef(filt(a),filt(-np.clip(b,33,53)))[0,1]


def reslice(tomo, points, mat):
    m,t = inverse(mat)
    q = points @ m + t + [-1,-1,348]
    return map_coordinates(tomo,np.moveaxis(q[...,[1,0,2]],-1,0),
                           order=1,cval=np.nan,prefilter=False)


def main():
    parent = validate()
    record = json.loads((RUN/"fit.json").read_text())
    if record["parent_checks_sha256"] != parent:
        raise ValueError("Changed parent")
    mats = record["transforms"]
    for key in ("affine","wider"):
        extra = json.loads((RUN/(key+".json")).read_text())
        if extra["fit_sha256"] != digest(RUN/"fit.json"):
            raise ValueError("Changed seed")
        mats[key] = extra["matrix"]
    train = np.array(record["train"])-1
    reserved = np.array(record["reserved"])-1
    groups = {"train":train,"reserved_mid":reserved[(reserved>=16)&(reserved<36)],
              "reserved_high":reserved[reserved>=36],"reserved_early":reserved[reserved<16],
              "flagged":np.array(record["flagged"])-1}
    d = np.load(PARENT/"points.npz")
    spacing = np.array([d["dy"],d["dx"]])
    tomo = np.load(PARENT/"tomo3.npy",mmap_mode="r")
    raw = np.load(PARENT/"zsum.npy",mmap_mode="r")[549:750,199:700].transpose(2,0,1)
    with h5py.File(PARENT/"registered.h5","r") as f:
        z = f["log_zsum"][:]
        xx,yy = np.meshgrid(f["isotropic_x"][:],f["isotropic_y"][:])
        zs = f["isotropic_z"][:]
        volumes = dict(pitch=f["fixed_pitch"][:],image=f["image_refined"][:])
    for key in list(mats)[2:]:
        mat = np.array(mats[key])
        volumes[key] = np.stack([reslice(tomo,np.stack((xx,yy,np.full_like(xx,k)),-1),mat)
                                 for k in zs])
    common = np.logical_and.reduce([np.isfinite(b) for b in volumes.values()])
    core = support(z,*spacing[::-1]) & np.logical_and.reduce(
        [(b>25)&(b<60) for b in volumes.values()])
    result = dict(columns=["default_dice","tuned_dice","boundary_um","internal_r",
                          "minus_3","plus_3"],groups={k:(v+1).tolist() for k,v in groups.items()},
                  core=core.sum((1,2)).tolist(),common=common.sum((1,2)).tolist(),
                  grid=[CUTS.tolist(),LOW.tolist(),HIGH.tolist()],
                  sha256={k:digest(RUN/k) for k in ["fit.json","affine.json","wider.json"]},
                  code=digest(Path(__file__)),candidates={})
    grids = {}
    for key,b in volumes.items():
        mat = np.asarray(mats[key])
        errors = np.linalg.norm(d["right"]@mat[:3,:3]+mat[3,:3]-d["left"],axis=1)*d["dx"]
        grid = np.stack([sweep(a,v,c) for a,v,c in zip(raw,b,common)])
        grids[key] = grid
        select = grid[train].mean(0)
        choice = np.unravel_index(select.argmax(),select.shape)
        params = [float(t[i]) for t,i in zip((CUTS,LOW,HIGH),choice)]
        rows = []
        for i in range(48):
            a,v = masks(raw[i],b[i],choice)
            offsets = [internal(z[i],b[j],core[i] & (b[j]>25) & (b[j]<60),spacing)
                       if 0<=j<48 else None for j in (i-3,i+3)]
            rows.append([grid[i][DEFAULT],grid[i][choice],boundary(a,v,common[i],spacing),
                         internal(z[i],b[i],core[i],spacing),*offsets])
        values = np.asarray(rows,dtype=float)
        means = {k:np.nanmean(values[idx,:4],0).tolist() for k,idx in groups.items()}
        result["candidates"][key] = dict(thresholds=params,landmark_rms=float(np.mean(errors**2)**.5),
                                        layers=rows,means=means)
        print(key,params,round(np.mean(errors**2)**.5,2),
              {k:np.round(v,3).tolist() for k,v in means.items()},flush=True)
    with h5py.File(RUN/"contrast.h5","x") as h:
        h.attrs.update(schema="contrast-2C-v1",axis_order="layer,row,column",
                       coordinates="Same as v1/registered.h5, native DFXM crop",
                       parent_checks=parent, calibration="diagnostic only")
        h["core"] = core
        h["common"] = common
        h["log_zsum"] = z
        for key,b in volumes.items():
            ds = h.create_dataset(key,data=b,chunks=(1,201,501),compression="lzf")
            ds.attrs["T"] = mats[key]
            ds.attrs["thresholds"] = result["candidates"][key]["thresholds"]
            h["dice/"+key] = grids[key]
    result["sha256"]["contrast.h5"] = digest(RUN/"contrast.h5")
    with (RUN/"scores.json").open("x") as fp:
        json.dump(result,fp,indent=2,allow_nan=False)


if __name__ == "__main__":
    main()
