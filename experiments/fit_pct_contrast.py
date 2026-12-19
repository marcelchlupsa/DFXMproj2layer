"""Stage 2C. Fit internal contrast on clean training layers of the local 2B run."""
from pathlib import Path
import json
import hashlib
import sys

import h5py
import numpy as np
import scipy
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from dfxmproj2layer.registration import affine

PARENT = ROOT / "results/pct_registration/v1"
RUN = PARENT.parent / "contrast-v1"
ANCHOR = np.array([251., 325., 261.5])
LAYERS = np.arange(1, 49)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def validate():
    if RUN.resolve() != RUN or PARENT.resolve() != PARENT:
        raise RuntimeError("Linked run path")
    checks = json.loads((PARENT / "checks.json").read_text())["sha256"]
    hashes = json.loads((PARENT / "arrays.json").read_text())
    for name in ("registered.h5", "points.npz", "arrays.json"):
        path = PARENT / name
        if path.resolve() != path or digest(path) != next(v for k,v in checks.items()
                                                        if Path(k).name == name):
            raise ValueError(name)
    for name in ("tomo3", "zsum"):
        path = PARENT / (name + ".npy")
        if path.resolve() != path:
            raise ValueError(name)
        arr = np.load(path, mmap_mode="r")
        h = hashlib.sha256()
        for i in range(0, arr.shape[2], 16):
            h.update(arr[:,:,i:i+16].tobytes(order="F"))
        if h.hexdigest() != hashes[name]:
            raise ValueError(name)
    return digest(PARENT / "checks.json")


def split(raw, reserved):
    excess = np.count_nonzero(raw, axis=(0,1)) - np.count_nonzero(
        raw[549:750,199:700], axis=(0,1))
    flagged = LAYERS[excess > 650]
    train = np.setdiff1d(LAYERS[16:], np.union1d(reserved, flagged))
    return excess, flagged, train


def change(seed, q, dx):
    # Rotate around DFXM center, optionally perturb the three output axis scales.
    rot = Rotation.from_rotvec(np.deg2rad(q[:3])).as_matrix().T
    if len(q) >= 9:
        axes = np.diag(1 + q[6:9]/100)
        if len(q) == 12:
            axes[1,0], axes[2,0], axes[2,1] = q[9:]/100
        rot = rot @ axes
    return affine(seed[:3,:3] @ rot, (seed[3,:3]-ANCHOR) @ rot + ANCHOR + q[3:6]/dx)


def inverse(t):
    m = np.linalg.inv(t[:3,:3])
    return m, -t[3,:3] @ m


def support(z, dx, dy):
    return gaussian_filter((z > 0).astype(float), (0,9/dy,9/dx)) > .30


def fit(f, tomo, train, seed, affine_test=False, wider=False):
    dx,dy,_ = f.attrs["pitch_xyz_um"]
    z = f["log_zsum"][train-1]
    roi = support(z, dx, dy)
    # Full source depth 181:780. Reduce 2x in XYZ, preserving voxel centers.
    block = tomo[:450,:450,180:780]
    contrast = np.clip((48-block)/10,0,1) * np.clip((block-25)/10,0,1)
    coarse = contrast.reshape(225,2,225,2,300,2).mean((1,3,5))
    del contrast
    history = []

    def solve(q, blur, sx, sy):
        sub = roi[:,::sy,::sx]
        k,i,j = np.nonzero(sub)
        points = np.column_stack((f["isotropic_x"][:][j*sx], f["isotropic_y"][:][i*sy],
                                  f["isotropic_z"][:][train[k]-1]))
        target = gaussian_filter(z,(0,blur/dy,blur/dx))[:,::sy,::sx][sub].astype(float)
        counts = np.bincount(k)
        def center(a):
            return a - (np.bincount(k,weights=a)/counts)[k]
        target = center(target)
        target /= np.linalg.norm(target)
        v = gaussian_filter(coarse,blur/(2*f.attrs["pct_pitch_um"]))
        grads = np.gradient(v)

        def coords(q):
            m,t = inverse(change(seed,q,dx))
            return m[:,[1,0,2]]/2, (t[[1,0,2]]+[-1.5,-1.5,349-180-1.5])/2

        def loss(q):
            m,t = coords(q)
            pos = (points @ m+t).T
            def interp(a):
                return map_coordinates(a,pos,order=1,output=np.float64,prefilter=False)
            pred = center(interp(v))
            norm = np.linalg.norm(pred)
            pred /= norm
            corr = pred @ target
            grad = np.column_stack([interp(g) for g in grads])
            grad *= ((corr*pred-target)/norm)[:,None]
            dm,dt = points.T @ grad,grad.sum(0)
            jac = []
            for delta in np.eye(len(q))*1e-5:
                m1,t1 = coords(q+delta)
                jac.append((np.sum(dm*(m1-m))+dt@(t1-t))/1e-5)
            return -corr, np.array(jac)

        bounds = [(-8,8)]*3 + [(-18,18)]*3 + [(-15,15)]*min(3,len(q)-6)
        if len(q) == 12:
            bounds += [(-20,20)]*3
            if wider:
                bounds[:3] = [(-18,18)]*3
                bounds[9:] = [(-40,40)]*3
        res = minimize(loss,q,jac=True,method="L-BFGS-B",bounds=bounds,
                       options=dict(maxiter=80,maxls=35,ftol=1e-8))
        record = dict(blur_um=blur, start=q.tolist(), solution=res.x.tolist(),
                      objective_correlation=-res.fun, status=str(res.message), iterations=res.nit)
        history.append(record)
        print(blur,res.message,round(-res.fun,4),res.x.round(3),flush=True)
        return res.x

    schedule = [(5.,9,3),(2.5,6,2),(1.,4,1)]
    if affine_test:
        trials = []
        for start in (np.zeros(12), np.array([0.,0,0,-3,2,0,0,0,0,0,-10,8])):
            q = start
            for level in schedule:
                q = solve(q,*level)
            trials.append((history[-1]["objective_correlation"],q))
        best = max(trials,key=lambda pair:pair[0])[1]
        return change(seed,best,dx),history
    q = np.zeros(6)
    for level in schedule:
        q = solve(q,*level)
    rigid = change(seed,q,dx)
    q = np.r_[q, np.zeros(3)]
    for level in schedule:
        q = solve(q,*level)
    return rigid, change(seed,q,dx), history


def main():
    parent_hash = validate()
    RUN.mkdir()
    with h5py.File(PARENT / "registered.h5","r") as f:
        reserved = f["reserved_layers_one_based"][:]
        raw = np.load(PARENT / "zsum.npy", mmap_mode="r")
        excess,flagged,train = split(raw,reserved)
        print("Flagged",flagged,"training",train,flush=True)
        tomo = np.load(PARENT / "tomo3.npy",mmap_mode="r")
        seed = f["image_refined"].attrs["T"]
        rigid,scaled,history = fit(f,tomo,train,seed)
        ts = dict(pitch=f["fixed_pitch"].attrs["T"].tolist(), image=seed.tolist(),
                  rigid=rigid.tolist(), scale_test=scaled.tolist())
    record = dict(parent_checks_sha256=parent_hash, fit_sha256=digest(Path(__file__)),
                  versions=[sys.version,np.__version__,scipy.__version__,h5py.__version__],
                  outside=excess.tolist(), flagged=flagged.tolist(), train=train.tolist(),
                  reserved=reserved.tolist(),transforms=ts, history=history)
    with (RUN / "fit.json").open("x") as fp:
        json.dump(record,fp,indent=2,allow_nan=False)


def followup(wider):
    parent_hash = validate()
    record = json.loads((RUN / "fit.json").read_text())
    if record["parent_checks_sha256"] != parent_hash:
        raise ValueError("Parent run changed")
    with h5py.File(PARENT / "registered.h5","r") as f:
        tomo = np.load(PARENT / "tomo3.npy", mmap_mode="r")
        seed = f["image_refined"].attrs["T"]
        mat,history = fit(f,tomo,np.asarray(record["train"]),seed,True,wider)
    with (RUN / ("wider.json" if wider else "affine.json")).open("x") as fp:
        json.dump(dict(fit_sha256=digest(RUN / "fit.json"), code=digest(Path(__file__)),
                       matrix=mat.tolist(),history=history),fp,indent=2,allow_nan=False)


if __name__ == "__main__":
    if sys.argv[1:] in (["--affine"], ["--wider"]):
        followup(sys.argv[1] == "--wider")
    elif len(sys.argv) == 1:
        main()
    else:
        raise SystemExit("Use --affine or --wider for the depth sensitivity tests")
