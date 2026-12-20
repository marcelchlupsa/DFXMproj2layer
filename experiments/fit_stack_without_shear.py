"""Stage 2D.2, fixed DFXM geometry and PCT registration with output-axis scales."""
import argparse
import csv
from importlib.metadata import version
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stack_displacement import ANCHOR, N, PARENT, ROOT, RUN, change, digest, inverse, read, save, support, table
from score_pct_contrast import internal, reslice
from dfxmproj2layer.stack_geometry import grid

PARENT_2D = PARENT.parent/"stack-v1"
SCALE = 0.65
TILT_DEG = 3.5


def sheet_factors(theta_deg, beta_deg):
    """H=h+kD and D0=D-(H-h)cot(beta), with positive row along incident depth."""
    k = np.tan(np.deg2rad(theta_deg))
    ratio = 1/(1-k/np.tan(np.deg2rad(beta_deg)))
    return ratio, k*ratio


def target_points(xyz_um, shift_um, tilt_deg, beta_deg):
    points = np.asarray(xyz_um, dtype=float).copy()
    ratio, height_per_row = sheet_factors(tilt_deg, beta_deg)
    row = points[...,1].copy()
    points[...,1] *= ratio
    points[...,2] += row*height_per_row
    points[...,:2] += shift_um
    return points


def verify():
    parent = read(PARENT_2D/"scores.json")
    info = read(PARENT_2D/"coordinates.json")
    files = {ROOT/k:v for k,v in info["hashes"].items()}
    files.update({PARENT_2D/k:v for k,v in parent["files"].items()})
    files.update({PARENT_2D/"scores.json":digest(PARENT_2D/"scores.json"),
                  PARENT_2D/"motor_frame.json":digest(PARENT_2D/"motor_frame.json"),
                  Path(__file__).resolve():digest(Path(__file__))})
    for path, sha in files.items():
        if path.resolve()!=path or not path.is_relative_to(ROOT) or digest(path)!=sha:
            raise ValueError(path.name)
    # Same array digest convention as the parent replay. Recheck the source used here.
    tomo = np.load(PARENT/"tomo3.npy", mmap_mode="r")
    import hashlib
    result = hashlib.sha256()
    for i in range(0,tomo.shape[2],16):
        result.update(tomo[:,:,i:i+16].tobytes(order="F"))
    if result.hexdigest()!=read(PARENT/"arrays.json")["tomo3"]:
        raise ValueError("Changed tomo3")
    return info, tomo, {p.relative_to(ROOT).as_posix():h for p,h in files.items()}


def fit_models(log, xyz, z, models, seed, iso_um, pix, train, tomo, beta):
    dx,dy = pix
    region = log[train]
    roi = support(region,dx,dy)
    block = tomo[:450,:450,180:780]
    contrast = np.clip((48-block)/10,0,1)*np.clip((block-25)/10,0,1)
    coarse = contrast.reshape(225,2,225,2,300,2).mean((1,3,5))
    del contrast
    # Two deterministic starts. The second tests sensitivity to initial row tilt.
    q = {name:[np.zeros(9), np.array([10.,0.,0.,0.,0.,0.,0.,0.,0.])]
         for name in models}
    history = []
    bounds = [(-20.,20.)]*6+[(-15.,15.)]*3
    for blur,sx,sy in [(5.,9,3),(2.5,6,2),(1.,4,1)]:
        v = gaussian_filter(coarse,blur/(2*SCALE))
        grads = np.gradient(v)
        k,i,j = np.nonzero(roi[:,::sy,::sx])
        counts = np.bincount(k)
        def center(a):
            return a - (np.bincount(k,weights=a)/counts)[k]
        target = center(gaussian_filter(region,(0,blur/dy,blur/dx))[:,::sy,::sx][k,i,j])
        target /= np.linalg.norm(target)
        def coords(params):
            m,t = inverse(change(seed,params,iso_um))
            return m[:,[1,0,2]]/2,(t[[1,0,2]]+[-1.5,-1.5,167.5])/2
        def loss(params):
            m,t = coords(params)
            pos = (points@m+t).T
            def interp(a):
                return map_coordinates(a,pos,order=1,output=np.float64,prefilter=False)
            pred = center(interp(v))
            norm = np.linalg.norm(pred)
            pred /= norm
            score = pred@target
            grad = np.column_stack([interp(a) for a in grads])
            grad *= ((score*pred-target)/norm)[:,None]
            dm,dt = points.T@grad,grad.sum(0)
            perturbed = [coords(params+delta) for delta in np.eye(9)*1e-5]
            jac = [(np.sum(dm*(m1-m))+dt@(t1-t))/1e-5 for m1,t1 in perturbed]
            return -score,np.array(jac)
        for name,(shifts,tilt) in models.items():
            xyz_train = np.column_stack((xyz[i*sy,j*sx],z[train[k]]))
            points = target_points(xyz_train,shifts[train[k]],tilt,beta)/iso_um + ANCHOR
            for start in range(2):
                sol = minimize(loss,q[name][start],method="L-BFGS-B",jac=True,
                               bounds=bounds,options=dict(maxiter=120,maxls=40,ftol=1e-8))
                q[name][start] = sol.x
                history.append(dict(model=name,blur_um=blur,start=start,params=sol.x,
                                    score=-sol.fun,success=bool(sol.success),status=str(sol.message),
                                    iterations=sol.nit))
            print(name,blur,[round(r["score"],5) for r in history[-2:]],flush=True)
    best = {name:max((r for r in history if r["model"]==name and r["blur_um"]==1.),
                     key=lambda r:r["score"]) for name in models}
    transforms = {name:change(seed,r["params"],iso_um) for name,r in best.items()}
    return transforms,best,history


def evaluate(out, info, models, transforms, tomo, log, xyz, z, beta):
    iso_um,dy = info["dx"],info["dy"]
    reserved = np.asarray(info["reserved"],dtype=int)-1
    with h5py.File(RUN/"contrast.h5","r") as f:
        core = f["core"][:].astype(bool)
        volumes = {"wider_affine":f["wider"][:]}
    with h5py.File(PARENT_2D/"diagnostics.h5","r") as f:
        for k in ("A","C","D"):
            volumes["rigid_"+k] = f[k][:]
    with np.load(PARENT/"points.npz") as marks:
        left,right = marks["left"],marks["right"]
    idx = grid(left,True)[:,2]
    picks_um = (left-ANCHOR)*iso_um*info["ratio"]
    picks_um[:,2] = np.interp(idx,N,z)
    errors = {}
    xyz_stack = np.empty((*xyz.shape[:2],3))
    xyz_stack[...,:2] = xyz
    for name,T in transforms.items():
        shifts,tilt = models[name]
        pred = np.empty_like(log)
        for k in N:
            xyz_stack[...,2] = z[k]
            native = target_points(xyz_stack,shifts[k],tilt,beta)
            pred[k] = reslice(tomo,native/iso_um+ANCHOR,T)
        volumes[name] = pred
        pick_shifts = np.stack([np.interp(idx,N,a) for a in shifts.T],axis=1)
        marks_target = target_points(picks_um,pick_shifts,tilt,beta)
        errors[name] = (right@T[:3,:3]+T[3,:3]-ANCHOR)*iso_um-marks_target
    common = core.copy()
    for img in volumes.values():
        common &= np.isfinite(img)
    rows = []
    for name,img in volumes.items():
        for k in N:
            rows.append(dict(model=name,section=k+1,pearson=internal(log[k],img[k],common[k],[dy,iso_um]),
                             coverage=np.isfinite(img[k]).mean(),pixels=common[k].sum(),
                             old_pixels=core[k].sum(),reserved=bool(k in reserved)))
    table(out/"sections.csv",rows)
    save(out/"landmark_errors_um.json",errors)
    with h5py.File(out/"reslices.h5","x") as f:
        f.attrs.update(axis_order="section,row,column on original DFXM sampling",schema="stage-2d2-v1")
        layers = np.asarray(info["reserved"],dtype=int)-1
        f["sections_one_based"] = layers+1
        f.create_dataset("common",data=common[layers],compression="lzf")
        f.create_dataset("log_zsum",data=log[layers],compression="lzf")
        for name,img in volumes.items():
            f.create_dataset(name,data=img[layers],compression="lzf")


def run(out):
    if out.parent!=PARENT.parent or out.exists():
        raise ValueError("Use a fresh results/pct_registration directory")
    info,tomo,parents = verify()
    dx,dy = info["dx"],info["dy"]
    z = np.asarray(info["z"])-np.mean(info["z"])
    with (PARENT_2D/"motors.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    beta_deg = float(rows[0]["obpitch"])
    np.testing.assert_equal([float(r["obpitch"]) for r in rows[:-1]],np.full(48,beta_deg))
    beta_tf = float(rows[-1]["obpitch"])
    shifts = {k:np.array(info["shifts"][k]) for k in ("A","Bx","revBy","C","D")}
    models = {k:(s,0.) for k,s in shifts.items()}
    models.update(tilt_pos=(shifts["Bx"],TILT_DEG),tilt_neg=(shifts["Bx"],-TILT_DEG))
    with h5py.File(PARENT/"registered.h5","r") as f:
        log = f["log_zsum"][:]
    row,col = np.indices(log.shape[1:])
    xy = np.stack(((col-250)*dx,(row-100)*dy),axis=-1)
    seed = np.array(info["mats"]["image"])
    out.mkdir()
    mat,best,history = fit_models(log,xy,z,models,seed,dx,(dx,dy),
                                  np.array(info["train"])-1,tomo,beta_deg)
    for key,T in mat.items():
        m = T[:3,:3]/info["scale"]
        np.testing.assert_allclose(m.T@m,np.diag((1+best[key]["params"][6:9]/100)**2),atol=1e-12)
    evaluate(out,info,models,mat,tomo,log,xy,z,beta_deg)
    # Difference between tilted and flat layer-to-projection transport of a fixed row.
    coupling = {}
    for angle in (TILT_DEG,-TILT_DEG):
        ratio,k_ratio = sheet_factors(angle,beta_deg)
        b = np.deg2rad(beta_tf)
        row_delta = (ratio-1)*np.sin(b)-k_ratio*np.cos(b)
        coupling[str(angle)] = dict(depth_scale=ratio,height_per_naive_row=k_ratio,
                                    projection_row_um_per_naive_row_um=row_delta)
    save(out/"fit.json",dict(parents=parents,python=sys.version,
         versions={k:version(k) for k in ("numpy","scipy","h5py","matplotlib")},
         head=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
         beta_layer_deg=beta_deg,beta_projection_deg=beta_tf,tilt_geometry=coupling,
         fits=mat,best=best,history=history,models=models,train=info["train"],
         reserved=info["reserved"],flagged=info["flagged"],
         outputs={p.name:digest(p) for p in out.iterdir()}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output.resolve())
