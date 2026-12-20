"""Compare fixed DFXM coordinate hypotheses with PCT and TF57. No input writes."""
import argparse
import csv
from datetime import datetime,timezone
import json
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np
import scipy
from scipy import sparse
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import linear_sum_assignment, minimize
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from fit_pct_contrast import ROOT, PARENT, RUN, ANCHOR, validate, digest, support, change, inverse
from score_pct_contrast import internal, reslice
from dfxmproj2layer.stack_geometry import grid, physical, excess, control_shifts, residual

LEG = ROOT/"data/legacy-stage-0b4"
TF = LEG/"tf57_match"
N = np.arange(48)


def read(path):
    return json.loads(path.read_text())


def save(path,obj):
    with path.open("x") as fp:
        json.dump(obj,fp,indent=2,default=lambda a:np.asarray(a).tolist(),allow_nan=False)


def table(path,rows):
    with path.open("x",newline="") as fp:
        writer = csv.DictWriter(fp,list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def verify():
    archive = ROOT/".dfxm/stage-0b4/run-v1/numerical-originals.sha256"
    expected = {k:v for v,k in (s.split(maxsplit=1) for s in archive.read_text().splitlines() if s)}
    files = [TF/k for k in ("full/metrics.json","full/layers.csv","full/comparison.h5",
             "full/layer_volume.h5","inventory.csv","motors.npz")]+[LEG/"tf57/scan08.npz"]
    files += [TF/f"layers/L{i:02d}.npz" for i in N]+[TF/f"correlation/{i:02d}.npy" for i in N]
    for path in files:
        if path.resolve()!=path or digest(path)!=expected[path.relative_to(LEG).as_posix()]:
            raise ValueError(path.name)
    if validate()!=read(RUN/"fit.json")["parent_checks_sha256"]:
        raise ValueError("2B changed")
    for k in ("wider","affine"):
        if read(RUN/(k+".json"))["fit_sha256"]!=digest(RUN/"fit.json"):
            raise ValueError(k)
    if digest(RUN/"contrast.h5")!=read(RUN/"verification.json")["sha256"]["contrast.h5"]:
        raise ValueError("2C changed")
    files += [archive, PARENT/"checks.json",PARENT/"arrays.json",PARENT/"provenance.json",
              RUN/"fit.json",RUN/"wider.json",RUN/"affine.json",RUN/"verification.json",
              HERE/"fit_pct_contrast.py",HERE/"score_pct_contrast.py",Path(__file__).resolve(),
              ROOT/"src/dfxmproj2layer/stack_geometry.py",ROOT/"src/dfxmproj2layer/registration.py"]
    return {str(k.relative_to(ROOT)):digest(k) for k in files}


def acquisition(out):
    with (TF/"inventory.csv").open() as f:
        inv = list(csv.DictReader(f))
    with (TF/"full/layers.csv").open() as f:
        order = list(csv.DictReader(f))
    rows = [next(r for r in inv if r["folder"]==l["folder"] and int(r["frames"])==1320)
            for l in order]
    with np.load(TF/"motors.npz") as m:
        for i,r in enumerate(rows+[inv[0]]):
            phi,mu = m[r["folder"]]
            r.update(index0=i if i<48 else "TF57",section1=i+1 if i<48 else "",
                     phi_median=np.median(phi),mu_median=np.median(mu),
                     phi_sweep_range_max=np.ptp(phi,axis=1).max())
            np.testing.assert_allclose([phi.min(),phi.max(),mu.min(),mu.max()],
                [float(r[k]) for k in ("phi_start","phi_end","mu_start","mu_end")],atol=1e-10)
    table(out/"motors.csv",rows+[inv[0]])
    def values(k):
        return np.array([float(r[k]) for r in rows])
    z = values("samz")*1000
    np.testing.assert_allclose(z,[float(r["samz_um"]) for r in order])
    assert np.all(np.diff(z)>0)
    stats = {}
    for k in list(inv[0])[6:-5]:
        a = values(k)
        slope,base = np.polyfit(z,a,1)
        noise = a-(base+slope*z)
        stats[k] = dict(first=a[0],last=a[-1],delta=a[-1]-a[0],span=np.ptp(a),
                        unique=len(np.unique(a)),step=[np.diff(a).min(),np.diff(a).max()],
                        slope_per_um=slope,max_residual=abs(noise).max(),rms=np.std(noise))
    times = np.array([datetime.fromisoformat(r["time"]).timestamp() for r in rows])
    stats["time_gaps_s"] = np.diff(times)
    save(out/"trajectory.json",stats)
    return z,values("samx")*1000,z-float(inv[0]["samz"])*1000,rows,inv[0]


def fit_rigids(zsum,xyz,shifts,seed,tomo,train,dx,dy):
    """Match 2C contrast on the same training sections, with one rigid pose per hypothesis."""
    z = zsum[train]
    roi = support(z,dx,dy)
    block = tomo[:450,:450,180:780]
    weight = np.clip((48-block)/10,0,1)*np.clip((block-25)/10,0,1)
    coarse = weight.reshape(225,2,225,2,300,2).mean((1,3,5))
    del weight
    q = {name:np.zeros(6) for name in shifts}
    history = []
    for blur,sx,sy in [(5.,9,3),(2.5,6,2),(1.,4,1)]:
        v = gaussian_filter(coarse,blur/1.30)
        grads = np.gradient(v)
        keep = roi[:,::sy,::sx]
        k,i,j = np.nonzero(keep)
        counts = np.bincount(k)
        def center(x):
            return x-(np.bincount(k,weights=x)/counts)[k]
        target = center(gaussian_filter(z,(0,blur/dy,blur/dx))[:,::sy,::sx][keep].astype(float))
        target /= np.linalg.norm(target)
        def coords(q0):
            m,t = inverse(change(seed,q0,dx))
            return m[:,[1,0,2]]/2,(t[[1,0,2]]+[-1.5,-1.5,167.5])/2
        def loss(q0):
            m,t = coords(q0)
            pos = (points@m+t).T
            def interp(a):
                return map_coordinates(a,pos,order=1,output=np.float64,prefilter=False)
            pred = center(interp(v))
            norm = np.linalg.norm(pred)
            pred /= norm
            corr = pred@target
            grad = np.column_stack([interp(g) for g in grads])*((corr*pred-target)/norm)[:,None]
            dm,dt = points.T@grad,grad.sum(0)
            jac = []
            for delta in np.eye(6)*1e-5:
                m1,t1 = coords(q0+delta)
                jac.append((np.sum(dm*(m1-m))+dt@(t1-t))/1e-5)
            return -corr,np.array(jac)
        for name,shift in shifts.items():
            points = xyz[train[k],i*sy,j*sx].copy()
            points[:,:2] += shift[train[k]]/dx
            result = minimize(loss,q[name],method="L-BFGS-B",jac=True,bounds=[(-20,20)]*6,
                              options=dict(maxiter=100,maxls=40,ftol=1e-8))
            q[name] = result.x
            history.append(dict(name=name,blur=blur,q=result.x,score=-result.fun,
                                status=str(result.message),iterations=result.nit))
            print(name,blur,round(-result.fun,4),result.message,flush=True)
    return {k:change(seed,v,dx) for k,v in q.items()},history


def prepare(out):
    hashes = verify()
    z,x,d,rows,proj = acquisition(out)
    tf = read(TF/"full/metrics.json")["model_params"]
    fit = read(RUN/"fit.json")
    mats = {k:np.asarray(v) for k,v in fit["transforms"].items()}
    for k in ("wider","affine"):
        mats[k] = np.asarray(read(RUN/(k+".json"))["matrix"])
    with h5py.File(PARENT/"registered.h5") as f:
        dx,dy,_ = f.attrs["pitch_xyz_um"]
        scale = f.attrs["pct_pitch_um"]/dx
        log = f["log_zsum"][:]
        iso = [f["isotropic_"+k][:] for k in "xyz"]
        mats["matlab"] = f["original_crop"].attrs["T"]
    with h5py.File(TF/"full/layer_volume.h5") as f:
        np.testing.assert_allclose(f["samz_um"][:],z)
        np.testing.assert_allclose(f.attrs["model_params"],tf["registered"])
        pitch = np.array([f.attrs["x_pitch_um"],f.attrs["native_layer_row_um"]])
        native = f["native"][:].reshape(48,-1)
    raw = np.load(PARENT/"zsum.npy",mmap_mode="r")
    summed = np.stack([raw[:,:,i].reshape(256,4,256,4).sum((1,3)) for i in N]).reshape(48,-1)
    corr = np.corrcoef(np.log1p(native),np.log1p(summed))[:48,48:]
    np.testing.assert_array_equal(linear_sum_assignment(-corr)[1],N)
    np.savetxt(out/"order.csv",corr,delimiter=",")
    old = (iso[2]-ANCHOR[2])*dx
    ratio = np.array([1,dy/(649/201*dx),np.polyfit(old,z,1)[0]])
    jac = mats["wider"][:3,:3]/scale
    common = physical(jac*ratio)
    tfshift = excess(tf["registered"],tf["geometry"],pitch)
    shifts = control_shifts(z,x,tfshift,common["slope"],old*ratio[2])
    basis = {k:physical(mats[k][:3,:3]/scale*ratio) for k in ("wider","affine","rigid","image","pitch")}
    pos = np.column_stack([np.full(48,251),np.full(48,325),iso[2],np.ones(48)])
    back = pos@np.linalg.inv(mats["wider"])
    refs = {k:((back@mats[k]-pos)[:,:3]*dx*ratio) for k in ("pitch","image","rigid")}
    info = dict(created=datetime.now(timezone.utc).isoformat(),hashes=hashes,
                base=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
                versions=[sys.version,np.__version__,scipy.__version__,h5py.__version__],
                pitch=pitch,dx=dx,dy=dy,scale=scale,ratio=ratio,tf=tf,mats=mats,
                basis=basis,refs=refs,old=old,z=z,d=d,tfshift=tfshift,shifts=shifts,
                residual={k:residual(jac*ratio,old*ratio[2],v) for k,v in shifts.items()},
                order_best=corr.argmax(1),order_diag=np.diag(corr),train=fit["train"],
                reserved=fit["reserved"],flagged=fit["flagged"])
    save(out/"coordinates.json",info)
    # Native physical coordinates centered on the same crop as the legacy isotropic grid.
    xyz = np.stack(np.meshgrid((np.arange(201)-100)*dy/dx,np.arange(501)-250,indexing="ij")[::-1],-1)
    grid3 = np.empty((*log.shape,3))
    grid3[...,:2] = xyz+ANCHOR[:2]
    grid3[...,2] = (z[:,None,None]-z.mean())/dx+ANCHOR[2]
    tomo = np.load(PARENT/"tomo3.npy",mmap_mode="r")
    fits,history = fit_rigids(log,grid3,shifts,mats["image"],tomo,np.array(fit["train"])-1,dx,dy)
    save(out/"rigid.json",dict(fits=fits,history=history))

if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    out = parser.parse_args().run.resolve()
    if out.parent!=RUN.parent or out.exists():
        parser.error("Use a fresh directory under results/pct_registration")
    out.mkdir()
    prepare(out)
