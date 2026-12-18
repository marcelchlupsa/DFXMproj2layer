"""Compare preserved MATLAB landmarks, fixed pitch and a local rigid image fit."""
import argparse
import json
from pathlib import Path
import sys
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from dfxmproj2layer.registration import affine, centers, pull_xyz, rigid_fit

RESERVED = np.array([4,8,12,16,21,25,30,35,40,45,48])
# Native 48-section data, mapped to the saved isotropic DFXM volume centers.
XS, YS, ZS = centers(501,501), centers(201,649), centers(48,522)
PAD = 140  # include tomo3 planes preceding the saved crop for low DFXM layers


def grid(layers, sx=1, sy=1):
    z,y,x = np.meshgrid(ZS[np.asarray(layers)-1],YS[::sy],XS[::sx],indexing="ij")
    return np.stack([x,y,z],axis=-1)


def sample(volume, xyz, transform, stride=1):
    q = pull_xyz(xyz,transform)-1
    q[...,2] += PAD
    return map_coordinates(volume,np.moveaxis(q[...,[1,0,2]],-1,0)/stride,
                           order=1,mode="constant",cval=0.)


def read(run):
    d = np.load(run/"points.npz")
    raw = np.load(run/"zsum.npy",mmap_mode="r")
    z = np.log(1+raw[549:750,199:700,:]).transpose(2,0,1).copy()
    tomo = np.load(run/"tomo3.npy",mmap_mode="r")[:,:,349-PAD:349+420]
    return d,z,tomo


def proxy(tomo):
    return ((tomo>17.25)&(tomo<42)).astype("f")


def local_fit(seed, scale, z, tomo, layers, dx):
    """Small rigid adjustment about the fixed DFXM center, in µm and degrees."""
    anchor = np.array([251.,325.,261.5])
    def update(q):
        rot = Rotation.from_rotvec(np.deg2rad(q[:3])).as_matrix().T
        return affine(seed[:3,:3]@rot,(seed[3,:3]-anchor)@rot+anchor+q[3:]/dx)

    q = np.zeros(6)
    history = []
    # Average PCT voxels in a coarse grid before interpolating. No cubic DFXM repeats.
    mask = proxy(tomo)
    coarse = mask[:450,:450,:560].reshape(225,2,225,2,280,2).mean((1,3,5))
    del mask
    for blur, sx, sy in [(6.,9,3),(2.5,6,2),(1.2,4,1)]:
        points = grid(layers,sx,sy).reshape(-1,3)
        target = gaussian_filter(z[layers-1],(0,blur/1.48521,blur/dx))[:,::sy,::sx]
        target = target.ravel().astype(float)
        target -= target.mean()
        target /= np.linalg.norm(target)
        v = np.ascontiguousarray(gaussian_filter(coarse,blur/(2*scale*dx)))
        grads = np.gradient(v)
        def coords(q):
            m = update(q)
            mat = m[:3,:3].T / scale**2
            return mat[:,[1,0,2]]/2, ((-m[3,:3]@mat)[[1,0,2]]+[-1.5,-1.5,PAD-1.5])/2
        def cost(q):
            mat,t = coords(q)
            pos = (points@mat+t).T
            def interp(a):
                return map_coordinates(a,pos,order=1,mode="constant",cval=0.,output=np.float64)
            pred = interp(v)
            pred -= pred.mean()
            norm = np.linalg.norm(pred)
            pred /= norm
            corr = pred @ target
            grad = np.column_stack([interp(g) for g in grads])
            grad *= ((pred*corr-target)/norm)[:,None]
            dm,dt = points.T@grad,grad.sum(0)
            jac = []
            for delta in np.eye(6)*1e-5:
                m1,t1 = coords(q+delta)
                jac.append((np.sum(dm*(m1-mat))+dt@(t1-t))/1e-5)
            return -corr,np.array(jac)
        r = minimize(cost,q,jac=True,method="L-BFGS-B",bounds=[(-6,6)]*3+[(-15,15)]*3,
                     options=dict(maxiter=45,ftol=1e-8,gtol=1e-6))
        q = r.x
        history.append(dict(blur_um=blur,adjustment=q.tolist(),training_correlation=-r.fun,
                            status=str(r.message),iterations=r.nit))
        print(history[-1],flush=True)
    return update(q),history


def correlate(a,b):
    return np.corrcoef(a.ravel(),b.ravel())[0,1]


def run_analysis(run):
    d,z,tomo = read(run)
    x,y,sig,dx = d["right"],d["left"],d["sig"],float(d["dx"])
    scale = float(d["dxP"])/dx
    baseline = affine(d["R"],d["t"])
    corrected = affine(*rigid_fit(x,y,sig,scale,d["R"]))
    picks = np.floor((y[:,2]-.5)*48/522).astype(int)+1
    assert not np.intersect1d(picks,RESERVED).size
    train = np.setdiff1d(np.arange(1,49), RESERVED)
    refined,history = local_fit(corrected,scale,z,tomo,train,dx)
    transforms = [baseline,corrected,refined]
    # Cross-validation uses independent initialization for every withheld landmark.
    loo = []
    for ratio in (1.,scale):
        errors = []
        for i in range(len(x)):
            keep = np.arange(len(x))!=i
            m,t = rigid_fit(x[keep],y[keep],sig,ratio)
            errors.append(np.linalg.norm(x[i]@m+t-y[i])*dx)
        loo.append(errors)
    distances = np.stack([np.linalg.norm(x@m[:3,:3]+m[3,:3]-y,axis=1)*dx for m in transforms])
    # The image fit uses the seed, so assess it on the reserved layers instead.
    per_layer = []
    for k in RESERVED:
        points = grid([k])[0]
        target = z[k-1]
        volumes = [sample(tomo,points,m) for m in transforms]
        core = gaussian_filter((target>0).astype(float),(8,26))>.30
        for v in volumes:
            core &= (v>25)&(v<52)
        measures = []
        for v in volumes:
            b = proxy(v)
            measured = target>0
            dice = 2*(measured*b).sum(dtype=float)/(measured.sum()+b.sum())
            measures.append([correlate(target,b),dice,correlate(target[core],-v[core])])
        per_layer.append(dict(layer=int(k),core=int(core.sum()),metrics=measures))
    metric = np.array([w["metrics"] for w in per_layer])
    summary = dict(order=["saved","fixed_pitch","image_refined"],
                   matrix_convention="[x y z 1] pct crop @ T = [x y z 1] DFXM in MATLAB centers",
                   pitch_um=[dx,float(d["dxP"])], transforms=np.array(transforms).tolist(),
                   landmark_rms_um=np.sqrt(np.mean(distances**2,axis=1)).tolist(),
                   landmark_median_um=np.median(distances,axis=1).tolist(),
                   leave_one_out_rms_um=np.sqrt(np.mean(np.square(loo),axis=1)).tolist(),
                   metrics=["correlation_log_vs_window","dice_signal_vs_window","interior_correlation_log_vs_minus_pct"],
                   held_out_mean=metric.mean(0).tolist(),
                   wins_vs_pitch=(metric[:,2,:]>metric[:,1,:]).sum(0).tolist(),
                   reserved=per_layer,training=history)
    np.savetxt(run/"landmarks.csv",np.c_[d["ids"],x,y,distances.T,np.array(loo).T],delimiter=",",
               header="id,pct_x,pct_y,pct_z,dfxm_x,dfxm_y,dfxm_z,saved_um,scaled_um,image_um,loo_saved_um,loo_scaled_um",comments="")
    with (run/"registration.json").open("x") as fp:
        json.dump(summary,fp,indent=2,allow_nan=False)
    print({k:v for k,v in summary.items() if k not in ["reserved","training","transforms"]})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run = parser.parse_args().run.resolve(strict=True)
    if run.parent != ROOT/"results/pct_registration" or (run/"landmarks.csv").exists() or (run/"registration.json").exists():
        parser.error("Use a fresh replay under results/pct_registration")
    run_analysis(run)
