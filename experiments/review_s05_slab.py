"""Close 3B with the paired-profile controls, separately from the new grain geometry."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from build_grain_cube import RUNS, SRC, digest
from dfxmproj2layer.sheets import sheet_grid


def checked(path):
    digest(path)
    return json.loads(path.read_text())


def review():
    p3,p2,p1 = (RUNS/n for n in ("3b3-v1","3b2-v1","3a-1x1-v1"))
    h3,h2,h1 = (d/"summary.json" for d in (p3,p2,p1))
    m3,m2,m1 = map(checked,(h3,h2,h1))
    files = {h2:m3["parent_sha256"],h1:m2["parent_sha256"],
             p3/"sheets.h5":m3["sheets_sha256"],p2/"projection.h5":m2["projection_sha256"],
             p1/"profiles.npz":m1["outputs"]["profiles.npz"],
             SRC/"sheets.py":m3["code_sha256"]["sheets.py"],
             SRC/"interface.py":m3["code_sha256"]["interface.py"]}
    if any(digest(p)!=sha for p,sha in files.items()):
        raise ValueError("Changed synthetic products or geometry code")
    result = dict(schema="slab-review-1",created=datetime.now(timezone.utc).isoformat(),
                  script=digest(Path(__file__).resolve()),parent=digest(h3),
                  inputs={p.parent.name+"/"+p.name:v for p,v in files.items()})
    arrays = {}
    beta = m3["beta_deg"]
    with h5py.File(p3/"sheets.h5","r") as f, h5py.File(p2/"projection.h5","r") as p, np.load(p1/"profiles.npz") as ref:
        u,phases = f["u_um"][:],f["phase"][:]
        mix = f["pitch_5/height/example"]
        errors = []
        for k,source in [("close","blend_mixtures"),("resolved","resolved_mixtures")]:
            signal = p[f"g0/r1/{k}/intensity"][:]
            errors.append(float(abs(signal[10:51]/100-ref[source]).max()))
            np.testing.assert_allclose(signal,p[f"g1/r1/{k}/intensity"][:],atol=1e-11,rtol=0)
        result["max_3a_difference"] = max(errors)
        if max(errors)>1e-12:
            raise ValueError("3A ramp disagrees")
        np.testing.assert_allclose(mix["continuous"][:],p["g0/r1/close/intensity"][:],atol=1e-11,rtol=0)
        # Test slopes in the (t,U) plane, v=0, with H=t sin(beta).
        # The denominator is the sampled total on each ray, never the known total.
        slopes = np.array([-.3,-.2,-.1,0.,.1,.2,.3])
        pitches = np.array([10.,5.,2.5,1.,.5,.25,.125])
        mae = np.empty((len(pitches),len(slopes),len(phases)))
        replay = 0.
        for i,pitch in enumerate(pitches):
            grid = sheet_grid([0.],100.,beta,pitch,phases,m3["fwhm_um"])
            for j,s in enumerate(slopes):
                truth = np.clip(.5+u/(100*abs(s)),0,1) if s else (u>=0).astype(float)
                obs = grid.measure(u,0.,s/np.sin(np.deg2rad(beta)))
                lengths = grid.integrate(obs)[:,0]
                if s in (.2,-.2,0.):
                    name = {.2:"height",-.2:"mirror",0.:"flat"}[s]
                    old = f[f"pitch_{pitch:g}/{name}/estimate_um"][:,1]
                    replay = max(replay,float(abs(lengths-old).max()))
                share = lengths[...,1]/lengths.sum(-1)
                mae[i,j] = np.mean(abs(share-truth),axis=1)
        np.testing.assert_allclose(mae[:,3],0.,atol=1e-13,rtol=0)
        np.testing.assert_allclose(mae,mae[:,::-1,(-np.arange(len(phases)))%len(phases)],atol=1e-12,rtol=0)
        if replay>1e-10 or mae[-1].max()>1e-6:
            raise ValueError("Unexpected projection or dense sampling error")
        result.update(beta_deg=beta,max_sheet_replay_um=replay,
                      worst_dense_mae=float(mae[-1].max()),max_5um_mae=float(mae[1].max()))
        i = int(np.flatnonzero(u==-9.)[0])
        angular = np.vstack([mix["continuous"][i],mix["estimate"][:,i]])
        motor = f["phi_mu_deg"][:]
        arrays.update(pitches=pitches,slopes=slopes,phases=phases,mae=mae,
                      mu=motor[1].mean(axis=0),intensity=angular.reshape(3,*motor.shape[1:]).sum(1),
                      v=f["v_um"][:],heights=f["pitch_5/height_um"][0],u=u[i],
                      beta_deg=beta,b=m3["planes"]["height"]["b"],fwhm=m3["fwhm_um"])
    return result,arrays


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    out=parser.parse_args().run.resolve(strict=True)
    if out.parent!=RUNS or (out/"slab.json").exists() or (out/"slab.npz").exists():
        parser.error("Use a synthetic run with no existing review")
    review_data,panels=review()
    with (out/"slab.npz").open("xb") as fp:
        np.savez_compressed(fp,**panels)
    review_data["sha256"]=digest(out/"slab.npz")
    with (out/"slab.json").open("x") as fp:
        json.dump(review_data,fp,indent=2,allow_nan=False)
    print("Worst dense share MAE",review_data["worst_dense_mae"])
