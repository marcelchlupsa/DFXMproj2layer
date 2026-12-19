"""Check the analytic mixing term against 3B.4 full angular first moments."""
from pathlib import Path
import argparse
import json
import sys
from importlib.metadata import version
from datetime import datetime, timezone

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from review_s05_budget import RUNS, digest, load_checked


def chord_share(u, v, t, s, c):
    """B occupies U >= s*t + c*v. Require a mixed transition for subtraction."""
    if s == 0 or t <= 0:
        raise ValueError("A sharp interface has no geometric mixing ramp")
    return np.clip(.5 + (u-c*v)/(t*abs(s)), 0., 1.)


def signal_share(f, ratio):
    return ratio*f/(1-f+ratio*f)


def derivative(values, x, axis):
    """Two-component angular difference in mrad/µm, preserving signs."""
    spacing = np.diff(x)
    if values.shape[axis] != len(x) or np.any(spacing <= 0):
        raise ValueError("Expected increasing coordinates on the difference axis")
    shape = [1]*values.ndim
    shape[axis] = len(spacing)
    return np.diff(values, axis=axis)*np.pi/180*1000/spacing.reshape(shape)


def peak(z):
    return float(np.linalg.norm(z, axis=-1).max())


def run(out):
    parent = RUNS/"3b4-v1"
    meta = load_checked(parent)
    header = RUNS/"3b3-v1/summary.json"
    if digest(header) != meta["parent_sha256"]:
        raise ValueError("Changed beam geometry")
    geometry = json.loads(header.read_text())
    report = dict(schema="s05-geometric-gradient-1", created=datetime.now(timezone.utc).isoformat(),
                  script=digest(Path(__file__).resolve()), parent=digest(parent/"summary.json"),
                  budget=meta["output_sha256"], geometry=meta["parent_sha256"],
                  python=sys.version, versions={k:version(k) for k in ("numpy","h5py")},
                  planes=geometry["planes"], beta_deg=geometry["beta_deg"], T_um=100.,
                  max_residual_mrad_um=dict(U=0.,v=0.), examples=[])
    arrays = {}
    with h5py.File(parent/"budget.h5","r") as f:
        u, v = f["u_um"][:], f["v_um"][:]
        ratios = f["ratios"][:]
        np.testing.assert_array_equal(u, np.arange(-15,15.25,.5))
        np.testing.assert_array_equal(v, [-5,0,5])
        np.testing.assert_array_equal(f["pitch_um"][1],5.)
        arrays.update(u=u,v=v,ratios=ratios,phases=f["phase"][:])
        for key in f["profiles"]:
            refs = f[f"results/{key}/references"][:]
            delta = refs[1]-refs[0]
            com = f[f"results/{key}/com"][:]
            np.testing.assert_allclose(refs,f["profiles/"+key][:] @ f["phi_mu_deg"][:].reshape(2,-1).T,
                                       atol=1e-12,rtol=0)
            for k,name in enumerate(f["plane"].asstr()[:]):
                plane=geometry["planes"][name]
                if plane["s"] == 0:
                    continue
                frac=chord_share(u,v[:,None],100.,plane["s"],plane["c"])
                np.testing.assert_allclose(frac,f["lengths_um"][k,0,:,:,1]/100.,atol=1e-12,rtol=0)
                for j,ratio in enumerate(ratios):
                    y=com[f["index"][j,k,0]]
                    w=signal_share(frac,ratio)
                    for direction,x,axis in [("v",v,0),("U",u,1)]:
                        raw=derivative(y,x,axis)
                        term=derivative(w[...,None]*delta,x,axis)
                        err=peak(raw-term)
                        report["max_residual_mrad_um"][direction]=max(report["max_residual_mrad_um"][direction],err)
                        if err > 1e-10:
                            raise ValueError("Unexpected fixed-template residual")
                    if key != "close" or name != "both":
                        continue
                    # Central row. The sheet estimate is deliberately applied to the
                    # continuous COM, so its failure quantifies weight mismatch.
                    lengths=f["lengths_um"][k,9:17,1]
                    proxy=signal_share(lengths[...,1]/lengths.sum(-1),ratio)
                    sparse=derivative(proxy[...,None]*delta,u,1)
                    equal=derivative(frac[1,:,None]*delta,u,0)
                    residual=raw[1]-sparse
                    report["examples"].append(dict(ratio=float(ratio),raw=peak(raw[1]),
                        exact=peak(raw[1]-term[1]),assume_equal=peak(raw[1]-equal),
                        sheet_proxy_peaks=[peak(row) for row in residual]))
                    arrays.update(refs=refs,truth=frac)
                    arrays[f"com{j}"]=y
                    arrays[f"raw{j}"]=raw[1]
                    arrays[f"term{j}"]=term[1]
                    arrays[f"equal{j}"]=raw[1]-equal
                    arrays[f"proxy{j}"]=residual
    out.mkdir()
    with (out/"gradients.npz").open("xb") as fp:
        np.savez_compressed(fp,**arrays)
    report["arrays"]=digest(out/"gradients.npz")
    with (out/"check.json").open("x") as fp:
        json.dump(report,fp,indent=2,allow_nan=False)
    print(report["max_residual_mrad_um"])
    for item in report["examples"]:
        print(item)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    out=parser.parse_args().output.resolve()
    if out.parent!=RUNS or out.exists():
        parser.error("Use a fresh directory under results/synthetic")
    run(out)
