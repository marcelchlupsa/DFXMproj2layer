"""Recover the MATLAB landmark registration. Read only the three specified workspaces."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from dfxmproj2layer.registration import affine, rigid_fit


def extract(source, out):
    source = source.resolve(strict=True)
    files = ["preliminary_PCT_DFXM_reg.mat","preliminary_2x_zsum.mat","preliminary_segmentation.mat"]
    names = [["P2","Reg2","dfxm","pct","dx","dy","dz","dxP"],["zsum"],["tomo3"]]
    out.mkdir()
    hashes = {}
    for filename, keys in zip(files,names):
        path = (source/filename).resolve(strict=True)
        if path.parent != source:
            raise ValueError("Unexpected source path")
        data = loadmat(path,variable_names=keys,simplify_cells=True)
        if "P2" in data:
            p,r = data["P2"], data["Reg2"]
            np.savez(out/"points.npz", left=p["leftXYZ"],right=p["rightXYZ"],ids=p["ids"],
                     R=r["R"],t=r["translationXYZ"],registered=r["rightRegisteredXYZ"],
                     sig=r["sigmaXYZ"],rms=r["rmsError"],weights=r["pointWeights"],
                     dx=data["dx"],dy=data["dy"],dz=data["dz"],dxP=data["dxP"])
        for key in set(keys).intersection(("dfxm","pct","zsum","tomo3")):
            hashes[key] = hashlib.sha256(data[key].tobytes(order="F")).hexdigest()
            np.save(out/(key+".npy"),data[key])
        del data
    with (out/"arrays.json").open("x") as file:
        json.dump(hashes,file)


def replay(out):
    d = np.load(out/"points.npz")
    x,y = d["right"],d["left"]
    np.testing.assert_array_equal(d["weights"], np.ones(len(x)))
    m,t = d["R"],d["t"]
    xyz = x@m+t
    rms = np.sqrt(np.mean(np.sum((xyz-y)**2,axis=1)))
    np.testing.assert_allclose(xyz,d["registered"],atol=1e-10,rtol=0)
    np.testing.assert_allclose(rms,d["rms"],atol=1e-10,rtol=0)
    rotation, translation = rigid_fit(x,y,d["sig"])
    error = np.max(np.linalg.norm(x@rotation+translation-xyz,axis=1))
    if error > .0001:
        raise ValueError("Independent fit differs from saved landmark positions")
    a = {k:np.load(out/(k+".npy"),mmap_mode="r") for k in ("dfxm","pct","zsum","tomo3")}
    np.testing.assert_array_equal(a["pct"].shape,(451,451,681))
    if not np.array_equal(a["pct"],a["tomo3"][:,:,349:1030]):
        raise ValueError("Source crop mismatch")
    z = np.log(1+a["zsum"][549:750,199:700,:])
    iy = ((np.arange(649)+.5)*201/649).astype(int)
    iz = ((np.arange(522)+.5)*48/522).astype(int)
    diff = max(float(np.max(abs(a["dfxm"][:,:,i]-z[iy,:,j]))) for i,j in enumerate(iz))
    if diff > 2e-6:
        raise ValueError("DFXM crop mismatch")
    result = dict(rms_grid=rms, rms_um_on_target=rms*d["dx"], max_refit_grid=error,
                  max_log_error=diff, actual_pitch_ratio=float(d["dxP"]/d["dx"]),
                  matlab_row_transform=affine(m,t).tolist(),pct_crop_exact=True)
    with (out/"baseline.json").open("x") as f:
        json.dump(result,f,indent=2)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--source",type=Path,help="Approved processed-data folder, for fresh runs")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.parent != ROOT/"results/pct_registration":
        parser.error("Use a run under results/pct_registration")
    if args.source:
        extract(args.source,out)
    replay(out)
