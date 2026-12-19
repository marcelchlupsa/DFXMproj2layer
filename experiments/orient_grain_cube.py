"""Assign synthetic (phi, mu) centers by seed ID and project one row at v=0."""
import argparse
from datetime import datetime, timezone
from importlib.metadata import version
import json
from pathlib import Path
import sys

from darling.properties import local_max_label
import h5py
from matplotlib.figure import Figure
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from build_grain_cube import RUNS, SRC, digest
from dfxmproj2layer.grain_cube import build, trace

CENTERS = np.array([
    [3.50,12.65], [3.50,11.9323], [4.35,12.20], [2.25,11.45],
    [3.50,10.95], [2.75,12.85], [4.75,13.25], [4.20,11.55],
    [2.20,13.60], [3.50,12.9111], [4.60,10.95], [2.75,12.05],
    [4.25,13.70], [2.55,10.95], [3.50,13.65]])
FWHM = .34


def run(out):
    meta = json.loads((out/"geometry.json").read_text())
    parent = RUNS/"3b3-v1"
    header = parent/"summary.json"
    if (digest(out/"grains.h5") != meta["sha256"] or
            digest(SRC/"grain_cube.py") != meta["code"]["grain_cube.py"] or
            digest(parent/"sheets.h5") != json.loads(header.read_text())["sheets_sha256"]):
        raise ValueError("Changed geometry or sheet input")
    _,cells = build(meta["lattice_um"],meta["side_um"])
    with h5py.File(parent/"sheets.h5","r") as f:
        grid = f["phi_mu_deg"][:]
    # Unit integrated intensity per micrometre on the actual discrete grid.
    r2 = ((grid[None]-CENTERS[:,:,None,None])**2).sum(1)
    profiles = np.exp(-4*np.log(2)*r2/FWHM**2)
    profiles /= profiles.sum((1,2),keepdims=True)
    u = np.arange(-49.5,50.,.5)
    lengths = np.zeros((len(u),len(cells)))
    for row,x in zip(lengths,u):
        for g,a,b in trace(cells,x,0.,meta["beta_deg"]):
            row[g] += b-a
    intensity = np.einsum("ug,gij->uij",lengths,profiles)
    expected = meta["side_um"]/np.cos(np.deg2rad(meta["beta_deg"]))
    np.testing.assert_allclose(intensity.sum((1,2)),expected,atol=1e-10,rtol=0)
    i = int(np.flatnonzero(u==8)[0])
    pairs = [[4,1],[0,9]]
    isolated = np.stack([lengths[i,p] @ profiles[p].reshape(2,-1) for p in pairs])
    batch = np.concatenate([intensity,isolated.reshape(2,*grid.shape[1:])])
    labels,n = local_max_label(batch[:,None],loop_outer_dims=True)
    n = n.ravel()
    np.testing.assert_array_equal(np.flatnonzero(lengths[i]),[0,1,4,9,14])
    np.testing.assert_array_equal([n[-2],n[-1],n[i]],[2,1,4])
    missing = (labels[:,0]==0) & (batch>0)
    lost = float(batch[missing].sum())
    if lost>1e-12 or np.any((labels[:,0]>0) & (batch==0)):
        raise ValueError("Unaccounted angular intensity")
    info = dict(schema="cube-row-1",created=datetime.now(timezone.utc).isoformat(),
                script=digest(Path(__file__).resolve()),geometry=digest(out/"geometry.json"),
                sheets_header=digest(header),python=sys.version,
                versions={p:version(p) for p in ("darling-pypi","numpy","scipy","h5py","matplotlib")},
                phi_mu_deg=CENTERS.tolist(),fwhm_deg=FWHM,v_um=0,example_u_um=8,
                pairs=pairs,isolated_counts=n[-2:].tolist(),combined_count=int(n[i]),
                unlabeled_indices=np.argwhere(missing).tolist(),unlabeled_intensity=lost,
                lengths_um=lengths[i].tolist(),axes="intensity and labels [U,phi,mu], lengths [U,ID]")
    with (out/"row.npz").open("xb") as fp:
        np.savez_compressed(fp,centers_deg=CENTERS,phi_mu_deg=grid,u_um=u,lengths_um=lengths,
                            profiles=profiles,intensity=intensity,labels=labels[:-2,0],counts=n[:-2])
    fig = Figure(figsize=(11,6),layout="constrained")
    ax,lower = fig.subplots(2,1,height_ratios=[2,1])
    mu = grid[1].mean(0)
    for g,color in zip([4,1,0,9,14],["#145e9a","#148979","#c74824","#883eaa","#a17312"]):
        ax.plot(mu,lengths[i,g]*profiles[g].sum(0),color=color,lw=2,label=f"G{g}")
    ax.plot(mu,intensity[i].sum(0),"o-",color="#182a40",ms=4,label="Sum")
    ax.set(xlabel="μ (°)   ·   summed over φ",ylabel="Relative intensity",xlim=(10.5,14.2))
    ax.legend(ncol=6,loc="upper center",frameon=False)
    ax.set_ylim(0,ax.get_ylim()[1]*1.22)
    ax.set_title("U = 8 µm    /    G4 + G1   0.9823° apart     •     G0 + G9   0.2611° apart",loc="left")
    lower.step(u,(lengths>0).sum(1),where="mid",color="#b34826",lw=3,label="Grains crossed")
    lower.step(u,n[:-2],where="mid",color="#145e9a",ls="--",lw=2,label="DARLING domains")
    lower.axvline(8,color="0.4",ls=":")
    lower.set(xlabel="U along row v = 0 (µm)",ylabel="Count",xlim=(-50,50),ylim=(0,6))
    lower.legend(ncol=2,loc="lower left",frameon=False)
    fig.suptitle("Synthetic cube   /   Five grains give four angular maxima on one ray",weight="bold")
    with (out/"row.png").open("xb") as fp:
        fig.savefig(fp,format="png",dpi=175)
    info["outputs"] = {name:digest(out/name) for name in ("row.png","row.npz")}
    with (out/"row.json").open("x") as fp:
        json.dump(info,fp,indent=2,allow_nan=False)
    print("Wide, close, combined",n[-2],n[-1],n[i],"unlabeled intensity",lost)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    path = parser.parse_args().run.resolve(strict=True)
    if path.parent!=RUNS or any(path.glob("row.*")):
        parser.error("Use a synthetic geometry run without row outputs")
    run(path)
