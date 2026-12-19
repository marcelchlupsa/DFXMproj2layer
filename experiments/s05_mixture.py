"""Stage 3A. Synthetic intensity transfer at S05 P05 using preserved scan profiles."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np
from darling.properties import local_max_label
from scipy.optimize import nnls

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from dfxmproj2layer.mixture import domains, mixture, moments, normalize, winner
from dfxmproj2layer.secondary_support import read_csr

DATA = ROOT / "data/legacy-stage-0b4"
INPUTS = ("s05_raw/bin4.h5", "s05_hidden/blends.csv", "s05_hidden/overlaps.csv",
          "tf57_match/inventory.csv", "tf57_match/motors.npz")
PIXEL = (100-98)*252 + (125-2)
X = np.linspace(0.,20.,41)
W = X / X[-1]


def digest(path):
    if path.resolve(strict=True) != path or not path.is_relative_to(ROOT):
        raise ValueError(path)
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify():
    archive = ROOT / ".dfxm/stage-0b4/run-v1/numerical-originals.sha256"
    digest(archive)
    expected = {name:sha for sha,name in
                (line.split(maxsplit=1) for line in archive.read_text().splitlines() if line)}
    hashes = {name:digest(DATA/name) for name in INPUTS}
    if any(expected[k] != v for k,v in hashes.items()):
        raise ValueError("Input differs from Stage 0B.4")
    return hashes


def table(name):
    with (DATA/name).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def layer_profile(h, motors, inventory, source, layer, common, grid, arrays, *, pixel=PIXEL):
    group = h[f"L{layer}"]
    p = group["peaks"][:]
    j, = np.flatnonzero(p["id"] == source)
    row = p[j]
    samz = h["samz_um"][layer-24]
    scan, = [r for r in inventory[1:] if abs(float(r["samz"])*1000-samz) < 1e-5]
    native = read_csr(group["native"])[j].toarray()
    motor = motors[scan["folder"]]
    np.testing.assert_allclose(moments(native,motor)[0], row["center_deg"], atol=1e-10, rtol=0)
    np.testing.assert_allclose(native.sum(),row["assigned_counts"],rtol=1e-10)
    weight = float(read_csr(group["footprint"])[j,pixel])
    mapped = read_csr(group["angular"])[j].toarray()[0]*weight
    if weight <= 0 or np.any(mapped[~common]) or row["layer"] != layer:
        raise ValueError("Invalid P05 footprint, angular mask or layer")
    # Independent interpolation of the native shape on the saved comparison mask.
    phi,mu = grid.reshape(2,-1)[:,common]
    plane = native.reshape(motor.shape[1:])
    along_mu = np.array([np.interp(mu,m,v) for m,v in zip(motor[1],plane)])
    axis = np.median(motor[0],axis=1)
    projected = np.array([np.interp(x,axis,v) for x,v in zip(phi,along_mu.T)])
    err = np.max(abs(projected/projected.sum()-mapped[common]/mapped.sum()))
    if err > 1e-7:
        raise ValueError(f"Angular shape check failed for L{layer}: {err}")
    arrays[f"L{layer}_motors_deg"] = motor
    arrays[f"L{layer}_native_counts"] = plane
    arrays[f"L{layer}_mapped"] = mapped
    info = dict(layer=layer, id=source, scan=scan["scan"], samz_um=float(samz),
                ccmth_deg=float(scan["ccmth"]), native_center_deg=row["center_deg"].tolist(),
                support=int(row["support"]), edge=bool(row["edge"]), footprint=weight,
                native_pixel=int(row["pixel"]), max_shape_difference=float(err),
                mapped_integral=float(mapped.sum()))
    return mapped,info


def inputs(arrays):
    inventory = table(INPUTS[3])
    projection = inventory[0]
    if projection["scan"] != "8.1":
        raise ValueError("Unexpected TF57 inventory")
    overlaps = [r for r in table(INPUTS[2]) if r["match"]=="True"]
    matches = [max((r for r in overlaps if int(r["projection_id"])==2006270000+i),
                   key=lambda r:float(r["branch_share"])) for i in (7,8)]
    blend, = [r for r in table(INPUTS[1]) if int(r["projection_id"])==2006270013]
    ids = [(int(r["source_id"]),int(r["layer"])) for r in matches]
    ids += [(int(blend[k+"_source"]),int(blend[k+"_layer"])) for k in ("main","offset")]
    with h5py.File(DATA/INPUTS[0],"r") as h, np.load(DATA/INPUTS[4]) as motors:
        if not h.attrs["complete"] or not np.array_equal(h["layers"][:],np.arange(24,37)):
            raise ValueError("Incomplete strip")
        grid = h["phi_mu"][:]
        np.testing.assert_array_equal(grid,motors[projection["folder"]])
        common = h["train"][:] | h["test"][:]
        group = h["measurement"]
        np.testing.assert_array_equal([group.attrs[k] for k in ("row_start","column_start","width")],
                                      [98,2,252])
        p = group["peaks"][:]
        mask = p["pixel"]==PIXEL
        assigned = read_csr(group["native"])[mask].toarray()
        measured = read_csr(h["measured"])[PIXEL].toarray()[0]
        np.testing.assert_allclose(assigned.sum(0)/float(projection["exposure_s"]),measured,
                                   rtol=1e-10)
        labels,_,rows,centers = domains(assigned.sum(0),grid,local_max_label)
        np.testing.assert_array_equal(rows,assigned)
        np.testing.assert_allclose(centers,p[mask]["center_deg"],atol=1e-10,rtol=0)
        np.testing.assert_array_equal(p[mask]["id"],2006270000+np.arange(1,16))
        arrays.update(phi_mu_deg=grid, common=common, projection_rate=measured,
                      projection_labels=labels, projection_domains_counts=assigned,
                      projection_ids=p[mask]["id"])
        layers,info = zip(*(layer_profile(h,motors,inventory,uid,l,common,grid,arrays)
                            for uid,l in ids))
    control = assigned[[6,7]]
    metadata = dict(scan="8.1",ccmth_deg=float(projection["ccmth"]),xy=[125,100],
                    common_cells=int(common.sum()), native_projection_domains=len(rows),
                    full_retained_com=moments(measured[None,:],grid)[0].tolist(),
                    pair_integrals_counts=control.sum(1).tolist(),pair_max_counts=control.max(1).tolist(),
                    layer_sources=info)
    return grid,metadata,dict(projection=control,resolved=np.stack(layers[:2]),blend=np.stack(layers[2:]))


def experiment(name,pair,grid,arrays,catalog):
    basis = normalize(pair)
    y = mixture(pair,W)
    centers = moments(basis,grid)
    delta = centers[1]-centers[0]
    gap = np.linalg.norm(delta)
    com = moments(y,grid)
    exact = centers[0]+W[:,None]*delta
    np.testing.assert_allclose(com,exact,atol=1e-11,rtol=0)
    np.testing.assert_allclose(y.sum(1),1.,atol=1e-12,rtol=0)
    fitted = np.array([nnls(basis.T,v)[0] for v in y])
    np.testing.assert_allclose(fitted,np.column_stack([1-W,W]),atol=1e-10,rtol=0)
    count,labels = [],[]
    ranked = {key:[] for key in ("integral","height")}
    for n,v in enumerate(y):
        lab,ids,rows,mu = domains(v,grid,local_max_label)
        np.testing.assert_array_equal(rows.sum(0),v)
        labels.append(lab)
        count.append(len(ids))
        winners = {"integral":winner(rows.sum(1)), "height":winner(rows.max(1))}
        for key,j in winners.items():
            ranked[key].append([np.nan,np.nan] if j is None else mu[j])
        for j,label in enumerate(ids):
            catalog.append([name,n,X[n],W[n],label,*mu[j],rows[j].sum(),rows[j].max(),
                            np.count_nonzero(rows[j]),j==winners["integral"],j==winners["height"]])
    result = dict(endpoint_phi_mu_deg=centers.tolist(),delta_deg=delta.tolist(),
                  gap_deg=gap,com_slope_deg_per_um=(delta/X[-1]).tolist(),
                  com_norm_mrad_per_um=gap*np.pi/180*1000/X[-1],
                  max_com_error_deg=np.max(abs(com-exact)),
                  max_known_basis_weight_error=np.max(abs(fitted[:,1]-W)),
                  counts_interior={str(i):count[1:-1].count(i) for i in sorted(set(count[1:-1]))},
                  two_domain_fractions=W[np.array(count)==2].tolist())
    for key,trace in ranked.items():
        a = np.array(trace)
        arrays[name+"_"+key] = a
        steps = np.linalg.norm(np.diff(a,axis=0),axis=1)
        i = int(np.nanargmax(steps))
        result[key] = dict(largest_adjacent_jump_deg=steps[i],interval_w=W[i:i+2].tolist(),
                           tie_w=W[~np.isfinite(a[:,0])].tolist())
    arrays.update({name+"_templates":basis, name+"_mixtures":y, name+"_com":com,
                   name+"_labels":np.array(labels),name+"_count":np.array(count),
                   name+"_known_basis_fit":fitted})
    return result


def run(out):
    inputs_sha = verify()
    arrays = dict(x_um=X, fraction_b=W)
    grid,meta,pairs = inputs(arrays)
    catalog = []
    cases = {name:experiment(name,pair,grid,arrays,catalog) for name,pair in pairs.items()}
    out.mkdir(parents=True)
    with (out/"profiles.npz").open("xb") as fp:
        np.savez_compressed(fp,**arrays)
    with (out/"domains.csv").open("x",newline="") as fp:
        writer = csv.writer(fp)
        writer.writerow(["case","site","x_um","fraction_b","label","phi_deg","mu_deg",
                         "integral","maximum","cells","wins_integral","wins_height"])
        writer.writerows(catalog)
    summary = dict(schema="s05-mixture-1", measured=meta, synthetic=cases,
                   created=datetime.now(timezone.utc).isoformat(),
                   base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                   python=sys.version,versions={k:version(k) for k in
                       ("numpy","scipy","h5py","darling-pypi","numba","matplotlib")},
                   inputs_sha256=inputs_sha, code_sha256={p.name:digest(p) for p in
                       [Path(__file__),ROOT/"src/dfxmproj2layer/mixture.py",
                        ROOT/"src/dfxmproj2layer/secondary_support.py"]},
                   outputs_sha256={k:digest(out/k) for k in ["profiles.npz","domains.csv"]})
    with (out/"summary.json").open("x") as fp:
        json.dump(summary,fp,indent=2,allow_nan=False)
    for name,rec in cases.items():
        print(name,{k:v for k,v in rec.items() if k!="two_domain_fractions"})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    out = parser.parse_args().output.resolve()
    if out.parent != ROOT/"results/synthetic" or out.exists():
        parser.error("Choose a fresh run under results/synthetic")
    run(out)
