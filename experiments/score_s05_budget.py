"""3B.4. Compare continuous, sheet-weighted and detected signals on the fixed slab."""
import argparse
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

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT/"results/synthetic"
SRC = ROOT/"src/dfxmproj2layer"
sys.path.insert(0, str(ROOT/"src"))
from dfxmproj2layer.error_budget import angular_catalog, bounds, crossings, extent, fraction

PLANES = ["depth", "height", "both", "mirror", "parallel", "flat"]
PITCH = [10., 5., 2.5, 1., .5, .25, .125]


def digest(path):
    if path.resolve(strict=True) != path or not path.is_relative_to(ROOT):
        raise ValueError("Expected an unlinked project file")
    with path.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def verify():
    parent = RUNS/"3b3-v1"
    header = parent/"summary.json"
    hashed = digest(header)
    m = json.loads(header.read_text())
    if (m["schema"] != "s05-sheets-1" or digest(parent/"sheets.h5") != m["sheets_sha256"]
            or digest(RUNS/"3b2-v1/summary.json") != m["parent_sha256"]
            or digest(RUNS/"3b2-v1/projection.h5") != m["projection_sha256"]):
        raise ValueError("Changed parent")
    for path in [SRC/"sheets.py", SRC/"interface.py", ROOT/"experiments/sample_s05_sheets.py"]:
        if digest(path) != m["code_sha256"][path.name]:
            raise ValueError(path.name)
    return parent, hashed, m


def save(g, name, x):
    g.create_dataset(name, data=x, compression="gzip", compression_opts=2, shuffle=True)


def sampling(f, out, truth):
    """Store bounds, exact sheet misses and weighted estimates independently of peak finding."""
    estimates = [truth[:, None]]
    center = []
    summary = []
    for pitch in PITCH:
        source = f[f"pitch_{pitch:g}"]
        group = out.create_group(f"pitch_{pitch:g}")
        totals = []
        for i, name in enumerate(PLANES):
            sheets = source[name+"/sheet_um"][:]
            n, low, high = bounds(source["support_t_um"][:], sheets > 0, 100.)
            estimate = source[name+"/estimate_um"][:]
            np.testing.assert_allclose(sheets.sum(1)*source.attrs["pitch_over_area"], estimate,
                                       atol=1e-11, rtol=0)
            if (np.any(low-truth[i] > 1e-10) or np.any(truth[i]-high > 1e-10)
                    or np.any((n > 0) != (estimate > 0))):
                raise ValueError("Inconsistent single-segment bounds")
            totals.append(estimate)
            sub = group.create_group(name)
            for key, value in dict(hits=n, lower_um=low, upper_um=high).items():
                save(sub, key, value)
            # Keep the independent layer measurements for ideal-plane discrimination.
            if pitch == 5:
                center.append(sheets[:, :, 1])
        array = np.stack(totals)
        estimates.append(array)
        # One population per mixed ray: choose shorter material chord, B at equality.
        which = np.where(truth[..., 0] < truth[..., 1], 0, 1)
        short = truth.min(-1)
        mask = short > 0
        missing = np.take_along_axis(array, which[:, None, :, :, None], -1)[..., 0] == 0
        missing &= mask[:, None]
        summary.append(dict(pitch_um=pitch, trials=int(mask.sum()*array.shape[1]),
                            missed=int(missing.sum()),
                            intensity_loss=float((missing*short[:, None]).sum() /
                                                 (short.sum()*array.shape[1]))))
    return np.concatenate(estimates, axis=1), np.stack(center), summary


def information(truth, sheets, pair, ratios):
    """Finite library only. Independently compare equal-yield angular data at fixed geometry."""
    observations = [truth[:, 1, 30], truth[:, 1], truth, sheets[:, 0]]
    # Full rank unit profiles imply coefficient equality iff spectra agree.
    if np.linalg.matrix_rank(pair) != 2:
        raise ValueError("Expected linearly independent angular signatures")
    same = np.ones((len(PLANES), len(PLANES)), bool)
    survivors = []
    for obs in observations:
        a = obs.reshape(len(PLANES), -1)
        same &= np.max(abs(a[:, None]-a[None, :]), axis=-1) < 1e-10
        survivors.append(same.sum(1).tolist())
    # With known total thickness and known templates infer emission per unit length.
    # Use a balanced ray alone as the rank-deficient control.
    scales = []
    small = pair[:, pair.sum(0) > 0]
    for ratio in ratios:
        intensity = (truth[1, 1]*[1, ratio]) @ small
        coefficients = np.linalg.lstsq(small.T, intensity.T, rcond=None)[0].T
        reciprocal, _, rank, _ = np.linalg.lstsq(coefficients, np.full(len(intensity), 100.), rcond=None)
        if rank != 2 or np.linalg.matrix_rank(coefficients[[30]]) != 1:
            raise ValueError("Unexpected closure rank")
        np.testing.assert_allclose(coefficients*reciprocal, truth[1, 1], atol=1e-10, rtol=0)
        scales.append((1/reciprocal).tolist())
    return dict(survivors=survivors, yields=scales)


def detect(cat, rows):
    """One call per unique angular map. Return both primary ranks and conditional links."""
    refs = cat["references"]
    delta = refs[1]-refs[0]
    gap = np.linalg.norm(delta)
    idx = np.arange(len(rows))
    total = rows.sum(1)
    observed = cat["linked"]
    b_id = cat["ids"][:, 1]
    linked_share = np.where(observed, cat["sums"][idx, b_id-1]/total, np.nan)
    oracle = cat["best_b"]
    assigned = np.where(oracle > 0, cat["sums"][idx, oracle-1]/total, np.nan)
    fields = dict(two=cat["count"] == 2, linked=observed, oracle_share=assigned,
                  assigned_share=linked_share, com=cat["com"],
                  agreement=observed & (b_id == oracle))
    for method in ("integral", "height"):
        choice = cat[method]
        center = cat["centers"][idx, choice-1]
        fields[method] = np.where((choice > 0)[:, None], center, np.nan)
        side = ((center-refs[0]) @ delta)/(gap*gap) - .5
        fields[method+"_side"] = np.where((choice == 0) | (abs(side) < 1e-12), 0, np.sign(side))
    for k, label in enumerate(["A", "B"]):
        centers = cat["centers"][idx, cat["ids"][:, k]-1]
        fields[label] = np.where(observed[:, None], centers, np.nan)
    return fields


def evaluate(out, cat, weights, index, u, truth, ratio, plane, rows):
    """Row summaries, preserving NaNs where a transition or association is unavailable."""
    info = detect(cat, weights)
    obs = weights[index]
    mixed = (truth > 0).all(-1)[:, None]
    linked = info["linked"][index]
    w = obs[..., 1]/obs.sum(-1)
    w0 = truth[..., 1][:, None]*ratio/(truth*[1, ratio]).sum(-1)[:, None]
    f0 = truth[..., 1][:, None]/100
    np.testing.assert_allclose(fraction(w0, ratio), f0, atol=1e-12, rtol=0)
    est = info["assigned_share"][index]
    n = linked & mixed
    count = n.sum(-1)
    target = plane[:, 1, None]*rows
    width = 100*abs(plane[:, 0, None])
    equal = target+width*(1/(1+ratio)-.5)
    out["target_um"] = target
    out["equal_signal_um"] = equal
    out["width_um"] = np.broadcast_to(width, target.shape)
    save(out, "mixed_truth", mixed[:, 0].sum(-1))
    present = (obs > 0).all(-1)
    for key, value in dict(resolved=count, missing=(mixed & ~present).sum(-1),
                           merged=(mixed & present & ~info["two"][index]).sum(-1),
                           ambiguous=(mixed & info["two"][index] & ~linked).sum(-1),
                           disagree=(n & ~info["agreement"][index]).sum(-1)).items():
        save(out, key, value)
    for key, error in dict(yield_only=w0-f0, sampling=w-w0, partition=est-w,
                           assume_equal=est-f0, corrected=fraction(est, ratio)-f0,
                           oracle_partition=info["oracle_share"][index]-w).items():
        save(out, key+"_mae", np.where(n, abs(error), 0.).sum(-1)/np.where(count, count, np.nan))
    save(out, "sampling_all_mae", abs(w-w0).mean(-1))
    for label, mask in [("sheet", present), ("linked", linked)]:
        save(out, label+"_extent", extent(u, mask))
    for method in ("integral", "height", "com", "A", "B"):
        values = info[method][index]
        # No differencing across missing neighbors. A/B require resolved pairs.
        grad = np.linalg.norm(np.diff(values, axis=-2), axis=-1)*np.pi/180*1000/np.diff(u)
        valid = np.isfinite(grad)
        save(out, method+"_steps", valid.sum(-1))
        peak = np.max(grad, axis=-1, initial=0., where=valid)
        save(out, method+"_peak_gradient", np.where(valid.any(-1), peak, np.nan))
        if method in ("A", "B"):
            dr = np.linalg.norm(values-cat["references"][int(method=="B")], axis=-1)
            save(out, method+"_mean_drift_deg", np.nansum(dr, axis=-1)/np.where(count, count, np.nan))
        if method in ("integral", "height"):
            sign = info[method+"_side"][index]
            save(out, method+"_bracket", crossings(u, sign))
            save(out, method+"_ties", (cat[method][index] == 0).sum(-1))
    for key, value in dict(com=w, assigned=est, corrected=fraction(est, ratio)).items():
        signed = np.where(abs(value-.5) <= 1e-12, 0., value-.5)
        save(out, key+"_bracket", crossings(u, signed))


def run(dest):
    parent, header, meta = verify()
    record = dict(schema="s05-budget-1", created=datetime.now(timezone.utc).isoformat(),
                  base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                  python=sys.version, versions={k:version(k) for k in ("darling-pypi","numpy","scipy","h5py","numba")},
                  parent_sha256=header, sheets_sha256=meta["sheets_sha256"],
                  code_sha256={p.name:digest(p) for p in [Path(__file__).resolve(), SRC/"error_budget.py"]},
                  planes=PLANES, pitch_um=PITCH)
    dest.mkdir()
    with h5py.File(parent/"sheets.h5","r") as f, h5py.File(dest/"budget.h5","x") as out:
        out.attrs.update(schema=record["schema"], parent_sha256=header,
                         axes="plane,scan,v,u,component. Scan 0 continuous then pitch-major, phase-fast",
                         units="micrometres, degrees, mrad/um for gradients. Domain 0 means missing/tie")
        for key in ("u_um","v_um","phase","ratios","phi_mu_deg","common","profiles"):
            f.copy(key,out)
        u, v, grid = out["u_um"][:], out["v_um"][:], out["phi_mu_deg"][:]
        np.testing.assert_array_equal(u,np.arange(-15,15.25,.5))
        np.testing.assert_array_equal(v,[-5,0,5])
        np.testing.assert_array_equal(out["phase"][:],np.arange(8)/8)
        np.testing.assert_array_equal(out["ratios"][:],[.5,1.,2.])
        truth = np.stack([f[f"continuous/{k}/truth_um"][:] for k in PLANES])
        plane = np.array([[meta["planes"][k][a] for a in ("s","c")] for k in PLANES])
        out["plane"] = np.array(PLANES, dtype="S")
        out["pitch_um"] = PITCH
        lengths, sheets, record["sampling"] = sampling(f, out, truth)
        save(out,"lengths_um",lengths)
        record["information"] = information(truth, sheets, f["profiles/close"][:], f["ratios"][:])
        inputs = np.stack([lengths*[1,r] for r in out["ratios"][:]])
        weights, ids = np.unique(inputs.reshape(-1,2), axis=0, return_inverse=True)
        ids = ids.reshape(inputs.shape[:-1]).astype(np.int32)
        save(out,"weights",weights)
        save(out,"index",ids)
        record["maps_per_pair"] = len(weights)
        for key, pair in f["profiles"].items():
            cat = angular_catalog(weights,pair[:],grid,local_max_label)
            base = out.create_group("results/"+key)
            for name, values in cat.items():
                save(base,name,values)
            for j, r in enumerate(out["ratios"][:]):
                metrics = base.create_group(f"r{j}")
                evaluate(metrics,cat,weights,ids[j],u,truth,r,plane,v)
            print(key,"central resolved and merged",base["r1/resolved"][1,0,1],
                  base["r1/merged"][1,0,1],flush=True)
    record["output_sha256"] = digest(dest/"budget.h5")
    with (dest/"summary.json").open("x") as fp:
        json.dump(record,fp,indent=2,allow_nan=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    out = parser.parse_args().output.resolve()
    if out.parent != RUNS or out.exists():
        parser.error("Use a fresh local directory under results/synthetic")
    run(out)
