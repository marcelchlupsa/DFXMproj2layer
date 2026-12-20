"""4C.4e.1. Replay frozen observations and assignments, never regenerate signals."""
import csv
import hashlib
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy import sparse, ndimage
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
sys.path.insert(0, str(ROOT/"experiments"))
from dfxmproj2layer.benchmark_observations import signed_aperture
from dfxmproj2layer.benchmark_scoring import spatial_scores
from sudoku_benchmarks import match_peaks

RUNS = ROOT/"results/synthetic"
BASE = RUNS/"work-b-v3"
TOL = 1e-8
METHODS = ["6/6", "3/3", "6/3-unique", "signed"]


def local(path):
    resolved = path.resolve()
    if not resolved.is_relative_to(ROOT) or resolved != path.absolute():
        raise ValueError("Expected unlinked project path")
    return resolved


def write(out, name, rows):
    with (out/(name+".csv")).open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def verify():
    manifest = json.loads(local(BASE/"review-v1/suite.json").read_text())
    with local(BASE/"study.h5").open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    assert all(row["sha256"] == sha for row in manifest["cases"])
    return manifest


def catalog(g):
    c = {k: g[k][:] for k in ("ray", "angle", "eligible", "integral")}
    p = g["profiles"]
    c["profiles"] = sparse.csr_matrix(tuple(p[k][:] for k in ("data", "indices", "indptr")),
                                      shape=p.attrs["shape"])
    return c


def extension(hi, lo):
    """High-domain to lower-domain incidence, including ineligible neighbors."""
    def cells(obs):
        r, k = obs["profiles"].nonzero()
        return r, obs["ray"][r]*obs["profiles"].shape[1]+k
    i, a = cells(hi)
    j, b = cells(lo)
    order = b.argsort()
    pos = order[np.searchsorted(b[order], a)]
    np.testing.assert_array_equal(b[pos], a)
    x, y = np.unique(np.stack((i, j[pos]), axis=1), axis=0).T
    n = np.bincount(x, minlength=len(hi["ray"]))
    m = np.bincount(y, minlength=len(lo["ray"]))
    merged = np.zeros(len(n), bool)
    merged[x[m[y] > 1]] = True
    unique = np.full(len(n), -1)
    ok = (n[x] == 1) & (m[y] == 1)
    unique[x[ok]] = y[ok]
    return unique, merged, n > 1


def edges_of_specimen(inp, slab):
    """Distance to the four directional silhouette extremes at fixed v or U."""
    u, v = [a.ravel() for a in np.meshgrid(inp["U"][:], inp["V"][:])]
    beta = np.deg2rad(inp.attrs["beta_deg"])
    c, s = np.cos(beta), np.sin(beta)
    dv = 50*c+s*np.sqrt(np.maximum(2500-u*u, 0))
    du = np.sqrt(np.maximum(2500-(np.maximum(abs(v)-50*c, 0)/s)**2, 0))
    distances = [du+u, du-u, dv-v, dv+v]
    if slab:
        distances = [np.full_like(u, np.inf)]*4
    return dict(zip(("left", "right", "top_front", "bottom_back"),
                    [d <= 5 for d in distances]))


def seed_audit(tag, inp, cut, obs, length, center, peak, rows):
    support, env = inp["support"][:], inp["envelope"][:]
    step = .625/np.cos(np.deg2rad(inp.attrs["beta_deg"]))
    total = support.sum(1)*step
    span = env.sum(1)*step
    runs = (support & ~np.pad(support[:, :-1], ((0, 0), (1, 0)))).sum(1)
    ray, ok = obs["ray"], obs["eligible"]
    nr = len(total)
    count = np.bincount(ray[ok], minlength=nr)
    single = count == 1
    index = np.full(nr, -1)
    index[ray[ok]] = np.flatnonzero(ok)
    linked = np.zeros(len(ray), bool)
    edges = cut["edges"]
    for side in ("left", "right"):
        linked[edges[side][:][edges["status"][:] == 1]] = True
    seeds = np.bincount(ray[cut["seed"][:]], minlength=nr) > 0
    usable = single & (runs == 1) & (support.sum(1) >= 2) & linked[index]
    short = cut["short"][:]
    np.testing.assert_array_equal(seeds, short & usable)
    occupied = total > 0
    edge = edges_of_specimen(inp, len(center) == 2)
    ext = np.logical_or.reduce(list(edge.values()))
    interior = ~ext & (total < span) & (total <= 20)
    dom = length.argmax(1)
    multi = (length > TOL).sum(1) > 1
    correct = single & (np.linalg.norm(obs["angle"][index]-center[dom], axis=1) <= .10)
    groups = dict(all=occupied, historical=seeds, percentile=short, envelope20=span <= 20,
                  beta20=total <= 20, one_interval=runs == 1, one_eligible=single,
                  multiple_truth=multi, apparent_single=multi & single, usable=usable,
                  both20=(span <= 20) & (total <= 20), restricted=interior,
                  restricted_one=interior & single, restricted_usable=interior & usable, **edge)
    for k, mask in edge.items():
        groups[k+"_usable"] = mask & usable
        groups[k+"_seed"] = mask & seeds
    for a, b in zip([0, 5, 10, 20, 40], [5, 10, 20, 40, np.inf]):
        groups[f"length{a}"] = (total > a) & (total <= b)
    for name, mask in groups.items():
        m = occupied & mask
        one = m & single
        hit = m & correct
        rows.append(dict(**tag, region=name, rays=m.sum(), seeds=(m & seeds).sum(),
                         single=one.sum(), multiple=(multi & m).sum(), missed=(count[m] == 0).sum(),
                         mixed_single=(one & multi).sum(), dominant_ok=hit.sum(),
                         pure_ok=(hit & ~multi).sum(), identities=len(np.unique(dom[hit])),
                         beta=np.median(total[m]) if m.any() else np.nan,
                         snr=np.median(peak[m].max(1)) if m.any() else np.nan))


def stats(delta):
    x = delta[np.isfinite(delta)]
    if not len(x):
        return [np.nan]*6
    return [x.mean(), abs(x).mean(), x.std(), *np.percentile(x, [10, 50, 90])]


def review(tag, inp, test, t, catalogs, scale, dest, cohorts, strata, seeds):
    length, center = t["footprint_length"][:], t["angular_centers"][:]
    grid = inp["grid"][:]
    hi, lo = catalogs
    signed, nc = signed_aperture(test["signed_counts"][:], grid, hi, np.arange(len(length)))
    saved = test["integrals"]
    lower, merger, split = extension(hi, lo)
    np.testing.assert_array_equal(lower, saved["lower_observation_id"][:])
    prev = saved["signed_aperture"][:]
    np.testing.assert_array_equal(signed[np.isfinite(prev)], prev[np.isfinite(prev)])
    for key, val in dict(signed=signed, cells=nc, merger=merger, split=split).items():
        dest.create_dataset(key, data=val, compression="lzf")
    profile = np.exp(-4*np.log(2)*cdist(center, grid.reshape(2, -1).T)**2/.34**2)
    apex = length*scale*(profile.max(1)/profile.sum(1))
    snr = apex/test.attrs["sigma_counts"]
    for cut, obs in zip([6, 3], catalogs):
        seed_audit(dict(**tag, cut=cut), inp, test[f"cut{cut}"], obs, length, center, snr, seeds)
    h, l = [match_peaks(obs, length, center) for obs in catalogs]
    support = length > TOL
    r, g = np.nonzero(support)
    i, j = h[r, g], l[r, g]
    ext = (i >= 0) & (lower[i] >= 0)
    values = np.column_stack([hi["integral"][i], lo["integral"][j],
                              saved["integral_6discovery_lower"][:][i], signed[i]])
    values[i < 0] = np.nan
    values[:, 1] = np.where(j >= 0, lo["integral"][j], np.nan)
    valid = np.isfinite(values) & (values > 0)
    masks = dict(A=valid.all(1) & ext & (lower[i] == j), B=i >= 0, C=np.ones(len(i), bool))
    truth = length[r, g]
    diff = values/scale-truth[:, None]
    fractional = diff/truth[:, None]
    sizes = support.sum(1)
    sep = cdist(center, center)
    np.fill_diagonal(sep, np.inf)
    nearest = np.min(np.where(support[r], sep[g], np.inf), axis=1)
    competitor = np.where(np.arange(len(center)) != g[:, None], length[r], 0).max(1)/truth
    image = support.reshape(len(inp["V"]), len(inp["U"]), -1)
    structure = ndimage.generate_binary_structure(2, 1)[:, :, None]
    end = ~ndimage.binary_erosion(image, structure, border_value=1).reshape(support.shape)[r, g]
    alpha = (t["near_alpha"][:] & inp["support"][:]).any(1)[r]
    exterior = np.logical_or.reduce(list(edges_of_specimen(inp, len(center) == 2).values()))[r]
    groups = dict(all=truth > 0, terminating=end, internal=~end, isolated=sizes[r] == 1,
                  overlapping=sizes[r] > 1, alpha=alpha, away_alpha=~alpha,
                  exterior=exterior, interior=~exterior)
    for name, feature, cuts in [("length", truth, [5, 15, 30]), ("amplitude", apex[r, g], [10, 30, 60]),
                                 ("snr", snr[r, g], [3, 6, 12, 25]), ("competing", competitor, [.25, 1, 4]),
                                 ("gap", nearest, [.4, .7, 1., np.inf])]:
        bins = np.digitize(feature, cuts)
        for k in np.unique(bins):
            groups[f"{name}{k}"] = bins == k
    for k in np.unique(sizes[r]):
        groups[f"contributors{k}"] = sizes[r] == k
    # Enumerate every unordered true pair, also when an estimator has no ratio.
    a, b = np.triu_indices(len(center), 1)
    ray, pair = np.nonzero(support[:, a] & support[:, b])
    lookup = np.full(length.shape, -1)
    lookup[r, g] = np.arange(len(r))
    u, v = lookup[ray, a[pair]], lookup[ray, b[pair]]
    log = np.log(np.where(valid, values/truth[:, None], np.nan))
    for name, cohort in masks.items():
        both = cohort[u] & cohort[v]
        extended = ext & cohort
        for col, method in enumerate(METHODS):
            error = log[u[both], col]-log[v[both], col]
            count = np.isfinite(error).sum()
            cohorts.append(dict(**tag, cohort=name, method=method, observations=cohort.sum(),
                positive=valid[cohort, col].sum(), missing=np.isnan(values[cohort, col]).sum(),
                extended=extended.sum(), ineligible_extension=(extended & ~lo["eligible"][lower[i]]).sum(),
                retained=(cohort & (i >= 0) & ~ext).sum(), merged=(cohort & (i >= 0) & merger[i]).sum(),
                split=(cohort & (i >= 0) & split[i]).sum(), different_low=(extended & (lower[i] != j)).sum(),
                nonpositive=(values[cohort, col] <= 0).sum(), pairs=both.sum(), resolved=count,
                undefined=both.sum()-count, **dict(zip(("log_bias","log_mae","log_sd","log10","log50","log90"),
                                                        stats(error)))))
            for stratum, subset in groups.items():
                mask = cohort & subset
                if not mask.any():
                    continue
                record = dict(**tag, cohort=name, method=method, stratum=stratum, n=mask.sum(),
                              measured=np.isfinite(diff[mask, col]).sum())
                for prefix, data in [("frac", fractional), ("um", diff)]:
                    for key, x in zip(("bias","mae","sd","p10","p50","p90"), stats(data[mask, col])):
                        record[prefix+"_"+key] = x
                strata.append(record)
    return h, l


def rescore(tag, inp, t, solutions, obs, old, rows):
    truth = t["truth"][:]
    centers = t["angular_centers"][:][t["piece_parent"][:]]
    volume = inp.attrs["pitch_um"]**2*.625/np.cos(np.deg2rad(inp.attrs["beta_deg"]))
    for method, sol in solutions.items():
        pick = sol["assignment"][:]
        valid = pick >= 0
        ok = np.zeros_like(valid)
        ok[valid] = np.linalg.norm(obs["angle"][pick[valid]]-centers[truth[valid]], axis=1) <= .10
        result = spatial_scores(truth, sol["component"][:], ok, volume, t["piece_volume_um3"][:])
        ref = old[(*map(str, tag.values()), method)]
        for key in ("iou_unweighted", "iou_volume", "iou_angular"):
            np.testing.assert_allclose(result["historical_"+key], float(ref[key]), atol=1e-10, rtol=0)
        rows.append(dict(**tag, method=method, **result))


def run(out):
    manifest = verify()
    manifest["schema"] = "sudoku-replay-2"
    for case in manifest["cases"]:
        if "/mirrored/" in case["solver_input"]:
            case["split"] = "ambiguity_control"
        if "/weak/" in case["solver_input"]:
            case["dependency"] = "inclined central columns 20:-20"
    manifest["warning"] = "Same draws across scenes. Reserved cases for frozen diagnostics only."
    with local(BASE/"scores.csv").open() as f:
        old = {tuple(row[k] for k in ("case", "bin", "noise", "cut", "method")): row
               for row in csv.DictReader(f)}
    rows, cohorts, strata, seeds, detections = [], [], [], [], []
    out.mkdir()
    with h5py.File(BASE/"study.h5") as h, h5py.File(out/"audit.h5", "x") as dest:
        dest.attrs.update(schema="observation-audit-1", source=manifest["cases"][0]["sha256"])
        for noise in ("clean", "empirical"):
            a = h["inputs/inclined/4x/"+noise+"/signed_counts"][:]
            np.testing.assert_array_equal(a, h["inputs/mirrored/4x/"+noise+"/signed_counts"][:])
            crop = a.reshape(26, 58, -1)[:, 20:-20].reshape(468, -1)
            np.testing.assert_array_equal(crop, h["inputs/weak/4x/"+noise+"/signed_counts"][:])
        for name, grids in h["truth"].items():
            if not isinstance(grids, h5py.Group):
                continue
            for grid, t in grids.items():
                base = name+"/"+grid
                inp = h["inputs/"+base]
                for noise in ("clean", "empirical"):
                    path = base+"/"+noise
                    tag = dict(case=name, bin=int(grid[0]), noise=noise)
                    test = inp[noise]
                    obs = [catalog(test[f"cut{k}"]) for k in (6, 3)]
                    match = review(tag, inp, test, t, obs, h.attrs["calibration_counts_per_um"],
                                   dest.create_group(path), cohorts, strata, seeds)
                    for k, cat, ids in zip([6, 3], obs, match):
                        meta = dict(**tag, cut=k)
                        ok = cat["eligible"]
                        detections.append(dict(**meta, maxima=len(ok), rejected=(~ok).sum(),
                            matched=(ids >= 0).sum(), eligible_unmatched=ok.sum()-(ids >= 0).sum(),
                            missing=((t["footprint_length"][:] > TOL) & (ids < 0)).sum()))
                        rescore(meta, inp, t, h["evaluation/"+path+f"/cut{k}"], cat, old, rows)
                    print(path, len(rows), flush=True)
    assert len(rows) == len(old) == 132
    for key, data in zip(("spatial","cohorts","strata","seeds","detection"),
                         (rows, cohorts, strata, seeds, detections)):
        write(out, key, data)
    (out/"suite.json").write_text(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    run(local(RUNS/sys.argv[1]))
