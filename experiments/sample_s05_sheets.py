"""Stage 3B.3. Sample the frozen 3B.2 signals through finite synthetic sheets."""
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

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "results" / "synthetic"
SRC = ROOT / "src" / "dfxmproj2layer"
sys.path.insert(0, str(ROOT / "src"))
from dfxmproj2layer.interface import chords, project
from dfxmproj2layer.sheets import plane_slopes, sheet_grid

BETA = 18.01727
FWHM = .5
PITCHES = [10., 5., 2.5, 1., .5, .25, .125]
PHASES = np.arange(8)/8
ROWS = np.array([-5., 0., 5.])


def digest(path):
    if path.resolve(strict=True) != path or not path.is_relative_to(ROOT):
        raise ValueError(f"Expected a local unlinked file: {path.name}")
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(parent):
    meta = json.loads((parent/"summary.json").read_text())
    source = parent/"projection.h5"
    if (meta["schema"] != "s05-slab-1" or digest(source) != meta["projection_sha256"]
            or digest(RUNS/"3a-1x1-v1"/"summary.json") != meta["parent_sha256"]):
        raise ValueError("Unexpected 3B.2 input or changed 3A provenance")
    for script in [ROOT/"experiments"/"project_s05_interface.py", SRC/"interface.py", SRC/"mixture.py"]:
        if digest(script) != meta["code_sha256"][script.name]:
            raise ValueError(f"Changed 3B.2 dependency: {script.name}")
    return meta


def geometries():
    rad = np.deg2rad(BETA)
    d, h = .2/np.cos(rad), .2/np.sin(rad)
    return dict(depth=(d, 0.), height=(0., h), both=(d/2, h/2),
                mirror=(0., -h), parallel=(-d, h), flat=(0., 0.))


def write(group, key, values, axes):
    data = group.create_dataset(key, data=values, compression="gzip", compression_opts=2,
                                shuffle=True)
    data.attrs["axes"] = axes
    return data


def validate_projection(parent, meta, u, truth):
    """Cross-check continuous signals against the unchanged 3B.2 intensity arrays."""
    largest = 0.
    for name, lengths in truth.items():
        k = 1 if name == "mirror" else 2 if name in ("flat", "parallel") else 0
        np.testing.assert_allclose(lengths[1], parent[f"g{k}/chords_um"][:], atol=1e-12, rtol=0)
        for j, ratio in enumerate(meta["ratios"]):
            for key, pair in parent["profiles"].items():
                expected = parent[f"g{k}/r{j}/{key}/intensity"][:]
                actual = project(lengths[1], pair[:], ratio)
                if actual.shape[0] != len(u):
                    raise ValueError("Transverse axis mismatch")
                largest = max(largest, float(abs(actual-expected).max()))
    if largest > 1e-11:
        raise ValueError("3B.2 replay mismatch")
    return largest


def sample(f, u, thickness, truth, pitch):
    grid = sheet_grid(ROWS, thickness, BETA, pitch, PHASES, FWHM)
    g = f.create_group(f"pitch_{pitch:g}")
    g.attrs.update(pitch_um=pitch, area_um=grid.area, sigma_um=grid.sigma,
                   pitch_over_area=pitch/grid.area)
    write(g, "height_um", grid.heights, "phase,sheet")
    write(g, "support_t_um", grid.intervals, "phase,sheet,v,lower_upper")
    write(g, "gap_um", grid.gap_um, "phase,v")
    totals = None
    worst = 0.
    for key, (a, b) in geometries().items():
        obs = grid.measure(u, a, b)
        if not np.isfinite(obs).all() or obs.min() < 0:
            raise ValueError("Invalid response")
        summed = obs.sum(axis=-1)
        if totals is None:
            totals = summed[..., :1].copy()
        if np.max(abs(summed-totals)) > 1e-12:
            raise ValueError("Illumination changed across the interface")
        dark = np.diff(grid.intervals, axis=-1)[..., 0] == 0
        if np.any(summed[dark] > 1e-12):
            raise ValueError("Signal assigned to an unsampled ray")
        estimated = grid.integrate(obs)
        worst = max(worst, float(np.max(abs(estimated-truth[key]))))
        case = g.create_group(key)
        write(case, "sheet_um", obs, "phase,sheet,v,u,A_B")
        write(case, "estimate_um", estimated, "phase,v,u,A_B")
        if key == "depth":
            center = obs[:, :, 1].copy()
        if key in ("height", "both"):
            np.testing.assert_allclose(obs[:, :, 1], center, atol=1e-12, rtol=0)
        if key in ("parallel", "flat") and np.any((obs > 0).all(axis=-1)):
            raise ValueError("A parallel interface cannot mix along one ray")
    if pitch == 5.:
        # Store actual angular images for the two most useful phases. All other
        # spectra are losslessly represented by lengths, ratio and two templates.
        case = g["height"]
        pair = f["profiles/close"][:]
        example = case.create_group("example")
        example.attrs.update(pair="close", ratio=1., v_um=0.)
        example["phase"] = PHASES[[0, 4]]
        spec = case["sheet_um"][[0, 4], :, 1] @ pair
        write(example, "sheet", spec, "phase,sheet,u,phi_mu")
        approx = case["estimate_um"][[0, 4], 1] @ pair
        write(example, "estimate", approx, "phase,u,phi_mu")
        write(example, "continuous", truth["height"][1] @ pair, "u,phi_mu")
        np.testing.assert_allclose(grid.pitch/grid.area*spec.sum(axis=1), approx, atol=1e-11, rtol=0)
    return dict(pitch_um=pitch, max_abs_coefficient_difference_um=worst,
                center_gap_um=grid.gap_um[:, 1].tolist(),
                center_estimated_thickness_um=g["height/estimate_um"][:, 1, 0].sum(axis=1).tolist())


def run(out):
    parent = RUNS/"3b2-v1"
    header_hash = digest(parent/"summary.json")
    meta = verify(parent)
    codes = [Path(__file__).resolve(), SRC/"sheets.py", SRC/"interface.py"]
    result = dict(schema="s05-sheets-1", created=datetime.now(timezone.utc).isoformat(),
                  base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                  code_sha256={p.name: digest(p) for p in codes}, python=sys.version,
                  versions={k: version(k) for k in ("numpy", "scipy", "h5py", "matplotlib")},
                  parent_sha256=header_hash, projection_sha256=meta["projection_sha256"],
                  beta_deg=BETA, fwhm_um=FWHM, cutoff_sigma=4, phases=PHASES.tolist(),
                  rows_um=ROWS.tolist(), planes={}, comparison=[])
    out.mkdir()
    with h5py.File(parent/"projection.h5", "r") as p, h5py.File(out/"sheets.h5", "x") as f:
        if p.attrs["parent_sha256"] != meta["parent_sha256"] or p.attrs["T_um"] != 100:
            raise ValueError("Invalid projection metadata")
        u, thickness = p["x_um"][:], float(p.attrs["T_um"])
        np.testing.assert_array_equal(u, np.arange(-15, 15.25, .5))
        f.attrs.update(schema=result["schema"], beta_deg=BETA, thickness_um=thickness,
                       fwhm_um=FWHM, cutoff_sigma=4, parent_sha256=header_hash,
                       projection_sha256=meta["projection_sha256"],
                       signal="(A_um, ratio*B_um) @ profiles/pair, phi-major mu-fast")
        f["u_um"], f["v_um"], f["phase"], f["ratios"] = u, ROWS, PHASES, meta["ratios"]
        for key in ("profiles", "phi_mu_deg", "common"):
            p.copy(key, f)
        for pair in f["profiles"].values():
            if np.any(pair[:][:, ~f["common"][:]]):
                raise ValueError("Unsupported angular cell")
        truth = {}
        for key, (a, b) in geometries().items():
            s, c = plane_slopes(BETA, a, b)
            plane = dict(a=a, b=b, s=s, c=c)
            result["planes"][key] = plane
            lengths = np.stack([chords(u, thickness, s, midpoint=c*v) for v in ROWS])
            truth[key] = lengths
            case = f.create_group(f"continuous/{key}")
            case.attrs.update(plane)
            write(case, "truth_um", lengths, "v,u,A_B")
        result["max_replay_difference"] = validate_projection(p, meta, u, truth)
        for pitch in PITCHES:
            stats = sample(f, u, thickness, truth, pitch)
            result["comparison"].append(stats)
            print(f"{pitch:g} um, max absolute length difference {stats['max_abs_coefficient_difference_um']:.7g} um")
        if stats["max_abs_coefficient_difference_um"] > .001:
            raise ValueError("Dense sampling failed to approach the continuous result")
    result["sheets_sha256"] = digest(out/"sheets.h5")
    with (out/"summary.json").open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    out = args.output.resolve()
    if out.exists() or out.parent != RUNS:
        parser.error("Use a fresh directory directly under results/synthetic")
    run(out)
