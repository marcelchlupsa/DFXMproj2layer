"""Stage 3C blind fits. Simulation and oracle are kept outside the estimator."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter, shift

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s05_noise import RUNS, digest, identity, save
from build_grain_cube import SRC
from dfxmproj2layer.blind import FLANK, MODELS, STATES, infer, label, nnls

SEED, REPEATS = 30917, 8


def inputs(out):
    hashes = {}
    def verified(path, expected):
        value = digest(path)
        if value != expected:
            raise ValueError(path)
        hashes[str(path.relative_to(RUNS))] = value
        return path
    def meta(folder, name):
        path = folder / name
        hashes[str(path.relative_to(RUNS))] = digest(path)
        return json.loads(path.read_text())
    a, s, c = [RUNS / v for v in ("3a-1x1-v1", "3b2-v1", "3b5-v1")]
    old = meta(a, "summary.json")
    slab = meta(s, "summary.json")
    cube = meta(c, "row.json")
    geometry = meta(c, "geometry.json")
    if cube["geometry"] != digest(c / "geometry.json"):
        raise ValueError("Changed geometry header")
    with h5py.File(verified(out / "noise.h5", meta(out, "noise.json")["outputs"]["noise.h5"])) as f:
        noise = f["background"][:].astype(float) / f["scan-1/bin4"].attrs["sigma"]
    with h5py.File(verified(c / "grains.h5", geometry["sha256"])) as f:
        seeds = f["seeds_um"][:]
    with np.load(verified(c / "row.npz", cube["outputs"]["row.npz"])) as z:
        row = dict(z)
    with h5py.File(verified(s / "projection.h5", slab["projection_sha256"])) as f:
        grid = f["phi_mu_deg"][:]
        np.testing.assert_array_equal(grid, row["phi_mu_deg"])
        mask = f["common"][:].reshape(grid.shape[1:])
        x, chord = f["x_um"][:], f["g0/chords_um"][:]
        bases = {k: v[:].reshape(2, *mask.shape) for k, v in f["profiles"].items()}
        with np.load(verified(a / "profiles.npz", old["outputs"]["profiles.npz"])) as z:
            np.testing.assert_array_equal(mask.ravel(), z["common"])
            for key, alias in [("close", "blend"), ("resolved", "resolved")]:
                np.testing.assert_allclose(f[f"g0/r1/{key}/intensity"][10:51] / 100,
                                           z[alias+"_mixtures"], atol=1e-12, rtol=0)
        for k, basis in bases.items():
            for i, ratio in enumerate(slab["ratios"]):
                np.testing.assert_allclose((chord * [1, ratio]) @ basis.reshape(2, -1),
                                           f[f"g0/r{i}/{k}/intensity"][:], atol=1e-10, rtol=0)
    check = check_rays(row, seeds, geometry["beta_deg"])
    print("Ray check", check, flush=True)
    return hashes, check, noise, grid, (x, chord, bases, mask, row)


def check_rays(row, seeds, angle):
    # Independent midpoint quadrature of the continuous nearest-seed model.
    beta = np.deg2rad(angle)
    d = (np.arange(50000) + .5) * .002 - 50
    u = row["u_um"]
    ids = np.flatnonzero((u == 0) | (u == 8) | ((u >= 16) & (u <= 30)))
    samples = []
    for i in ids:
        dist = ((d[:, None] - seeds[:, 0])**2 + (u[i] - seeds[:, 1])**2 +
                (d[:, None] * np.tan(beta) - seeds[:, 2])**2)
        samples.append(np.bincount(dist.argmin(1), minlength=len(seeds)) * .002 / np.cos(beta))
    samples = np.stack(samples)
    error = abs(samples - row["lengths_um"][ids]).max()
    assert error < .005
    assert samples[0, 0] > 0 and samples[0, 9] == 0
    assert np.all(samples[2:, 0] == 0) and np.all(samples[2:, 9] > 0)
    i = ids[1]
    pair = row["lengths_um"][i, [0, 9], None, None] * row["profiles"][[0, 9]]
    counts = label(np.stack([pair.sum(0), row["intensity"][i]])).max((1, 2))
    np.testing.assert_array_equal(counts, [1, 4])
    return dict(rays=len(ids), max_um=error, at0=row["lengths_um"][ids[0], 0],
                at8=row["lengths_um"][i, [0, 9]], min9=samples[2:, 9].min(), counts=counts)


def cases(x, chord, bases, mask, row):
    for key in [*bases, "half", "twice", "gradient", "pure", "broad", "shoulder"]:
        base = bases.get(key, bases["close"])
        shapes = np.repeat(base[None], len(x), axis=0)
        w = chord * [1., dict(half=.5, twice=2.).get(key, 1.)]
        # Adversarial negative controls keep both training flanks available.
        if key in ("pure", "broad", "shoulder"):
            w[FLANK:-FLANK] = [100., 0.]
        for i in range(FLANK, len(x) - FLANK):
            if key == "broad":
                shapes[i, 0] = gaussian_filter(base[0], .65, mode="constant")
            if key == "shoulder":
                shapes[i, 0] = .72 * base[0] + .28 * shift(base[0], (.5, -1.5), order=1)
            if key == "gradient":
                shapes[i] = shift(base, (0, 0, .04 * x[i]), order=1)
        shapes *= mask
        shapes /= shapes.sum((2, 3), keepdims=True)
        image = np.einsum("ij,ijkl->ikl", w, shapes)
        yield key, x, mask, base, shapes, w, image
    sel = (row["u_um"] >= -2) & (row["u_um"] <= 30)
    base = row["profiles"][[0, 9]]
    yield ("cube", row["u_um"][sel], np.ones_like(mask), base,
           np.repeat(base[None], sel.sum(), axis=0), row["lengths_um"][sel][:, [0, 9]],
           row["intensity"][sel])


def store(group, **fields):
    for name, data in fields.items():
        arr = np.asarray(data)
        group.create_dataset(name, data=arr, compression="lzf" if arr.size > 512 else None)


def run(out):
    if out.parent != RUNS or not out.is_dir():
        raise ValueError("Expected local synthetic run with verified noise product")
    hashes, check, noise, grid, args = inputs(out)
    rng = np.random.default_rng(SEED)
    draws = np.array([rng.permutation(len(noise)) for _ in range(REPEATS)])
    result = out / "blind.h5"
    with h5py.File(result, "x") as f:
        f.attrs.update(schema="projection-blind-1", models=MODELS, states=STATES,
                       units="projection background sigma, degrees, micrometres")
        f["phi_mu_deg"] = grid
        for key, x, valid, base, shapes, weights, image in cases(*args):
            g = f.create_group(key)
            store(g, x=x, valid=valid)
            centers = shapes.reshape(len(x), 2, -1) @ grid.reshape(2, -1).T
            store(g.create_group("truth"), centers=centers, weights=weights, base=base, image=image)
            for snr in (12, 35):
                # Set by brightest noiseless cell in the entire row.
                scale = snr / image.max()
                for rep, indices in enumerate(draws[:, :len(x)]):
                    trial = g.create_group(f"s{snr}/r{rep}")
                    trial.attrs["scale"] = scale
                    y = scale * image + noise[indices]
                    store(trial.create_group("observations"), signed=y, trace=indices)
                    for cut in (3, 6):
                        h = trial.create_group(f"t{cut}")
                        fit = infer(y, grid, valid, cut)
                        native = {k: fit.pop(k) for k in ("labels", "links", "domains", "winners",
                                                          "native_centers") if k in fit}
                        store(h.create_group("native"), **native)
                        store(h.create_group("inference"), **fit)
                        if "roi" not in fit:
                            print("Abstain", h.name, flush=True)
                            continue
                        # Same cells and data as the blind alternatives. Fixed shapes only.
                        roi = fit["roi"]
                        oracle = nnls(y[:, roi], base[:, roi][None])[0][:, 0]
                        store(h.create_group("control"), oracle=oracle)
            print(key, flush=True)
    save(out / "blind.json", dict(**identity(), parents=hashes, rays=check, seed=SEED,
         repeats=REPEATS, sha256=digest(result), code={p.name: digest(p) for p in
         (Path(__file__).resolve(), SRC/"blind.py", Path(__file__).with_name("s05_noise.py").resolve())}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    run(parser.parse_args().run.resolve(strict=True))
