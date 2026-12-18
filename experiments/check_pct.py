"""Check exported coordinates and compare contrast on shared reconstruction coverage."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import h5py
import matplotlib
import numpy as np
import scipy
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    with path.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def check(run):
    summary = json.loads((run/"registration.json").read_text())
    tomo = np.load(run/"tomo3.npy", mmap_mode="r")
    interpolator = RegularGridInterpolator(
        tuple(np.arange(n)+1 for n in tomo.shape), tomo,
        bounds_error=False, fill_value=np.nan)
    keys = ["original_extended", "fixed_pitch", "image_refined"]
    common = []
    max_error = 0.
    with h5py.File(run/"registered.h5", "r") as f:
        layers = f["reserved_layers_one_based"][:]
        for index, key in enumerate(keys):
            dataset = f[key]
            transform = dataset.attrs["T"]
            np.testing.assert_array_equal(transform, summary["transforms"][index])
            # Sample every section, independently computing one-based center coordinates.
            k, i, j = np.mgrid[:48, :201:19, :501:37]
            points = np.stack([j+1, (i+.5)*649/201+.5, (k+.5)*522/48+.5,
                               np.ones_like(k)], axis=-1)
            xyz = points @ np.linalg.inv(transform)
            expected = interpolator(xyz[..., [1,0,2]] + [0,0,349])
            actual = dataset[:, ::19, ::37]
            np.testing.assert_allclose(actual, expected, atol=1e-5, rtol=1e-6)
            max_error = max(max_error, float(np.nanmax(np.abs(actual-expected))))
            if index == 0:
                expected[(xyz[...,2]<1) | (xyz[...,2]>681)] = np.nan
                np.testing.assert_allclose(f["original_crop"][:, ::19, ::37],
                                           expected, atol=1e-5, rtol=1e-6)
        for k in layers:
            target = f["log_zsum"][k-1]
            values = np.stack([f[key][k-1] for key in keys])
            shared = np.isfinite(values).all(axis=0)
            signal = (values > 17.25) & (values < 42)
            common.append([shared.mean()] + [
                np.corrcoef(target[shared], s[shared])[0,1] for s in signal])
        metrics = f["validation_coverage_and_correlation"][:]
        np.testing.assert_allclose(metrics[1:,:,1].T,
            np.array([e["metrics"] for e in summary["reserved"]])[:,:,0], rtol=0, atol=1e-7)
    paths = [run/name for name in ("points.npz", "arrays.json", "baseline.json",
             "registration.json", "landmarks.csv", "registered.h5", "validation.png", "overlays.png")]
    paths += [ROOT/"src/dfxmproj2layer/registration.py", ROOT/"tests/test_registration.py"]
    paths += [ROOT/"experiments"/(name+"_pct.py") for name in ("replay","refine","export","check")]
    result = dict(versions=[sys.version, np.__version__, scipy.__version__,
                            h5py.__version__, matplotlib.__version__],
                  layers=layers.tolist(), columns=["coverage",*keys],
                  common=common, mean=np.mean(common,axis=0).tolist(),
                  max_abs_reslice_difference=max_error,
                  sha256={str(p.relative_to(ROOT)):digest(p) for p in paths})
    with (run/"checks.json").open("x") as fp:
        json.dump(result,fp,allow_nan=False,indent=2)
    print(result["versions"],result["mean"],max_error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    run = parser.parse_args().run.resolve(strict=True)
    if run.parent != ROOT/"results/pct_registration":
        parser.error("Choose a local registration run")
    check(run)
