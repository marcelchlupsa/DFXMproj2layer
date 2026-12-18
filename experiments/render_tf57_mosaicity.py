"""Render TF57 redo 8.1 mosaicity from saved signals using Darfix's HSV colour key."""

import argparse
import csv
from importlib.metadata import version
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import h5py
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
from colorstamps import apply_stamp

from dfxmproj2layer.scan import angular_centroids, object_pixel_um, read_sparse_scan


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Project-local directory holding the preserved products")
    parser.add_argument("output", type=Path, help="Existing output directory under results/")
    args = parser.parse_args()
    metadata, signal_path, inventory = [
        (args.data / p).resolve()
        for p in ("tf57/scan08.h5", "tf57/scan08.npz", "tf57_match/inventory.csv")
    ]
    out = args.output.resolve()
    if not all(p.is_relative_to(ROOT / "data") for p in (metadata, signal_path, inventory)):
        parser.error("Use inputs under the workspace data directory")
    if not out.is_relative_to(ROOT / "results") or not out.is_dir():
        parser.error("Use an existing directory under the workspace results directory")
    names = ("tf57_8p1_mosaicity.png", "tf57_8p1_mosaicity.json")
    if any((out / name).exists() for name in names):
        parser.error("Use a fresh output directory")

    signal, motors, exposure = read_sparse_scan(metadata, signal_path)
    with h5py.File(metadata, "r") as scan:
        ccmth = float(scan.attrs["ccmth"])
    with inventory.open(newline="", encoding="utf-8") as stream:
        geometry = next(csv.DictReader(stream))
    if (geometry["scan"] != "8.1" or abs(ccmth - float(geometry["ccmth"])) > 1e-12
            or motors.shape != (2, 41, 40) or signal.shape != (1640, 256**2)):
        raise ValueError("The cache and inventory must describe the selected TF57 redo 8.1 projection")
    if np.any(np.diff(motors[1], axis=1) <= 0) or np.any(np.diff(np.median(motors[0], axis=1)) <= 0):
        raise ValueError("Expected increasing measured mu within rows and increasing phi between rows")
    centers, counts = angular_centroids(signal, motors)
    phi, mu = centers.T.reshape(2, 256, 256)
    valid = counts.reshape(256, 256) > 0
    phi_lim = (float(phi[valid].min()), float(phi[valid].max()))
    mu_lim = (float(mu[valid].min()), float(mu[valid].max()))
    # Darfix 7.1.1 MosaicityData uses the stamp's first array axis for y.
    rgb, stamp = apply_stamp(
        np.where(valid, phi, phi_lim[0]), np.where(valid, mu, mu_lim[0]), "hsv",
        vmin_0=phi_lim[0], vmax_0=phi_lim[1], vmin_1=mu_lim[0], vmax_1=mu_lim[1],
        sat=40, clip="none", l=1000,
    )
    if not np.isfinite(rgb[valid]).all():
        raise ValueError("A valid centroid fell outside its selected colour range")
    rgb[~valid] = 0
    pitch = object_pixel_um(float(geometry["pitch_um"]), int(geometry["binning"]),
                            float(geometry["optic"]), float(geometry["mainx"]), float(geometry["obx"]))
    y, x = np.nonzero(valid)
    x0, x1 = max(0, int(x.min()) - 6), min(256, int(x.max()) + 7)
    y0, y1 = max(0, int(y.min()) - 6), min(256, int(y.max()) + 7)

    fig = plt.figure(figsize=(10.7, 6.5), facecolor="white")
    fig.text(.085, .925, "TF57 redo 8.1 · Mosaicity", fontsize=21, fontweight="bold")
    fig.text(.085, .88, f"Quenched CuAlMn β 110 projection  |  ccmth = {ccmth:.8f}°  |  4 × 4 detector bins",
             color="#34445b", fontsize=11)
    map_ax = fig.add_axes((.08, .16, .56, .66))
    key_ax = fig.add_axes((.70, .37, .24, .37))
    map_ax.imshow(rgb[y0:y1, x0:x1], interpolation="nearest", origin="upper",
                  extent=(4*x0-.5, 4*x1-.5, 4*y1-.5, 4*y0-.5))
    map_ax.set(xlabel="Saved detector column (pixels)", ylabel="Saved detector row (pixels)")
    map_ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    map_ax.yaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
    span = 50 / pitch
    right, bottom = 4*x1 - 14, 4*y1 - 18
    map_ax.plot([right-span, right], [bottom, bottom], color="white", linewidth=3)
    map_ax.text(right-span/2, bottom-9, "50 µm", color="white", ha="center", fontsize=9)
    key_ax.imshow(stamp.cmap, origin="lower", interpolation="nearest", extent=(*mu_lim, *phi_lim), aspect="auto")
    key_ax.set(title="Darfix HSV colour key", xlabel="μ center (°)", ylabel="φ (°)")
    key_ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    key_ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    fig.text(.085, .065, "Colours show intensity-weighted μ–φ centroids. Black pixels have no retained signal.", fontsize=10)
    with (out / names[0]).open("xb") as stream:
        fig.savefig(stream, format="png", dpi=180)
    plt.close(fig)
    report = {
        "scan": "8.1", "ccmth_deg": ccmth, "exposure_s": float(exposure),
        "darfix": version("darfix"), "colorstamps": version("colorstamps"),
        "mu_com_range_deg": mu_lim, "phi_com_range_deg": phi_lim,
        "valid_detector_bins": int(valid.sum()), "saved_pixel_pitch_um": pitch,
        "processing": "Measured per-frame angular centroids of preserved background-suppressed sparse signal",
        "detector_crop_bins": [x0, x1, y0, y1],
        "color_key": "Darfix HSV, sat=40, 1000 samples, valid center-of-mass ranges",
    }
    with (out / names[1]).open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
