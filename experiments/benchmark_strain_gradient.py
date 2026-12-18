"""Refit TF57 and midlayer row gradients and compare with a thin-aperture estimate."""

import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import h5py
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from dfxmproj2layer.strain import aperture_gradient, fit_strain_rows
from dfxmproj2layer.scan import object_pixel_um


def fit_product(path, strain_key, spectrum_key, reference_key, *, energy_first=False):
    with h5py.File(path, "r") as product:
        strain = product[strain_key][:]
        spectrum = product[spectrum_key][:]
        angles = product["ccmth_deg"][:]
        reference = float(product.attrs[reference_key])
    if energy_first:
        spectrum = np.moveaxis(spectrum, 0, -1)
    total = spectrum.sum(axis=2)
    valid = np.isfinite(strain)
    baseline = fit_strain_rows(strain)
    low_ends = (spectrum[:, :, 0] + spectrum[:, :, -1]) / np.maximum(total, 1) < 0.02
    bright = total >= np.nanmedian(total[valid])
    interior = spectrum[:, :, 1:-1]
    clipped_com = (interior @ angles[1:-1]) / np.maximum(1, interior.sum(axis=2))
    clipped = 1e6 * np.deg2rad(clipped_com - reference) / np.tan(np.deg2rad(reference))
    result = {
        "slope_microstrain_per_saved_pixel": baseline.slope,
        "valid_bins": int(valid.sum()),
        "fit_rows": len(baseline.row),
        "span_saved_pixels": float(np.ptp(baseline.row)),
        "fitted_change_microstrain": float(baseline.slope * np.ptp(baseline.row)),
        "median_absolute_residual_microstrain": float(np.median(abs(baseline.median - baseline.slope * baseline.row - baseline.intercept))),
        "ccmth_reference_deg": reference,
        "low_end_intensity_slope": fit_strain_rows(np.where(low_ends, strain, np.nan)).slope,
        "brighter_half_slope": fit_strain_rows(np.where(bright, strain, np.nan)).slope,
        "clipped_centroid_slope": fit_strain_rows(np.where(valid, clipped, np.nan)).slope,
    }
    return baseline, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Project-local directory holding the preserved products")
    parser.add_argument("output", type=Path, help="Existing output directory under results/")
    args = parser.parse_args()
    projection, midlayer, inventory = [
        (args.data / path).resolve()
        for path in ("tf57/TF57_DARLING.h5", "midlayer/midlayer.h5", "tf57_match/inventory.csv")
    ]
    out = args.output.resolve()
    if not all(p.is_relative_to(ROOT / "data") for p in (projection, midlayer, inventory)):
        parser.error("Use inputs under the workspace data directory")
    if not out.is_relative_to(ROOT / "results") or not out.is_dir():
        parser.error("Use an existing directory under the workspace results directory")
    names = ("strain_gradient.json", "strain_gradient.png")
    if any((out / name).exists() for name in names):
        parser.error("Use a fresh output directory")

    tf_fit, tf = fit_product(projection, "interior_microstrain", "ccmth_profile", "reference_ccmth_deg")
    mid_fit, mid = fit_product(midlayer, "relative_microstrain", "zsums", "reference_deg", energy_first=True)
    with inventory.open(newline="", encoding="utf-8") as stream:
        geometry = next(csv.DictReader(stream))
    if geometry["scan"] != "8.1":
        raise ValueError("Expected TF57 projection geometry in the first inventory row")
    distance = float(geometry["obx"])
    pitch = object_pixel_um(float(geometry["pitch_um"]), int(geometry["binning"]),
                            float(geometry["optic"]), float(geometry["mainx"]), distance)
    two_theta = float(geometry["obpitch"])
    prediction = aperture_gradient(pitch, distance, two_theta)
    required_angle = 2 * np.tan(np.deg2rad(two_theta / 2)) * abs(tf_fit.slope * np.ptp(tf_fit.row)) * 1e-6
    report = {
        "tf57": tf,
        "midlayer": mid,
        "aperture": {
            "tf57_object_pitch_um_per_saved_pixel": pitch,
            "assumed_pupil_distance_mm": distance,
            "obpitch_as_two_theta_deg": two_theta,
            "predicted_magnitude_microstrain_per_saved_pixel": prediction,
            "measured_over_predicted_magnitude": abs(tf_fit.slope) / prediction,
            "required_full_angle_shift_deg_over_tf57_span": float(np.rad2deg(required_angle)),
            "predicted_full_angle_shift_deg_over_tf57_span": float(np.rad2deg(pitch * np.ptp(tf_fit.row) / (1000 * distance))),
            "midlayer_aperture_model": "TF57 aperture geometry was not applied to the midlayer",
        },
    }
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.9))
    fig.suptitle("CuAlMn strain gradients across detector rows", x=0.08, ha="left", fontsize=17)
    for ax, title, fit in zip(axes, ("TF57 projection", "Midlayer"), (tf_fit, mid_fit)):
        ax.scatter(fit.row, fit.median, s=9, color="#157e83", label="Row medians")
        ax.plot(fit.row, fit.intercept + fit.slope * fit.row, color="#a12830",
                label=f"Theil–Sen fit  {fit.slope:+.3f} µε/px")
        if fit is tf_fit:
            center = fit.row.mean()
            ax.plot(fit.row, fit.intercept + fit.slope * center - prediction * (fit.row - center),
                    "--", color="#354c78", label=f"Aperture slope  −{prediction:.3f} µε/px")
        ax.set(title=title, xlabel="Saved detector row (pixels)", ylabel="Relative strain (µε)")
        ax.grid(alpha=.2)
        ax.legend(loc="best", fontsize=8)
    fig.text(.08, .027, "Panels use different vertical scales. The aperture line assumes the observed slope direction and is centered on the TF57 fit.", fontsize=8)
    fig.tight_layout(rect=(0, .07, 1, .92))
    with (out / names[1]).open("xb") as stream:
        fig.savefig(stream, format="png", dpi=180)
    plt.close(fig)
    with (out / names[0]).open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
