"""Strain row fits and a centered-aperture estimate for TF57."""

from dataclasses import dataclass

import numpy as np
from scipy.stats import theilslopes


@dataclass(frozen=True)
class RowFit:
    slope: float
    intercept: float
    row: np.ndarray
    median: np.ndarray


def fit_strain_rows(image, *, binning=4, minimum_valid=15) -> RowFit:
    """Fit row medians in saved detector coordinates, increasing downward."""
    valid = np.isfinite(image).sum(axis=1) >= minimum_valid
    rows = np.flatnonzero(valid) * binning + (binning - 1) / 2
    if len(rows) < 2:
        raise ValueError("At least two supported rows are required")
    medians = np.nanmedian(np.where(np.isfinite(image[valid]), image[valid], np.nan), axis=1)
    slope, intercept, *_ = theilslopes(medians, rows, method="joint")
    return RowFit(float(slope), float(intercept), rows, medians)


def aperture_gradient(pixel_um: float, distance_mm: float, two_theta_deg: float) -> float:
    """Magnitude in microstrain per saved pixel for a centered thin aperture."""
    if not (pixel_um > 0 and distance_mm > 0 and 0 < two_theta_deg < 180):
        raise ValueError("Expected positive pitch and distance, and 0 < 2theta < 180 degrees")
    # For a uniform lattice, d(lambda)/lambda = cot(theta) * d(2theta)/2.
    # The small-angle chief-ray shift per pixel is object-plane pitch / distance.
    return float(1e6 * pixel_um / (1000 * distance_mm) / (2 * np.tan(np.deg2rad(two_theta_deg / 2))))
