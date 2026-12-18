"""Read the sparse signal and motor metadata saved by the TF57 workflow."""

from pathlib import Path

import h5py
import numpy as np
from scipy import sparse


def read_sparse_scan(metadata_path: Path, signal_path: Path):
    """Return signal CSR, stacked (phi, mu_center) grids in degrees, and median exposure in seconds.

    Signal rows follow the motor grids flattened in C order. Signal columns
    retain the flattened detector order. The reader leaves values, order and
    support unchanged.
    """
    with h5py.File(metadata_path, "r") as metadata:
        arrays = []
        for field in ("phi", "mu_center", "sec"):
            if not isinstance(metadata.get(field, getlink=True), h5py.HardLink):
                raise ValueError(f"{field} must be a local HDF5 dataset")
            dataset = metadata[field]
            if not isinstance(dataset, h5py.Dataset) or dataset.is_virtual or dataset.external:
                raise ValueError(f"{field} must be a local HDF5 dataset")
            arrays.append(dataset[:])
    phi, mu, exposure = arrays
    if phi.ndim != 2 or not phi.size or phi.shape != mu.shape or phi.shape != exposure.shape:
        raise ValueError("Motor and exposure grids must have the same nonempty 2D shape")
    if not all(np.isfinite(values).all() for values in (phi, mu, exposure)) or (exposure <= 0).any():
        raise ValueError("Motor positions must be finite and exposure must be finite and positive")

    signal = sparse.load_npz(signal_path)
    if signal.format != "csr" or signal.ndim != 2 or signal.shape[0] != phi.size:
        raise ValueError("Signal must be a CSR matrix with one row per angular setting")
    return signal, np.stack((phi, mu)), np.median(exposure)


def angular_centroids(signal, motors):
    """Intensity-weighted angular centers per detector bin, with NaN for empty bins."""
    if signal.shape[0] != np.prod(motors.shape[1:]):
        raise ValueError("Signal rows must match the measured motor grid")
    counts = np.asarray(signal.sum(axis=0, dtype=np.float64)).ravel()
    weighted = signal.T @ motors.reshape(motors.shape[0], -1).astype(np.float64).T
    centers = np.full(weighted.shape, np.nan)
    np.divide(weighted, counts[:, None], out=centers, where=counts[:, None] > 0)
    return centers, counts


def object_pixel_um(detector_pitch_um, hardware_binning, optic, mainx_mm, obx_mm):
    """Object-plane pitch per saved detector pixel under the historical TF57 geometry."""
    magnification = optic * (abs(mainx_mm) - obx_mm) / obx_mm
    return detector_pitch_um * hardware_binning / magnification
