"""Recompute the S05 support criterion from preserved peak assignments."""

from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
from scipy import sparse


@dataclass(frozen=True)
class PeakSupport:
    peak_id: np.ndarray
    eligible: np.ndarray
    brightest: np.ndarray
    supported: np.ndarray
    shared_rate: np.ndarray
    overlap_pairs: int


def read_csr(group):
    return sparse.csr_matrix(
        (group["data"][:], group["indices"][:], group["indptr"][:]),
        shape=tuple(group.attrs["shape"]),
    )


def _row_sum(matrix):
    return np.asarray(matrix.sum(axis=1)).ravel()


def _maximum_cell(matrix):
    return np.asarray(matrix.argmax(axis=1)).ravel()


def supports_peak(near, apex_inside, screened_share, full_share, captured):
    """The historical D21 criterion for one projection peak and one source."""
    return near & apex_inside & (screened_share > 0.10) & (full_share > 0.10) & (captured >= 0.5)


def s05_support(path: Path, exposure_s: float) -> PeakSupport:
    """Apply the D21 rules on the historical bin4 cache, without redetecting peaks."""
    if not np.isfinite(exposure_s) or exposure_s <= 0:
        raise ValueError("Exposure must be finite and positive")
    with h5py.File(path, "r") as handle:
        layers = handle["layers"][:]
        if not handle.attrs["complete"] or not np.array_equal(layers, np.arange(24, 37)):
            raise ValueError("Expected the complete S05 cache for layers 24–36")
        measured = handle["measurement/peaks"][:]
        assigned = read_csr(handle["measurement/native"])
        observed = read_csr(handle["measured"]).toarray()
        prediction = read_csr(handle["prediction"]).toarray()
        mask = handle["train"][:] | handle["test"][:]
        groups = [handle[f"L{i}"] for i in layers]
        sources = np.concatenate([group["peaks"][:] for group in groups])
        angular = sparse.vstack([read_csr(group["angular"]) for group in groups]).tocsr()
        footprint = sparse.vstack([read_csr(group["footprint"]) for group in groups]).tocsc()
    if not np.allclose((footprint.T @ angular).toarray(), prediction):
        raise ValueError("Source footprints and angular assignments do not close")

    pixel = measured["pixel"]
    label = np.full(observed.shape, -1, dtype=np.int32)
    owner, cell = assigned.nonzero()
    label[pixel[owner], cell] = owner
    if not np.array_equal(label >= 0, observed > 0) or not np.allclose(
        assigned.data / exposure_s, observed[pixel[owner], cell]
    ):
        raise ValueError("Measured assignments differ from the saved signal")

    shared_rate = _row_sum(assigned[:, mask]) / exposure_s
    brightest = np.isclose(measured["sample_max"], observed.max(axis=1)[pixel] * exposure_s, rtol=1e-10)
    eligible = (measured["support"] >= 3) & ~measured["edge"] & (shared_rate > 0) & mask[_maximum_cell(assigned)]
    valid_source = (sources["support"] >= 3) & ~sources["edge"] & (_row_sum(angular) > 0)

    f = footprint.tocoo()
    positive = f.data > 0
    src, dst, weight = f.row[positive], f.col[positive], f.data[positive]
    a = angular[src].tocoo()
    owners = label[dst[a.row], a.col]
    shared = (owners >= 0) & (a.data > 0)
    j = a.row[shared]
    overlap = sparse.csr_matrix(
        (weight[j] * a.data[shared], (owners[shared], src[j])),
        shape=(len(measured), len(sources)),
    ).tocoo()
    p, s, power = overlap.row, overlap.col, overlap.data
    separation = np.linalg.norm(measured["center_deg"][p] - sources["center_deg"][s], axis=1)
    near = eligible[p] & valid_source[s] & (separation <= 0.15)
    source_apex_inside = label[pixel[p], _maximum_cell(angular)[s]] == p
    layer = sources["layer"][s].astype(int) - layers[0]
    key = p * len(layers) + layer

    def by_layer(weights):
        return np.bincount(key, weights=weights, minlength=len(measured) * len(layers)).reshape(-1, len(layers))

    full = by_layer(power)
    screened = by_layer(power * near)
    if not np.allclose(full.sum(axis=1), np.bincount(owner, weights=prediction[pixel[owner], cell], minlength=len(measured))):
        raise ValueError("Overlap does not sum to prediction on measured peak support")
    full_share = full[p, layer] / np.maximum(full.sum(axis=1)[p], 1e-20)
    screened_share = screened[p, layer] / np.maximum(screened.sum(axis=1)[p], 1e-20)
    spatial = np.asarray(footprint[s, pixel[p]]).ravel()
    captured = power / (spatial * _row_sum(angular)[s])
    if not np.all((spatial > 0) & (captured <= 1 + 1e-8)):
        raise ValueError("Captured share exceeds its source contribution")
    good = supports_peak(near, source_apex_inside, screened_share, full_share, captured)
    supported = np.bincount(p[good], minlength=len(measured)) > 0
    return PeakSupport(measured["id"], eligible, brightest, supported, shared_rate, len(p))
