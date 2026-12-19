"""Diagnostics for two fixed synthetic angular populations. Distances use phi, mu degrees."""
import numpy as np


def fraction(w, ratio):
    """Invert signal share for known yield ratio B/A. Propagate missing values."""
    w = np.asarray(w, float)
    if not np.isfinite(ratio) or ratio <= 0 or np.any((w < 0) | (w > 1)):
        raise ValueError("Invalid share or scattering ratio")
    return w / (ratio*(1-w) + w)


def crossings(x, signed):
    """Last negative / first positive bracket per row, retaining zero ties."""
    x, y = np.asarray(x), np.asarray(signed)
    if x.ndim != 1 or len(x) != y.shape[-1] or not np.all(np.diff(x) > 0):
        raise ValueError("Expected increasing scan coordinates")
    lo = np.max(np.where(y < 0, x, -np.inf), axis=-1)
    hi = np.min(np.where(y > 0, x, np.inf), axis=-1)
    valid = np.isfinite(lo) & np.isfinite(hi) & (lo < hi)
    return np.where(valid[..., None], np.stack([lo, hi], axis=-1), np.nan)


def extent(x, mask):
    """Bracket a contiguous observed overlap with half-cell edges. Preserve censoring."""
    x, active = np.asarray(x), np.asarray(mask, bool)
    if (x.ndim != 1 or len(x) != active.shape[-1] or len(x) < 2
            or x[1] <= x[0] or not np.allclose(np.diff(x), x[1]-x[0])):
        raise ValueError("Need a uniform increasing scan")
    n = active.sum(-1)
    first = active.argmax(-1)
    last = len(x)-1-active[..., ::-1].argmax(-1)
    valid = (n > 0) & (last-first+1 == n) & (first > 0) & (last < len(x)-1)
    center = (x[first]+x[last])/2
    width = n*(x[1]-x[0])
    return np.where(valid[..., None], np.stack((center, width), axis=-1), np.nan)


def bounds(intervals, positive, thickness):
    """First/last illuminated sheets constrain one continuous segment on a known ray.

    intervals [phase,sheet,row,2] are clipped to the slab. positive is
    [phase,sheet,row,column,component]. Require perfect visibility on intersection.
    """
    spans = np.asarray(intervals, float).transpose(0, 2, 1, 3)
    seen = np.asarray(positive, bool).transpose(0, 2, 1, 3, 4)
    lo, hi = spans[..., 0], spans[..., 1]
    if (lo.shape != seen.shape[:3] or (hi < lo).any() or thickness <= 0
            or np.any(np.diff(spans, axis=2) < 0)):
        raise ValueError("Inconsistent sheet intervals")
    n = seen.sum(2)
    first = seen.argmax(2)
    last = len(spans[0, 0])-1-seen[:, :, ::-1].argmax(2)
    if np.any((n > 0) & (last-first+1 != n)):
        raise ValueError("Disjoint sheet hits violate the single-chord model")
    i, j = np.indices(lo.shape[:2])
    i, j = i[..., None, None], j[..., None, None]
    lower = np.maximum(0., lo[i,j,last]-hi[i,j,first])
    edge = np.full_like(lo[..., :1], thickness/2)
    left = np.concatenate((-edge, hi), axis=-1)
    right = np.concatenate((lo, edge), axis=-1)
    upper = right[i,j,last+1]-left[i,j,first]
    gap = np.maximum(0., (right-left).max(-1))[..., None, None]
    return n, np.where(n > 0, lower, 0.), np.where(n > 0, upper, gap)


def angular_catalog(weights, profiles, grid, labeler):
    """Detect each distinct input once. Preserve native labels on active angular cells."""
    pair = np.asarray(profiles)
    weights = np.asarray(weights)
    if (pair.shape != (2, grid[0].size) or weights.ndim != 2 or weights.shape[1] != 2
            or (weights < 0).any() or (weights.sum(1) <= 0).any()
            or not np.isfinite(weights).all() or not np.allclose(pair.sum(1), 1)):
        raise ValueError("Expected positive mixtures of two unit profiles")
    cells = np.flatnonzero(pair.sum(0))
    motors = grid.reshape(2, -1)[:, cells].T
    pair = pair[:, cells]
    refs = pair @ motors
    gap = np.linalg.norm(refs[1]-refs[0])
    if gap <= 0:
        raise ValueError("Need distinct reference centers")
    values = weights @ pair
    labs = np.empty(values.shape, np.uint8)
    # Consume all nonzero cells before ranking. Batch only the outer pixel axes.
    for k in range(0, len(values), 512):
        block = values[k:k+512]
        images = np.zeros((len(block), 1, grid[0].size))
        images[:, 0, cells] = block
        labels, count = labeler(images.reshape(len(block), 1, *grid.shape[1:]), loop_outer_dims=True)
        if np.any((count < 1) | (count > 2)):
            raise ValueError("Unexpected number of domains for frozen template pair")
        labs[k:k+len(block)] = labels.reshape(len(block), -1)[:, cells]
    np.testing.assert_array_equal(labs > 0, values > 0)
    masks = labs[:, None, :] == np.array([1, 2])[None, :, None]
    signal = masks*values[:, None, :]
    sums = signal.sum(2)
    peaks = signal.max(2)
    centers = (signal @ motors)/np.where(sums > 0, sums, np.nan)[..., None]
    total = weights.sum(1)
    np.testing.assert_allclose(sums.sum(1), total, rtol=1e-12, atol=1e-12)
    # Association uses only distance to the pure end members. Strict open balls
    # exclude midpoint ties. Keep all raw detections even if assignment fails.
    distances = np.linalg.norm(centers[:, :, None, :] - refs, axis=-1)
    inside = distances < gap/2
    unique = (inside.sum(1) == 1) & (inside.sum(2) <= 1).all(1)[:, None]
    ids = np.where(unique, inside.argmax(1)+1, 0)
    linked = (ids > 0).all(1)
    # Independent reference for evaluating associations, using known simulated
    # per-cell contributions. Summing along the domain axis recovers weights.
    mass = (masks @ pair.T)*weights[:, None, :]
    np.testing.assert_allclose(mass.sum(1), weights, rtol=1e-12, atol=1e-12)
    correct = mass[:, 0, 0]+mass[:, 1, 1]
    reversed_mass = mass[:, 0, 1]+mass[:, 1, 0]
    best_b = np.where(np.isclose(correct, reversed_mass, atol=1e-12, rtol=1e-12),
                      0, np.where(correct > reversed_mass, 2, 1))
    count = (sums > 0).sum(1)
    out = dict(cells=cells, labels=labs, centers=centers, references=refs, count=count,
               sums=sums, peaks=peaks, mass=mass, ids=ids, linked=linked,
               best_b=np.where(count == 2, best_b, 0), com=values @ motors/total[:, None])
    for name, scores in [('integral', sums), ('height', peaks)]:
        tie = np.isclose(scores[:, 0], scores[:, 1], atol=1e-12, rtol=1e-12)
        out[name] = np.where(tie, 0, scores.argmax(1)+1)
    return out
