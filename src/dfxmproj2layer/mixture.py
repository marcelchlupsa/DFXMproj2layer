"""Two fixed angular profiles. Columns address the flattened measured motor grid."""
import numpy as np


def normalize(profiles):
    profiles = np.asarray(profiles, dtype=float)
    if profiles.ndim != 2 or not np.isfinite(profiles).all() or np.any(profiles < 0):
        raise ValueError("Expected finite, nonnegative rows")
    total = profiles.sum(axis=1, keepdims=True)
    if np.any(total <= 0):
        raise ValueError("Empty profile")
    return profiles / total


def mixture(profiles, fraction):
    """Linearly mix by fraction of integrated signal, independent of original gain."""
    pair = normalize(profiles)
    w = np.asarray(fraction, dtype=float)
    if len(pair) != 2 or w.ndim != 1 or not np.all((w >= 0) & (w <= 1)):
        raise ValueError("Expected two profiles and fractions in [0, 1]")
    return np.column_stack([1-w, w]) @ pair


def moments(profiles, motors):
    xy = np.asarray(motors, dtype=float)
    if xy.ndim != 3 or xy.shape[0] != 2 or not np.isfinite(xy).all():
        raise ValueError("Expected finite (phi, mu) grids")
    return normalize(profiles) @ xy.reshape(2, -1).T


def domains(profile, motors, labeler):
    """Return all detected domains in center order, preserving original labels."""
    v = np.asarray(profile, dtype=float).ravel()
    labels, count = labeler(v.reshape(motors.shape[1:]).copy(), loop_outer_dims=False)
    labels = labels.ravel().astype(int)
    if not np.array_equal(labels > 0, v > 0):
        raise ValueError("Label support differs from positive signal")
    rows = np.where(labels[None,:] == np.arange(1,count+1)[:,None], v, 0.)
    centers = moments(rows, motors)
    order = np.lexsort((centers[:,1], centers[:,0]))
    return labels, order+1, rows[order], centers[order]


def winner(scores):
    """Return a zero-based index or None for tied maxima."""
    best = np.flatnonzero(np.isclose(scores, np.max(scores), rtol=1e-12, atol=0.))
    return int(best[0]) if len(best) == 1 else None
