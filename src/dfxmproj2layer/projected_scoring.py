"""Projected references and one-to-one scores. Never imported by tracking."""
from dataclasses import dataclass
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

from .benchmark_scoring import weighted_match


@dataclass(frozen=True)
class LayerDeposits:
    """Sparse forward deposits on the projection grid, reserved for future scoring.

    One row per measured observation, sheet and overlapping detector footprint.
    Multiple deposits at the same pixel are additive only within an identity.
    """
    sheet_id: np.ndarray
    sheet_um: np.ndarray
    observation_id: np.ndarray
    domain_id: np.ndarray
    ray: np.ndarray
    phi_mu_deg: np.ndarray
    weight: np.ndarray
    uncertainty_um: np.ndarray
    usable: np.ndarray
    split: np.ndarray

    def reference(self, role, nrays):
        if role not in {"calibration", "validation"}:
            raise ValueError("Use one reference role at a time")
        if np.intersect1d(self.sheet_id[self.split == "calibration"],
                          self.sheet_id[self.split == "validation"]).size:
            raise ValueError("Sheet leakage")
        if (self.phi_mu_deg.shape != (len(self.ray), 2) or np.any(self.weight < 0)
                or not np.isfinite(self.weight).all()):
            raise ValueError("Expected numerical angles and nonnegative deposits")
        keep = self.usable & (self.split == role) & (self.weight > 0)
        ids, col = np.unique(self.domain_id[keep], return_inverse=True)
        return ids, sparse.csr_matrix((self.weight[keep], (self.ray[keep], col)),
                                      shape=(nrays, len(ids)))


def identify(obs, support, centers, tolerance=.10):
    """Explicit ambiguity for any observation compatible with multiple parents."""
    err = np.full(len(obs.ray), np.inf)
    population = np.full(len(err), -1)
    choices = np.zeros(len(err), int)
    for k, center in enumerate(centers):
        distance = np.linalg.norm(obs.angle-center, axis=1)
        hit = obs.eligible & support[obs.ray, k] & (distance <= tolerance)
        population[hit] = k
        err[hit] = distance[hit]
        choices += hit
    population[choices > 1] = -2
    valid = np.flatnonzero(population >= 0)
    key = obs.ray[valid]*len(centers)+population[valid]
    order = np.lexsort((err[valid], key))
    first = np.unique(key[order], return_index=True)[1]
    best = valid[order[first]]
    index = np.full(support.shape, -1)
    index[obs.ray[best], population[best]] = best
    population[valid[~np.isin(valid, best)]] = -3
    return population, index, err


def boundary_distance(a, b, u, v):
    """Symmetric nearest exposed face midpoint errors, including field edges."""
    def faces(mask):
        z = mask.reshape(len(v), len(u))
        points = []
        for axis, pitch in enumerate((v[1]-v[0], u[1]-u[0])):
            pad = [(0, 0), (0, 0)]
            pad[axis] = (1, 1)
            y, x = np.nonzero(np.diff(np.pad(z, pad), axis=axis))
            points.append(np.c_[u[0]+x*(u[1]-u[0])-(axis == 1)*pitch/2,
                                v[0]+y*(v[1]-v[0])-(axis == 0)*pitch/2])
        return np.vstack(points)
    if not a.any() or not b.any():
        return np.nan, np.nan
    x, y = faces(a), faces(b)
    error = np.r_[cKDTree(x).query(y)[0], cKDTree(y).query(x)[0]]
    return error.mean(), np.percentile(error, 95)


def ratio(a, b):
    return a/b if b else np.nan


def correspondence(mask, ray, group, identity):
    """Spatial and identity-aware objectives. Penalize whole masks in both unions."""
    keep = group >= 0
    ids, first, inv = np.unique(group[keep], return_index=True, return_inverse=True)
    order = first.argsort()
    ids = ids[order]
    cols = order.argsort()[inv.ravel()]
    rc = ray[keep]
    tracks = sparse.csr_matrix((np.ones(len(cols)), (rc, cols)), shape=(len(mask), len(ids)))
    if tracks.nnz != len(cols):
        raise ValueError("Duplicate track membership at one site")
    area = mask.sum(0)
    predicted = np.bincount(cols, minlength=len(ids))
    intersection = (tracks.T @ mask).T
    assigned = identity[keep]
    correct = np.zeros_like(intersection)
    use = assigned >= 0
    np.add.at(correct, (assigned[use], cols[use]), 1)
    if np.any(correct > intersection):
        raise ValueError("Scored observation outside reference")
    spatial, iou, union = weighted_match(intersection, area, predicted, area)
    quality = np.divide(correct, union, out=np.zeros_like(intersection), where=union > 0)
    # Using the full geometric union, even for wrong-angle sites inside the mask.
    from scipy.optimize import linear_sum_assignment
    a, b = linear_sum_assignment(area[:, None]*quality, maximize=True)
    match = np.full(len(area), -1)
    good = quality[a, b] > 0
    match[a[good]] = b[good]
    aligned = np.full(len(group), -1)
    inverse = np.full(len(ids), -1)
    inverse[b[good]] = a[good]
    aligned[keep] = inverse[cols]
    parts = (correct > 0) & (correct >= area[:, None]*.05)
    merges = (correct > 0) & (correct >= predicted*.05)
    rows = []
    for k, j in enumerate(match):
        x = correct[k, j] if j >= 0 else 0
        y = predicted[j] if j >= 0 else 0
        m = spatial[k]
        rows.append(dict(parent=k, track=ids[j] if j >= 0 else -1, true=area[k], called=y, tp=x,
                         iou=quality[k, j] if j >= 0 else 0,
                         spatial=iou[k, m] if m >= 0 else 0,
                         spatial_track=ids[m] if m >= 0 else -1,
                         fragments=parts[k].sum(), pieces=(correct[k] > 0).sum(),
                         precision=ratio(x, y), recall=ratio(x, area[k]), dice=ratio(2*x, y+area[k])))
    return rows, aligned, dict(tracks=len(ids), fragmented=(parts.sum(1) > 1).sum(),
                               merged=(merges.sum(0) > 1).sum(),
                               any_fragment=((correct > 0).sum(1) > 1).sum(),
                               any_merge=((correct > 0).sum(0) > 1).sum())


def piece_support(labels, n):
    mask = np.zeros((len(labels), n), bool)
    r, d = np.nonzero(labels >= 0)
    mask[r, labels[r, d]] = True
    return mask


def reference_links(index, shape, axis, stride=1):
    """Endpoint pairs, including sites missed at either end. Axis 0 U, 1 v."""
    cube = index.reshape(*shape, -1)
    x = np.moveaxis(cube, 1-axis, 0)
    return x[:-stride], x[stride:]
