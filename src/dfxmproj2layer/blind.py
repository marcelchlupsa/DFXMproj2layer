"""Local two-flank projection experiment. All intensities in background sigma units."""
from itertools import product

from darling.properties import local_max_label
import numpy as np

FLANK = 8
MODELS = ("single", "flexible", "pair", "mobile")
STATES = ("missing", "single", "ambiguous", "two")


def label(y):
    labels, _ = local_max_label(np.ascontiguousarray(y[:, None]), loop_outer_dims=True)
    return labels[:, 0]


def domains(image, labels, grid):
    """Keep DARLING's original positive IDs, including one-cell observations."""
    ids = np.unique(labels[labels > 0])
    for i in ids:
        sel = labels == i
        values = image[sel]
        yield (i, sel.sum(), values.sum(), values.max(), *(grid[:, sel] @ values / values.sum()))


def flanks(y, grid, valid):
    ends = np.stack([y[:FLANK], y[-FLANK:]])
    mean = np.sort(ends, axis=1)[:, 1:-1].mean(1)
    clean = np.where(valid & (mean >= 3.5 / np.sqrt(FLANK)), mean, 0.)
    labs = label(clean)
    choices = []
    for im, lab in zip(clean, labs):
        row = [d for d in domains(im, lab, grid) if d[1] >= 3]
        if not row:
            return None
        choices.append([d for d in row if d[2] >= .2 * max(a[2] for a in row)])
    distances = np.array([[np.linalg.norm(np.subtract(l[4:], r[4:]))
                           for r in choices[1]] for l in choices[0]])
    # Remove populations already coincident on both sides.
    distances[(distances.min(1) < .14), :] = np.inf
    common = [any(np.linalg.norm(np.subtract(l[4:], r[4:])) < .14
                  for l in choices[0]) for r in choices[1]]
    distances[:, common] = np.inf
    if not np.isfinite(distances.min()):
        return None
    pair = np.unravel_index(distances.argmin(), distances.shape)
    ids = [row[i][0] for i, row in zip(pair, choices)]
    templates = clean * (labs == np.array(ids)[:, None, None])
    return templates / templates.sum((1, 2), keepdims=True), clean, labs, ids


def variants(templates, grid, valid):
    """Conservative sub-cell transport. Only the two measured axis directions."""
    bank = [templates]
    for axis in (0, 1):
        for step in (-1, 1):
            dim = axis + 1
            span = abs(np.roll(grid[axis], -step, axis) - grid[axis])
            fraction = np.minimum(.05 / np.maximum(span, 1e-9), 1.)
            edge = [slice(None)] * 2
            edge[axis] = -1 if step == 1 else 0
            fraction[tuple(edge)] = 0.
            moved = templates * fraction
            bank.append(templates - moved + np.roll(moved, step, dim))
    bank.append(np.mean(bank[1:5], axis=0))
    # Include shoulders along mu and a symmetric broader single peak.
    for direction in (-1, 1):
        shifted = np.roll(templates, direction, axis=2)
        shifted[:, :, 0 if direction == 1 else -1] = 0.
        bank.append(.7 * templates + .3 * shifted)
    bank.append((bank[-2] + bank[-1]) / 2)
    profiles = np.stack(bank, axis=1) * valid
    return profiles / profiles.sum((2, 3), keepdims=True)


def nnls(y, design):
    """Batch exact NNLS on two columns, also allowing one empty column.

    y is sites x cells, design is alternatives x 2 x cells.
    """
    gram = design @ design.transpose(0, 2, 1)
    aa, ab, bb = gram[:, 0, 0], gram[:, 0, 1], gram[:, 1, 1]
    dot = (y @ design.reshape(-1, y.shape[1]).T).reshape(len(y), -1, 2)
    a, b = dot.transpose(2, 0, 1)
    det = aa * bb - ab**2
    interior = np.stack([a * bb - b * ab, b * aa - a * ab], axis=2)
    feasible = (det > 1e-12) & (interior.min(2) >= 0)
    weights = dot.clip(min=0) / np.maximum(np.stack([aa, bb], 1), 1e-20)
    active = np.argmax(weights * dot, axis=2)
    weights *= active[:, :, None] == np.arange(2)
    weights[feasible] = (interior / np.maximum(det, 1e-12)[None, :, None])[feasible]
    return weights, (weights * dot).sum(2)


def compare(y, bank, folds):
    n = len(y)
    groups = [[(0, -1), (-1, 0)],
              [pair for k in range(bank.shape[1]) for pair in [(k, -1), (-1, k)]],
              [(0, 0)], list(product(range(5), repeat=2))]
    pairs = np.array(sum(groups, []))
    padded = np.pad(bank, ((0, 0), (0, 1), (0, 0)))
    design = padded[np.arange(2), pairs]
    bounds = np.cumsum([0] + list(map(len, groups)))
    rows = np.arange(n)[:, None]
    def best(selector):
        weights, gain = nnls(y[:, selector], design[:, :, selector])
        index = np.stack([gain[:, i:j].argmax(1) + i for i, j in zip(bounds, bounds[1:])], 1)
        w = weights[rows, index]
        return w, index, y[:, None] - (w[..., None] * design[index]).sum(2)
    weights, index, residual = best(np.ones(y.shape[1], bool))
    cv = np.zeros(index.shape)
    for fold in np.unique(folds):
        test = folds == fold
        _, _, err = best(~test)
        cv += (err[:, :, test]**2).sum(2)
    return dict(weights=weights, variants=pairs[index], residual=residual,
                rss=(residual**2).sum(2), cv=cv)


def native(cut, grid, labels, anchors):
    """Global whole-profile COM, global winners and two local linked domains."""
    linked = np.zeros((len(cut), 2, 6))
    winners = np.full((len(cut), 2), -1, int)
    centers = np.full((len(cut), 3, 2), np.nan)
    radius = min(.16, np.linalg.norm(anchors[0] - anchors[1]) / 2)
    records = []
    for i, (im, lab) in enumerate(zip(cut, labels)):
        if im.sum() > 0:
            centers[i, 0] = grid.reshape(2, -1) @ im.ravel() / im.sum()
        d = np.asarray(list(domains(im, lab, grid)))
        if not len(d):
            continue
        records.extend([[i, *r] for r in d])
        for j in range(2):
            win = d[d[:, 2+j] == d[:, 2+j].max()]
            if len(win) == 1:
                winners[i, j] = int(win[0, 0])
                centers[i, j+1] = win[0, 4:]
            else:
                winners[i, j] = 0
        for j, center in enumerate(anchors):
            dist = np.linalg.norm(d[:, 4:] - center, axis=1)
            match = (d[:, 1] >= 3) & (dist < radius)
            if match.sum() == 1:
                linked[i, j] = d[match][0]
    return dict(domains=np.asarray(records).reshape(-1, 7), links=linked,
                winners=winners, native_centers=centers)


def infer(y, grid, valid, threshold):
    """Row order and measured signed maps only. Never impute thresholded zeros."""
    if len(y) <= 2 * FLANK or y.shape[1:] != valid.shape or grid.shape != (2, *valid.shape):
        raise ValueError("Invalid row or motor grid")
    if not np.isfinite(y[:, valid]).all():
        raise ValueError("Missing intensities inside mask")
    cut = np.where(valid & (y >= threshold), y, 0.)
    labels = label(cut)
    found = flanks(y, grid, valid)
    if found is None:
        return dict(labels=labels, state=np.full(len(y), 2), anchor_failure=True)
    templates, clean, flank_labels, ids = found
    anchors = templates.reshape(2, -1) @ grid.reshape(2, -1).T
    delta = grid[None] - anchors[:, :, None, None]
    roi = valid & ((np.linalg.norm(delta, axis=1).min(0) <= .36) | (templates.sum(0) > 0))
    bank = variants(templates, grid, valid)
    ids1, ids2 = np.where(roi)
    fit = compare(y[:, roi], bank[:, :, roi], (ids1 + 2 * ids2) % 4)
    cv, rss = fit["cv"], fit["rss"]
    single = (cv[:, 1] + 4 < cv[:, 0]).astype(int)
    double = 2 + (cv[:, 3] + 8 < cv[:, 2]).astype(int)
    i = np.arange(len(y))
    gain = cv[i, single] - cv[i, double]
    cost = rss[:, 1] - rss[i, double]
    # Require evidence against even the best in-sample flexible single.
    selected = np.where(gain > 12, double, single)
    state = np.where(gain <= 0, 1, 2)
    state[(gain > 12) & (cost > 12)] = 3
    state[~cut[:, roi].any(1)] = 0
    weights = fit["weights"][i, selected]
    state[(state == 3) & (weights.min(1) <= 0)] = 2
    which = fit["variants"][i, selected]
    centers = bank.reshape(2, bank.shape[1], -1) @ grid.reshape(2, -1).T
    fitted = centers[np.arange(2), which]
    fitted[weights == 0] = np.nan
    return dict(**fit, **native(cut, grid, labels, anchors), labels=labels,
                anchors=anchors, flank_images=clean, flank_labels=flank_labels,
                anchor_ids=ids, bank=bank, roi=roi, state=state, gain=gain,
                selected=selected, coefficients=weights, fitted=fitted)


def crossings(x, diff, eligible):
    """Describe rank evidence on connected support. Never bridge a missing site."""
    ok = eligible & np.isfinite(diff)
    ties = np.flatnonzero(ok & (diff == 0))
    changes = np.flatnonzero(ok[:-1] & ok[1:] & (diff[:-1] * diff[1:] < 0))
    roots = x[changes] - diff[changes] * np.diff(x)[changes] / np.diff(diff)[changes]
    runs = int(np.sum(ok & ~np.r_[False, ok[:-1]]))
    tie_runs = int(np.sum(np.diff(np.r_[-2, ties]) > 1))
    return dict(ties=x[ties], crossings=roots, missing=x[~ok], runs=runs,
                disconnected=runs > 1, competing=len(roots) + tie_runs > 1)
