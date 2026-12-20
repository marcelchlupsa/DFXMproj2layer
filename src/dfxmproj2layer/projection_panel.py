"""Projection-only local inference. No layer, registration or material inputs."""
from itertools import combinations, product

import numpy as np

from .blind import nnls, variants


def anchors(xy, target, peaks, profiles, positions, grid):
    """Cluster repeated neighboring peaks using only 6-sigma projection domains."""
    distance = np.linalg.norm(positions - xy, axis=1)
    allowed = ((distance > 0) & (distance <= 2.25) & ~peaks["edge"] &
               (peaks["support"] >= 3) &
               (np.linalg.norm(peaks["center_deg"] - target, axis=1) <= .38))
    idx = np.flatnonzero(allowed)
    groups = []
    while len(idx):
        centers = peaks["center_deg"][idx]
        dist = np.linalg.norm(centers[:, None] - centers, axis=2)
        local = dist <= .10
        score = (local @ (1 / distance[idx])) / (1 + np.linalg.norm(centers-target, axis=1)/.2)
        seed = score.argmax()
        group = idx[local[seed]]
        idx = idx[~local[seed]]
        # A repeated observation requires distinct detector sites.
        selected = {}
        for j in group:
            key = peaks["pixel"][j]
            if key not in selected or peaks["assigned_counts"][j] > peaks["assigned_counts"][selected[key]]:
                selected[key] = j
        if len(selected) < 2:
            continue
        ids = np.array(list(selected.values()))
        shapes = profiles[ids].toarray() / peaks["assigned_counts"][ids, None]
        template = np.average(shapes, axis=0, weights=1/distance[ids])
        center = grid @ template
        if all(np.linalg.norm(center-other[0]) >= .16 for other in groups):
            groups.append((center, template, peaks["id"][ids]))
        if len(groups) == 4:
            break
    return groups


def alternatives(bank):
    """Two-column NNLS designs. Index -1 denotes the inactive column."""
    starts = np.arange(len(bank))*bank.shape[1]
    singles = [(i, -1) for i in starts]
    flex = [(i+k, -1) for i in starts for k in range(bank.shape[1])]
    pairs = list(combinations(starts, 2))
    mobile = [(i+a, j+b) for i, j in pairs for a, b in product(range(5), repeat=2)]
    groups = [singles, flex, pairs, mobile] if pairs else [singles, flex]
    ids = np.array(sum(groups, []))
    bounds = np.cumsum([0] + list(map(len, groups)))
    flat = bank.reshape(-1, bank.shape[-1])
    return ids, bounds, np.vstack([flat, np.zeros_like(flat[:1])])[ids]


def fit(y, grid, roi, templates):
    """Fit all sites using one local library. Each fold reselects identities and variants."""
    shape = grid.shape[1:]
    bank = variants(templates.reshape(-1, *shape), grid, np.ones(shape, bool))
    bank = bank.reshape(len(templates), -1, roi.size)
    ids, bounds, design = alternatives(bank[:, :, roi])
    signal = y[:, roi]
    i, j = np.where(roi.reshape(shape))
    folds = (i + 2*j) % 4
    rows = np.arange(len(y))[:, None]

    def solve(use):
        w, gain = nnls(signal[:, use], design[:, :, use])
        idx = np.stack([gain[:, a:b].argmax(1)+a for a, b in zip(bounds, bounds[1:])], 1)
        w = w[rows, idx]
        residual = signal[:, None] - (w[..., None]*design[idx]).sum(2)
        return ids[idx], w, residual

    chosen, weights, residual = solve(np.ones(len(i), bool))
    cvres = np.zeros_like(residual)
    fold_ids, fold_w = [], []
    for k in range(4):
        mask = folds == k
        selected, w, err = solve(~mask)
        cvres[:, :, mask] = err[:, :, mask]
        fold_ids.append(selected)
        fold_w.append(w)
    cv = (cvres**2).sum(2)
    rss = (residual**2).sum(2)
    single = (cv[:, 1]+4 < cv[:, 0]).astype(int)
    row = np.arange(len(y))
    champion = single.copy()
    state = np.full(len(y), "one_anchor", dtype="U12")
    gain = np.full(len(y), np.nan)
    stable = np.zeros(len(y), int)
    fold_ids, fold_w = np.stack(fold_ids, 1), np.stack(fold_w, 1)
    centers = bank.reshape(-1, roi.size) @ grid.reshape(2, -1).T
    centers = np.vstack([centers, [np.nan, np.nan]])
    if len(templates) >= 2:
        double = 2 + (cv[:, 3]+8 < cv[:, 2]).astype(int)
        gain = cv[row, single] - cv[row, double]
        cost = rss[:, 1]-rss[row, double]
        w = weights[row, double]
        held = fold_ids[row, :, double]
        same = (held//bank.shape[1] == chosen[row, double][:, None]//bank.shape[1]).all(2)
        stable = (same & (fold_w[row, :, double].min(2)>0)).sum(1)
        accept = ((gain > 12) & (cost > 12) & (stable >= 3) &
                  (w.min(1) > .10*w.sum(1)))
        state[:] = "ambiguous"
        state[gain <= 0] = "single"
        state[accept] = "pair"
        champion[accept] = double[accept]
    state[signal.max(1)<6] = "missing"
    # Inactive or zero amplitudes never have assigned centers.
    ctr = centers[chosen]
    ctr[weights<=0] = np.nan
    fc = centers[fold_ids]
    fc[fold_w<=0] = np.nan
    return dict(bank=bank, variants=chosen, weights=weights, centers=ctr, residual=residual,
                held_residual=cvres, fold_ids=fold_ids, fold_weights=fold_w, fold_centers=fc,
                cv=cv, rss=rss, gain=gain, stable=stable, selected=champion, state=state.astype("S12"))


def selected_profiles(result, i, model=None):
    if model is None:
        model = result["selected"][i]
    v = result["variants"][i, model]
    bank = result["bank"].reshape(-1, result["bank"].shape[-1])
    return bank[v]*result["weights"][i, model, :, None]


def capture(profiles, support):
    """Fraction of each profile assigned to the original domain, and apex inclusion."""
    return (profiles[:, support].sum(1)/np.maximum(profiles.sum(1), 1e-12),
            support[profiles.argmax(1)] & (profiles.max(1)>0))


def rebin(signed, frame, pixel, coarse_frame, coarse_pixel):
    """Reverse the two fine medians before area averaging, then apply coarse medians."""
    return (signed + frame + pixel[:, None]).mean(0) - coarse_frame - coarse_pixel
