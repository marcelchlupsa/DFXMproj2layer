"""Independent Stage 3C scoring, after closing the blind fit file."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s05_noise import RUNS, digest, identity, save, table
from dfxmproj2layer.blind import FLANK, MODELS, crossings

METHODS = ("com", "integral", "height", "linked", "blind", "oracle")
CORE = slice(FLANK, -FLANK)


def avg(a):
    return float(np.mean(a)) if np.size(a) else None


def slope(x, y, mask):
    return float(np.polyfit(x[mask], y[mask], 1)[0]) if mask.sum() >= 3 else None


def summarize(g, snr, cut, rep):
    trial = g[f"s{snr}/r{rep}"]
    h = trial[f"t{cut}"]
    fit, native = h["inference"], h["native"]
    x = g["x"][CORE]
    scale = trial.attrs["scale"]
    t = g["truth/weights"][CORE] * scale
    c = g["truth/centers"][CORE]
    base = g["truth/centers"][0]
    # Check correspondence by flank order. Never rematch fitted centers using truth.
    if np.linalg.norm(fit["anchors"][:] - base, axis=1).max() >= .1:
        raise ValueError("Report failed anchor assignment separately")
    state = fit["state"][CORE]
    linked = native["links"][CORE]
    both = (linked[:, :, 0] > 0).all(1)
    accepted = state == 3
    mixed = t.min(1) > 0
    common = mixed & both & accepted
    added = mixed & accepted & ~both
    wt = fit["coefficients"][CORE]
    ctr = fit["fitted"][CORE]
    oracle = h["control/oracle"][CORE]
    rec = dict(case=g.name[1:], snr=snr, threshold=cut, rep=rep, mixed=mixed.sum(),
               pure=(~mixed).sum(), linked=(mixed & both).sum(), found=(mixed & accepted).sum(),
               common=common.sum(), added=added.sum(), lost=(mixed & both & ~accepted).sum(),
               false=(~mixed & accepted).sum(), native_false=(~mixed & both).sum(),
               missing=(mixed & (state == 0)).sum(), ambiguous=(mixed & (state == 2)).sum(),
               single=(mixed & (state == 1)).sum(), rejected_pure=(~mixed & (state == 0)).sum(),
               ambiguous_pure=(~mixed & (state == 2)).sum())
    if g.name == "/cube":
        j = np.where(x == 8)[0][0]
        rec.update(u8_state=int(state[j]), u8_linked=bool(both[j]), u8_w=wt[j]/scale,
                   u8_centers=ctr[j], u8_gain=fit["gain"][CORE][j])
    rows, cross, model = [], {}, []
    total = t.sum(1)
    true_diff = t[:, 1] - t[:, 0]
    unique = true_diff != 0
    ids = np.arange(len(x))
    target = c[ids, t.argmax(1)]
    eligible = mixed if mixed.any() else ~mixed
    def evidence(diff, usable):
        result = crossings(x, diff, usable & eligible)
        result["excluded"] = x[~eligible]
        result["missing"] = x[eligible & ~usable]
        return result
    cross["truth"] = evidence(true_diff, np.ones(len(x), bool))
    for j, kind in enumerate(("integral", "height")):
        cross["linked_" + kind] = evidence(linked[:, 1, j+2] - linked[:, 0, j+2], both)
    centers = native["native_centers"][CORE]
    ranks = native["winners"][CORE]
    for method in METHODS:
        if method in METHODS[:3]:
            k = METHODS.index(method)
            pred = centers[:, k]
            good = np.isfinite(pred).all(1)
            dist = np.linalg.norm(pred[:, None] - fit["anchors"][:], axis=2)
            diff = np.sign(dist[:, 0] - dist[:, 1])
            tied = (ranks[:, k-1] == 0) if k else np.zeros(len(x), bool)
            # Keep a global tie separate from an observed target-pair tie.
            usable = good & (dist.min(1) < .2)
            cross[method] = evidence(diff, usable)
            cross[method]["global_ties"] = x[tied & eligible]
            cross[method]["no_observation"] = x[~good & ~tied & eligible]
            cross[method]["outside_pair"] = x[eligible & good & ~usable]
            pair = None
        else:
            if method == "linked":
                pair, values, good = linked[:, :, 4:], linked[:, :, 2], both
            elif method == "blind":
                pair, values, good = ctr, wt, accepted
            else:
                pair, values, good = np.broadcast_to(base, c.shape), oracle, np.ones(len(x), bool)
            diff = values[:, 1] - values[:, 0]
            pred = pair[ids, values.argmax(1)]
            usable = good & (diff != 0)
            cross[method] = evidence(diff, good)
            if method == "blind":
                for value, name in enumerate(("no_observation", "single", "ambiguous")):
                    cross[method][name] = x[eligible & (state == value)]
        sub = dict(all=eligible & good, common=common & good, added=added & good)
        for support, mask in sub.items():
            win = mask & unique & usable
            observed = mask & unique
            if pair is not None:
                observed &= diff != 0
            adjacent = mask[:-1] & mask[1:]
            jumps = np.linalg.norm(np.diff(pred, axis=0), axis=1) / np.diff(x)
            record = dict(method=method, support=support, n=mask.sum(), winners=observed.sum(),
                          ranked=win.sum(), wrong=((np.sign(diff) != np.sign(true_diff)) & win).sum(),
                          dominant_deg=avg(np.linalg.norm(pred[observed] - target[observed], axis=1)),
                          adjacent=adjacent.sum(), jump=avg(jumps[adjacent]), center_deg=None,
                          relative_l1=None, mu_slope=None, true_slope=None, drift=None)
            if pair is not None:
                slope_mask = mask & (t[:, 0] > 0)
                err = np.linalg.norm(pair - c, axis=2)
                drift = np.linalg.norm(np.diff(pair[:, 0], axis=0), axis=1) / np.diff(x)
                record.update(center_deg=avg(err[mask & mixed]),
                              relative_l1=avg((abs(values - t).sum(1)/total)[mask]),
                              mu_slope=slope(x, pair[:, 0, 1], slope_mask),
                              true_slope=slope(x, c[:, 0, 1], slope_mask),
                              drift=avg(drift[adjacent & slope_mask[1:] & slope_mask[:-1]]))
            rows.append(record)
    for k, name in enumerate(MODELS):
        weights = fit["weights"][CORE][:, k]
        model.append(dict(model=name, n=eligible.sum(), cv=avg(fit["cv"][CORE][:, k][eligible]),
                          relative_l1=avg((abs(weights-t).sum(1)/total)[eligible]),
                          chosen=((fit["selected"][CORE] == k) & eligible & np.isin(state,[1,3])).sum()))
    return rec, rows, cross, model


def run(out):
    if out.parent != RUNS or digest(out/"blind.h5") != json.loads((out/"blind.json").read_text())["sha256"]:
        raise ValueError("Unverified parent")
    records, metrics, models, evidence, u8 = [], [], [], {}, []
    with h5py.File(out/"blind.h5") as f:
        for key in sorted(set(f)-{"phi_mu_deg"}):
            for snr in (12, 35):
                for cut in (3, 6):
                    group = []
                    for name in sorted(f[key][f"s{snr}"]):
                        rep = int(name[1:])
                        prefix = dict(case=key, snr=snr, threshold=cut, rep=rep)
                        rec, scores, cross, model = summarize(f[key], snr, cut, rep)
                        if key == "cube":
                            u8.append(dict(**prefix, **{k: rec.pop(k) for k in list(rec) if k.startswith("u8")}))
                        evidence[f"{key}/s{snr}/r{rep}/t{cut}"] = cross
                        group.append(rec)
                        metrics.extend(dict(**prefix, **m) for m in scores)
                        models.extend(dict(**prefix, **m) for m in model)
                    pooled = dict(case=key, snr=snr, threshold=cut)
                    pooled.update({k: sum(r[k] for r in group) for k in rec if k not in prefix})
                    pooled.update(min_found=min(r["found"] for r in group),
                                  max_found=max(r["found"] for r in group))
                    records.append(pooled)
    dest = out/"score-v2"
    dest.mkdir()
    table(dest/"counts.csv", records)
    table(dest/"metrics.csv", metrics)
    table(dest/"models.csv", models)
    save(dest/"crossings.json", evidence)
    save(dest/"u8.json", u8)
    save(dest/"score.json", dict(**identity(), code=digest(Path(__file__).resolve()),
         parent=digest(out/"blind.h5"), outputs={k:digest(dest/k) for k in
         ("counts.csv", "metrics.csv", "models.csv", "crossings.json", "u8.json")}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    run(parser.parse_args().run.resolve(strict=True))
