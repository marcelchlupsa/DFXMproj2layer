"""4C.4e.2. Independent projected masks and score-only reference comparisons."""
from pathlib import Path
import sys
import json
import hashlib
import h5py
import numpy as np
from scipy.spatial.distance import cdist

sys.path.insert(0, str(Path(__file__).resolve().parent))
from observation_audit import BASE, RUNS, TOL, verify, catalog, local, write
from dfxmproj2layer.projected_tracks import Projection, Rule, evidence, infer
from dfxmproj2layer.projected_scoring import (boundary_distance, correspondence, identify,
                                             piece_support, ratio, reference_links)

ALTERNATIVES = {"angle": Rule(cosine=0), "loose": Rule(gap=.15),
                "strict_shape": Rule(cosine=.80), "one_way_allowed": Rule(reciprocal=False),
                "supported": Rule(gap=.15, corroborate=True)}


def graph_scores(tag, obs, graph, f, group, status, identity, index, mask, pitch, rows, bins):
    a, b = graph["left"], graph["right"]
    x, y = identity[a], identity[b]
    known = (x >= 0) & (y >= 0)
    same = known & (x == y)
    ambiguous = (x == -2) | (y == -2)
    accepted = status == 1
    near = graph["distance"] <= .15
    for axis, direction in enumerate(("U", "v")):
        face = f["axis"] == axis
        ok = face & accepted
        eligible = face & same
        correct = ok & same
        t1, t2 = reference_links(mask, obs.shape, axis)
        n = (t1 & t2).sum()
        r = graph["reciprocal"]
        left, right = reference_links(index, obs.shape, axis)
        endpoint = (left >= 0) & (right >= 0)
        assert endpoint.sum() == eligible.sum()
        # Also test whether nonadjacent observations remain in one track.
        step = round(1.839047476/pitch)
        far1, far2 = reference_links(index, obs.shape, axis, step)
        pairs = (far1 >= 0) & (far2 >= 0)
        kept = (group[far1[pairs]] == group[far2[pairs]]).sum()
        rows.append(dict(**tag, axis=direction, pitch=pitch, truth=n, observable=eligible.sum(),
            accepted=ok.sum(), correct=correct.sum(), distinct=(ok & known & ~same).sum(),
            ambiguous=(ok & ambiguous).sum(), unattributed=(ok & ~known & ~ambiguous).sum(),
            missed=(eligible & ~accepted).sum(), conflicts=(face & (status < 0)).sum(),
            reciprocal=(face & r).sum(), reciprocal_true=(eligible & r).sum(),
            nonreciprocal=(face & ~r).sum(), nonreciprocal_true=(eligible & ~r).sum(),
            precision=ratio(correct.sum(), ok.sum()), recall=ratio(correct.sum(), eligible.sum()),
            total_recall=ratio(correct.sum(), n), span=step*pitch, span_pairs=pairs.sum(),
            span_kept=kept, span_recall=ratio(kept, pairs.sum())))
        if tag["rule"] != "base":
            continue
        # Restrict to plausible local links to avoid trivially distant negatives.
        gate = face & near
        for name, val, edges in [
                ("gap", graph["distance"], [.03,.07,.10]), ("cos", graph["cosine"], [.3,.6,.9]),
                ("mutual", r, [.5]), ("change", f["change"], [.25,.7,1.5]),
                ("width", f["width"], [.015,.04,.08]), ("accel", f["acceleration"], [.04,.08,np.inf]),
                ("dphi", f["dphi"], [.025,.05,.10]), ("dmu", f["dmu"], [.025,.05,.10])]:
            code = np.digitize(val[gate], edges)
            for k in np.unique(code):
                q = code == k
                bins.append(dict(**tag, axis=direction, feature=name, bin_id=k, candidates=q.sum(),
                                 correct=same[gate][q].sum(), distinct=(known[gate][q] & ~same[gate][q]).sum(),
                                 accepted=accepted[gate][q].sum()))


def peak_scores(tag, obs, mask, length, centers, index, error, detect, track, dominant, rows):
    nearest = cdist(centers, centers)
    np.fill_diagonal(nearest, np.inf)
    r, g = np.nonzero(mask)
    gap = np.min(np.where(mask[r], nearest[g], np.inf), axis=1)
    primary = length.argmax(1)[r] == g
    subsets = dict(all=mask, center=detect["center"], detectable=detect["detectable"],
                   primary=primary, secondary=~primary, overlap=mask[r].sum(1) > 1)
    for field, value, cuts in [("length", length[r,g], [5,15,30]), ("gap", gap, [.4,.7,1.,np.inf])]:
        codes = np.digitize(value, cuts)
        for k in np.unique(codes):
            subsets[field+str(k)] = codes == k
    for name, subset in subsets.items():
        if subset.ndim == 2:
            rr, gg = np.nonzero(subset)
        else:
            rr, gg = r[subset], g[subset]
        j = index[rr, gg]
        matched = j >= 0
        d = error[j[matched]]
        rows.append(dict(**tag, subset=name, n=len(rr), observed=matched.sum(),
                         dominant_only=dominant[rr, gg].sum(), recovered=track[rr, gg].sum(),
                         error50=np.median(d) if len(d) else np.nan,
                         error95=np.percentile(d, 95) if len(d) else np.nan))


def path_scores(tag, obs, ids, group, identity, index, length, scale, values, dest, rows, objects):
    """Separate missing support, identity loss and integration on retained sites."""
    r, g = np.nonzero(length > TOL)
    total = length.sum(1)
    multi = (length > TOL).sum(1) > 1
    true = length[r, g]
    amount = true.sum()
    detected = index[r, g] >= 0
    associated = (ids[index[r, g]] == g) & detected
    assigned = ids >= 0
    for method, counts in values.items():
        active = group >= 0
        integral = np.bincount(group[active], weights=counts[active])
        dest.create_dataset(method, data=integral)
        predicted = np.zeros_like(length)
        predicted[obs.ray[assigned], ids[assigned]] = counts[assigned]/scale
        observed = np.bincount(obs.ray[active], weights=counts[active], minlength=len(length))/scale
        fractions = np.divide(predicted, observed[:, None], out=np.zeros_like(predicted),
                              where=observed[:, None] > 0)
        target = true/total[r]
        delta = predicted[r, g]-true
        fraction_error = abs(fractions[r, g]-target)
        support = np.flatnonzero(associated)
        for record in objects:
            k = record["parent"]
            record[method+"_um"] = predicted[:, k].sum()
            record[method+"_l1"] = abs(predicted[:, k]-length[:, k]).sum()
        rows.append(dict(**tag, method=method, true_um=amount,
            missing_um=true[~detected].sum(), lost_link_um=true[detected & ~associated].sum(),
            retained_um=true[associated].sum(), common_n=len(support),
            common_mae=np.mean(abs(delta[support])) if len(support) else np.nan,
            common_bias=np.mean(delta[support]) if len(support) else np.nan,
            all_l1=abs(predicted-length).sum()/amount,
            unmatched_um=counts[active & ~assigned].sum()/scale,
            overlap_n=multi[r].sum(), fraction_mae=np.mean(fraction_error[multi[r]]),
            no_signal=(multi & (observed <= 0)).sum()))


def score(tag, obs, graph, features, group, status, truth, inp, signal, scale, values, dest, results):
    length = truth["footprint_length"][:]
    mask = length > TOL
    centers = truth["angular_centers"][:]
    u, v = inp["U"][:], inp["V"][:]
    pitch = inp.attrs["pitch_um"]
    identity, index, err = identify(obs, mask, centers)
    objects, aligned, info = correspondence(mask, obs.ray, group, identity)
    called = obs.eligible.sum()
    hit = index >= 0
    tracked = np.zeros_like(mask)
    r, g = np.nonzero(hit)
    tracked[r, g] = aligned[index[r, g]] == g
    dominant = np.zeros_like(mask)
    dominant[r, g] = obs.dominant()[index[r, g]]
    primary = mask & (length == length.max(1, keepdims=True))
    # Ties count once, consistently with the archived strongest-parent criterion.
    primary &= np.arange(len(centers)) == length.argmax(1)[:, None]
    overlap = mask.sum(1) > 1
    assert tracked.sum() == sum(row["tp"] for row in objects)
    graph_scores(tag, obs, graph, features, group, status, identity, index, mask, pitch,
                 results["links"], results["features"])
    profile = np.exp(-4*np.log(2)*cdist(centers, obs.grid.reshape(2,-1).T)**2/.34**2)
    ideal = length*scale*(profile.max(1)/profile.sum(1))
    detect = dict(center=truth["center_length"][:] > TOL,
                  detectable=ideal >= tag["cut"]*signal.attrs["sigma_counts"])
    peak_scores(tag, obs, mask, length, centers, index, err, detect, tracked, dominant, results["peaks"])
    path_scores(tag, obs, aligned, group, identity, index, length, scale, values, dest,
                results["intensity"], objects)
    for row in objects:
        for method in ("lower", "signed"):
            for suffix in ("_um", "_l1"):
                row.setdefault(method+suffix, np.nan)
        k = row["parent"]
        predicted = np.zeros(len(length), bool)
        if row["track"] >= 0:
            predicted[obs.ray[group == row["track"]]] = True
        mae, p95 = boundary_distance(mask[:, k], predicted, u, v)
        row.update(area_error_um2=(row["called"]-row["true"])*pitch**2,
                   boundary_um=mae, p95_um=p95, length_um=length[:, k].sum(),
                   observed=hit[:, k].sum(), secondary=(mask & ~primary)[:, k].sum(),
                   secondary_tp=(tracked & ~primary)[:, k].sum())
        results["parents"].append(dict(**tag, **row))
    # Different physical pieces can have the same parent and angular signature.
    parents = truth["piece_parent"][:]
    pieces = piece_support(truth["truth"][:], len(parents))
    equal = np.zeros((len(obs.ray), len(parents)), bool)
    for j, k in enumerate(parents):
        equal[:, j] = (identity == k) & pieces[obs.ray, j]
    unique = equal.sum(1) == 1
    physical = np.where(unique, equal.argmax(1), -1)
    per_piece, _, _ = correspondence(pieces, obs.ray, group, physical)
    results["pieces"].extend(dict(**tag, **row, angular_parent=parents[row["parent"]]) for row in per_piece)
    def mean(records, key):
        return sum(r[key]*r["true"] for r in records)/sum(r["true"] for r in records)
    boundary = [r["boundary_um"] for r in objects if np.isfinite(r["boundary_um"])]
    results["summary"].append(dict(**tag, **info, truth=mask.sum(), eligible=called, matched=hit.sum(),
        missed=(mask & ~hit).sum(), extra=called-hit.sum(), ambiguous=(identity == -2).sum(),
        duplicate=(identity == -3).sum(), angular_precision=ratio(hit.sum(), called),
        angular_recall=hit.sum()/mask.sum(), recovered=tracked.sum(), precision=ratio(tracked.sum(), called),
        recall=tracked.sum()/mask.sum(), dice=2*tracked.sum()/(called+mask.sum()),
        iou=mean(objects, "iou"), macro=np.mean([r["iou"] for r in objects]),
        spatial=mean(objects, "spatial"), spatial_macro=np.mean([r["spatial"] for r in objects]),
        recovered50=sum(r["iou"] >= .5 for r in objects), parents=len(objects),
        overlap=overlap.sum(), complete=(overlap & (mask == tracked).all(1)).sum(),
        pieces=len(parents), piece_spatial=mean(per_piece, "spatial"), piece_unique=mean(per_piece, "iou"),
        ambiguous_piece_obs=(equal.sum(1) > 1).sum(), boundary_n=len(boundary),
        boundary_um=np.mean(boundary) if boundary else np.nan))

def run(audit, out):
    manifest = verify()
    settings = json.loads(local(audit/"suite.json").read_text())
    allowed = {(r["solver_input"], r["cut_group"]) for r in settings["cases"]
               if r["split"] == "development"}
    assert allowed == {(r["solver_input"], r["cut_group"]) for r in manifest["cases"]
                       if r["split"] == "development"}
    out.mkdir()
    results = {k: [] for k in ("summary","parents","pieces","peaks","links","features","intensity")}
    sha = manifest["cases"][0]["sha256"]
    file = local(audit/"audit.h5")
    with file.open("rb") as source:
        signed_sha = hashlib.file_digest(source, "sha256").hexdigest()
    with h5py.File(BASE/"study.h5") as h, h5py.File(file) as sums, h5py.File(out/"tracks.h5","x") as save:
        assert sums.attrs["source"] == sha
        save.attrs.update(schema="projected-tracks-1", source=sha, signed_source=signed_sha,
                          reference="inputs/{case}/{bin}x/{noise}/cut{cut}; row = observation ID")
        for case, grids in h["inputs"].items():
            if not isinstance(grids, h5py.Group):
                continue
            for grid, inp in grids.items():
                for noise in ("clean","empirical"):
                    path = case+"/"+grid+"/"+noise
                    signal = inp[noise]
                    for cut in (6, 3):
                        key = f"cut{cut}"
                        cat = signal[key]
                        obs = Projection((len(inp["V"]),len(inp["U"])), grid=inp["grid"][:], **catalog(cat))
                        graph = {k: cat["edges"][k][:] for k in ("left","right","distance","cosine","reciprocal")}
                        features = evidence(obs, graph)
                        rules = {"base": Rule()}
                        if ("inputs/"+path, key) in allowed:
                            rules.update(ALTERNATIVES)
                        integrals = {"native": obs.integral}
                        if cut == 6:
                            integrals.update(lower=signal["integrals/integral_6discovery_lower"][:],
                                             signed=sums[path+"/signed"][:])
                        for rule, cfg in rules.items():
                            group, status = infer(obs, graph, cfg, features)
                            dest = save.create_group(path+"/"+key+"/"+rule)
                            dest.attrs.update(**vars(cfg))
                            if rule == "base":
                                np.testing.assert_array_equal(group, cat["group"][:])
                                np.testing.assert_array_equal(status, cat["edges/status"][:])
                            else:
                                for field, arr in (("group",group),("status",status)):
                                    dest.create_dataset(field, data=arr, compression="lzf")
                            if case == "mirrored":
                                other = h["inputs/inclined/"+grid+"/"+noise+"/"+key]
                                np.testing.assert_array_equal(group, other["group"][:])
                                np.testing.assert_array_equal(status, other["edges/status"][:])
                            tag = dict(case=case, bin=int(grid[0]), noise=noise, cut=cut, rule=rule)
                            score(tag, obs, graph, features, group, status, h["truth/"+case+"/"+grid],
                                  inp, signal, h.attrs["calibration_counts_per_um"], integrals, dest, results)
                        print(path, key, len(results["summary"]), flush=True)
    assert len(results["summary"]) == 44+len(allowed)*len(ALTERNATIVES)
    for name, rows in results.items():
        write(out, name, rows)


if __name__ == "__main__":
    run(local(RUNS/sys.argv[1]), local(RUNS/sys.argv[2]))
