"""Check the saved 3B.4 catalog, including ties and plane reversals, without relabeling."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from score_s05_budget import PLANES, PITCH, RUNS, SRC, digest


def load_checked(run):
    header = run/"summary.json"
    digest(header)
    meta = json.loads(header.read_text())
    if (meta["schema"] != "s05-budget-1" or meta["output_sha256"] != digest(run/"budget.h5")
            or meta["parent_sha256"] != digest(RUNS/"3b3-v1/summary.json")
            or meta["sheets_sha256"] != digest(RUNS/"3b3-v1/sheets.h5")):
        raise ValueError("Budget or sheet dependency mismatch")
    for source in [ROOT_SCRIPT, SRC/"error_budget.py"]:
        if digest(source) != meta["code_sha256"][source.name]:
            raise ValueError("Changed producer")
    return meta


ROOT_SCRIPT = Path(__file__).resolve().with_name("score_s05_budget.py")


def reverse_control(truth, sheet):
    """Extend the four nonparallel candidates with s -> -s at fixed c.

    Reversing t preserves projected lengths. At v=0 the new layer observations
    at H equal old observations at -H, since the sheet kernel is symmetric.
    """
    centers = sheet["pitch_5/height_um"][0]
    subset = np.flatnonzero(abs(centers) <= 20)
    np.testing.assert_allclose(centers[subset], -centers[subset][::-1])
    stack = np.stack([sheet[f"pitch_5/{k}/sheet_um"][0, :, 1] for k in PLANES])
    if np.any(np.delete(stack, subset, axis=1)):
        raise ValueError("Nonzero truncated exposure")
    layers = stack[:, subset]
    layers = np.concatenate((layers, layers[:4, ::-1]))
    projections = np.concatenate((truth, truth[:4]))
    variants = [projections[:, 1, 30], projections[:, 1], projections, layers]
    candidates = np.ones(len(layers), dtype=bool)
    survivors = []
    for data in variants:
        candidates &= (abs(data-data[1]) < 1e-10).reshape(len(layers), -1).all(1)
        survivors.append(np.flatnonzero(candidates).tolist())
    return survivors


def compare_row(cat, index, weights, step):
    """Errors against the stronger input, excluding true ties. Keep rank switches separate."""
    refs = cat["references"][:]
    mix = weights[index]
    truth = refs[mix.argmax(-1)]
    tied = np.isclose(mix[:, 0],mix[:, 1],rtol=1e-12,atol=1e-12)
    z = cat["centers"][:][index]
    out = {}
    for key in ("com", "integral", "height", "linked"):
        if key == "com":
            est = cat["com"][:][index]
        else:
            if key == "linked":
                ids = cat["ids"][:][index]
                labels = np.where(cat["linked"][:][index],
                                  ids[np.arange(len(index)), mix.argmax(-1)], 0)
            else:
                labels = cat[key][:][index]
            est = z[np.arange(len(index)),labels-1]
            est[labels == 0] = np.nan
        mask = ~tied & np.isfinite(est).all(-1) & (mix.min(-1)>0)
        err = np.linalg.norm(est-truth, axis=-1)
        out[key] = dict(scored=int(mask.sum()), mean_deg=float(err[mask].mean()))
        if key in ("height","integral"):
            valid = np.flatnonzero(labels)
            diff = np.linalg.norm(np.diff(est[valid], axis=0),axis=-1)
            j = np.argmax(diff)
            out[key].update(max_jump_deg=float(diff[j]),span_um=float(step*(valid[j+1]-valid[j])),
                            ties=int((labels == 0).sum()))
    common = (~tied & cat["linked"][:][index] & (cat["integral"][:][index]>0)
              & (cat["height"][:][index]>0) & (mix.min(-1)>0))
    out["common_n"] = int(common.sum())
    for key in ("com", "integral", "height", "linked"):
        if key == "com":
            est = cat["com"][:][index]
        else:
            labels = (cat["ids"][:][index][np.arange(len(index)),mix.argmax(-1)] if key == "linked"
                      else cat[key][:][index])
            est = z[np.arange(len(index)),labels-1]
        out[key]["common_mean_deg"] = float(np.linalg.norm(est[common]-truth[common],axis=1).mean())
    return out


def review(run):
    m = load_checked(run)
    result = dict(budget=m["output_sha256"],code=digest(Path(__file__).resolve()),
                  rows={}, pitch=[], coverage={})
    with h5py.File(run/"budget.h5","r") as f, h5py.File(RUNS/"3b3-v1/sheets.h5","r") as sheet:
        truth = f["lengths_um"][:,0]
        result["reverse_control"] = reverse_control(truth, sheet)
        assert list(map(len,result["reverse_control"])) == [8,8,2,1]
        weights = f["weights"][:]
        row = f["index"][1,2,0,1]
        for pair,cat in f["results"].items():
            result["rows"][pair] = compare_row(cat,row,weights,.5)
            sel = cat["cells"][:]
            profile = f["profiles/"+pair][:][:,sel]
            np.testing.assert_allclose(cat["mass"][:].sum(1), weights, atol=1e-11,rtol=0)
            signals = weights @ profile
            centers = signals @ f["phi_mu_deg"][:].reshape(2,-1)[:,sel].T / signals.sum(1)[:,None]
            np.testing.assert_allclose(cat["com"][:],centers,atol=1e-12,rtol=0)
            for r in range(3):
                g = cat[f"r{r}"]
                total = sum(g[k][:] for k in ("resolved","missing","merged","ambiguous"))
                np.testing.assert_array_equal(total, np.broadcast_to(g["mixed_truth"][:][:,None],total.shape))
            result["coverage"][pair] = {
                k:int(cat["r1/"+k][:,9:17].sum()) for k in ("resolved","missing","merged","ambiguous","disagree")}
        assert result["coverage"]["close"]["missing"] == m["sampling"][1]["missed"]
        # Evaluate component count versus integrated mass in all ratios.
        for j,p in enumerate(PITCH):
            group = f[f"pitch_{p:g}"]
            n,lo,hi = [np.stack([group[name+"/"+key][:] for name in PLANES])
                       for key in ("hits","lower_um","upper_um")]
            short = truth.min(-1)
            k = (truth[...,0]>=truth[...,1]).astype(int)
            valid = np.broadcast_to((short>0)[:,None],n.shape[:-1])
            def selected(a):
                return np.take_along_axis(a,k[:,None,:,:,None],-1)[...,0][valid]
            lengths = np.broadcast_to(short[:,None],valid.shape)[valid]
            hits = selected(n)
            bounds = selected(hi)-selected(lo)
            lost = hits == 0
            assert lost.sum() == m["sampling"][j]["missed"]
            losses = []
            for ratio in f["ratios"][:]:
                mass = selected(np.broadcast_to((truth*[1,ratio])[:,None],n.shape))
                losses.append(float(mass[lost].sum()/mass.sum()))
            np.testing.assert_allclose(losses[1],m["sampling"][j]["intensity_loss"],rtol=0,atol=1e-12)
            record = dict(pitch=p, median_interval_um=float(np.median(bounds)),
                          missed_by_signal=losses, hit_groups=[])
            for count in np.unique(hits):
                sub = hits==count
                record["hit_groups"].append([int(count),int(sub.sum()),float(lengths[sub].min()),
                                             float(lengths[sub].max()),float(np.median(bounds[sub]))])
            result["pitch"].append(record)
    with (run/"review.json").open("x") as fp:
        json.dump(result,fp,indent=2,allow_nan=False)
    print("Candidates including reversals",list(map(len,result["reverse_control"])))
    print("5 um",result["coverage"]["close"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run = parser.parse_args().run.resolve(strict=True)
    if run.parent != RUNS:
        parser.error("Use the saved synthetic budget directory")
    review(run)
