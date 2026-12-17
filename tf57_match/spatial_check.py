"""A2/A3 cross-check with disjoint TF57 column regions and angular blocks.

Only the opposite region's held-out channels are scored. These are signal
correspondences, not external fiducials. Layers with i % 4 == 1 are never
used to fit motion. All 48 contribute to the forward sum.
"""
import sys
import csv
import json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from projection import (local, z, d, matrix_set, split, observed, layer, stack,
                        pitch, row_pitch)
from registration import fit_models, corr, check_offsets
from evaluate_stack import measure


def region(s, name):
    c = s.tocoo()
    x = c.col % 256
    keep = x < 124 if name == "left" else x >= 132
    return type(s)((c.data[keep], (c.row[keep], c.col[keep])), shape=c.shape)


def crosscheck(ids):
    W, supported = matrix_set()
    train, test = split(supported)
    obs = observed().tocsr()
    fit_ids = ids[ids % 4 != 1]
    validation = ids[ids % 4 == 1]
    results = {}
    records = []
    for fit_region, score_region in (("left", "right"), ("right", "left")):
        fit_obs = region(obs, fit_region)[train]
        target = region(obs, score_region)
        maps = np.stack([corr((W[i][train] @ layer(i)).tocsr(), fit_obs)
                         for i in fit_ids])
        models, _ = fit_models(fit_ids, maps)
        par = models["registered"]
        # The translation search is global within the same ±140-bin range as A2.
        tests = np.stack([corr((W[i][test] @ layer(i)).tocsr(), target[test])[0]
                          for i in validation])
        offsets = check_offsets(validation, tests, par)
        for a in offsets:
            records.append([fit_region, score_region, int(a[0]), *a[1:10]])
        stats = dict(motion=par, fit_layers=fit_ids.tolist(), test_layers=validation.tolist(),
                     median_error_bins=float(np.median(offsets[:, 7])),
                     within_3_bins=int(np.sum(offsets[:, 7] <= 3)),
                     test_intensity_fraction=float(target[test].sum()/obs[test].sum()))
        for name, model in models.items():
            pred = stack(ids, W, model)
            gain = float(fit_obs.sum()/region(pred, fit_region)[train].sum())
            stat, _ = measure(target, region(pred, score_region) * gain, test)
            stats[name] = dict(gain=gain, **stat)
        results[score_region] = stats
        print('Fit', fit_region, 'test', score_region, 'params', np.round(par, 4),
              'error', np.round(offsets[:, 7], 2), 'spatial',
              [round(stats[k]['spatial_cosine'], 4) for k in models], flush=True)
    # Comparison of predicted layer coordinates for the same TF57 bins.
    # Scale and camera orientation are identical in both models.
    p = results["left"]["motion"]
    q = results["right"]["motion"]
    dx = ((p[0]-q[0]) + (p[4]-q[4])*d[ids])/p[2]
    dy = ((p[1]-q[1]) + (p[5]-q[5])*d[ids])/p[3]
    results['sensitivity'] = dict(
        layer_index=ids.tolist(), samz_um=z[ids].tolist(),
        path_column_difference_um=(dx*pitch).tolist(),
        path_row_difference_um=(dy*row_pitch).tolist(),
        maximum_separation_bins=float(np.max(np.hypot(dx, dy))),
        maximum_separation_um=float(np.max(np.hypot(dx*pitch, dy*row_pitch))))
    return results, records


if __name__ == '__main__':
    dry = '--check' in sys.argv
    ids = np.arange(48)
    if dry:
        ids = np.array(sorted(int(p.stem[1:]) for p in local('layers').glob('L*.npz')))
    result, data = crosscheck(ids)
    if not dry:
        with local("full/spatial_folds.json").open("x", encoding="utf-8") as f:
            json.dump(result, f, indent=2)
        with local("full/spatial_offsets.csv").open("x", newline="") as f:
            writer = csv.writer(f)
            writer.writerow("fit_side,test_side,layer,samz_um,relative_samz_um,xcorr_dx,xcorr_dy,fit_dx,fit_dy,error_bins,max_score,score_at_fit".split(","))
            writer.writerows(data)

