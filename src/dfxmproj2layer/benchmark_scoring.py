"""Spatial and depth-boundary scores for registered synthetic peak assignments."""
import numpy as np
from scipy.optimize import linear_sum_assignment


def match_faces(truth, predicted, tolerance):
    """Maximize the number of pairs, then minimize the total localization error."""
    if not len(truth) or not len(predicted):
        return np.empty(0,int),np.empty(0,int)
    delta = abs(np.asarray(truth)[:,None]-np.asarray(predicted))
    invalid = (min(delta.shape)+1)*(1+tolerance)
    a,b = linear_sum_assignment(np.where(delta<=tolerance+1e-12,delta,invalid))
    use = delta[a,b]<=tolerance+1e-12
    return a[use],b[use]


def boundary_scores(truth, predicted, assigned_angle, centers, depth, tolerance, angle=.10):
    """Match signed depth faces on each ray, using coordinates in micrometers."""
    supported = (truth[:,1:]>=0)&(truth[:,:-1]>=0)
    changed = supported&(truth[:,1:]!=truth[:,:-1])
    both = (predicted[:,1:]>=0)&(predicted[:,:-1]>=0)&supported
    calls = both&(predicted[:,1:]!=predicted[:,:-1])
    stats = dict(true=int(changed.sum()),called=int(calls.sum()),
                 assigned_both=int((changed&both).sum()))
    for label,window in [('exact',0.),('local',tolerance)]:
        errors = []
        correct = 0
        for r in np.flatnonzero(changed.any(1)&calls.any(1)):
            true = np.flatnonzero(changed[r])
            pred = np.flatnonzero(calls[r])
            a,b = match_faces(depth[true],depth[pred],window)
            ai,bi = true[a],pred[b]
            errors.extend(abs(depth[ai]-depth[bi]))
            if len(ai):
                angular = np.linalg.norm(assigned_angle[r,bi[:,None]+[0,1]]-
                                         centers[truth[r,ai[:,None]+[0,1]]],axis=2)
                correct += np.all(angular<=angle,axis=1).sum()
        n = len(errors)
        stats.update({label+"_"+k:v for k,v in dict(
            matches=n,correct=int(correct),fp=stats["called"]-n,fn=stats["true"]-n,
            precision=n/stats["called"] if stats["called"] else np.nan,
            recall=n/stats["true"] if stats["true"] else np.nan,
            angular_precision=correct/stats["called"] if stats["called"] else np.nan,
            angular_recall=correct/stats["true"] if stats["true"] else np.nan,
            mae_um=np.mean(errors) if n else np.nan,
            p95_um=np.percentile(errors,95) if n else np.nan).items()})
    return stats


def spatial_scores(truth,predicted,correct,cell_volume,piece_volume):
    """One-to-one spatial IoU, with every analytic true piece retained."""
    n = len(piece_volume)
    good = (predicted>=0)&(truth>=0)
    assert not np.any((predicted>=0)&~(truth>=0))
    k = predicted.max()+1
    weights = np.broadcast_to(cell_volume,truth.shape)
    measure = np.zeros((n,k))
    valid = np.zeros((n,k))
    tp = truth[good],predicted[good]
    np.add.at(measure,tp,weights[good])
    np.add.at(valid,(truth[good&correct],predicted[good&correct]),weights[good&correct])
    size = np.bincount(truth[truth>=0],weights[truth>=0],minlength=n)
    union = size[:,None]+measure.sum(0)-measure
    historical = np.zeros((n,k),dtype=int)
    np.add.at(historical,tp,1)
    count = np.bincount(truth[truth>=0],minlength=n)
    count_union = count[:,None]+historical.sum(0)-historical
    def assign(num,den):
        iou = np.divide(num,den,out=np.zeros_like(num,dtype=float),where=den>0)
        i,j = linear_sum_assignment(iou,maximize=True)
        score = np.zeros(n)
        score[i] = iou[i,j]
        return score
    angular = assign(valid,union)
    exact = assign(historical,count_union)
    physical = assign(measure,union)
    fragments = (historical>0)&(historical>=.05*count[:,None])
    joins = (historical>0)&(historical>=.05*historical.sum(0))
    return dict(iou_unweighted=exact.mean(),iou_volume=np.average(physical,weights=piece_volume),
                iou_angular=np.average(angular,weights=piece_volume),
                recovered_iou50=(physical>=.5).sum(),angular_iou50=(angular>=.5).sum(),
                fragmented=(fragments.sum(1)>1).sum(),false_joins=(joins.sum(0)>1).sum(),
                samples_missed=(count==0).sum())
