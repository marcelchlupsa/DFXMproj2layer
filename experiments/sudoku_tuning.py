"""Small predeclared parameter search on the beta-only development cylinder."""
from itertools import product
from dataclasses import asdict
import numpy as np

from dfxmproj2layer.sudoku_lines import LineRules
from dfxmproj2layer.sudoku_quality import metrics, score_rows, unique_owner


def split_rows(height):
    rows = np.arange(height)
    withheld = ((rows>=16)&(rows<24)) | ((rows>=48)&(rows<56))
    examples = (rows==7) | (rows==43)
    return ~(withheld|examples),withheld


def utility(counts, penalty):
    if penalty is None:
        return counts["coverage"]
    return (counts["correct"]-penalty*counts["wrong"])/counts["total"]


def choose(trials):
    return max(trials,key=lambda t:(t["utility"],t["calibration"]["correct"],
                                     t["calibration"]["filled"]))


def tune(solver, labels, centers, penalty=2.):
    """Reuse a fixed observation graph. Only calibration labels inform selection."""
    cal,test = split_rows(solver.shape[0])
    if not cal.any() or not test.any():
        raise ValueError("Expected the full cylinder")
    train_labels = labels.copy()
    train_labels[~np.repeat(cal,solver.shape[1])] = -1
    solver.reset()
    solver.seek(2)
    trials = []
    masks = {}
    for vertical,feedback in product((.5,1.,2.),(.15,.25,.35,.65)):
        messages = np.zeros_like(solver.messages)
        for k in range(12):
            cost = solver.pass_cost(messages,k%4,LineRules(vertical,feedback))
        for margin in (0.,.5,2.,5.):
            mask = cost <= margin+1e-9
            live = solver.support_for(mask)
            owner = unique_owner(solver,live)
            counts = metrics(score_rows(owner,solver.angle,train_labels,centers,solver.shape)[cal])
            masks[len(trials)] = np.packbits(mask)
            trials.append(dict(index=len(trials),calibration=counts,utility=utility(counts,penalty),
                               settings=asdict(LineRules(vertical,feedback,margin,solver.rules.sample_centers))))
    winner = choose(trials)
    mask = np.unpackbits(masks[winner["index"]],count=len(solver.owner)).astype(bool)
    owner = unique_owner(solver,solver.support_for(mask))
    final = score_rows(owner,solver.angle,labels,centers,solver.shape)
    return dict(penalty=penalty,cycles=3,trials=trials,winner=winner,withheld=metrics(final[test]),
                full=metrics(final),evaluation_rows=np.flatnonzero(test).tolist(),
                calibration_rows=np.flatnonzero(cal).tolist())
