"""Scoring-only utilities. No truth enters the order messages."""
import numpy as np


def unique_owner(solver, live=None):
    """Local eligible-observation IDs. -1 includes all unfilled and excluded cells."""
    live = solver.live if live is None else live
    owner = np.full(solver.beta.shape,-1,"i4")
    active = solver.count > 0
    if not active.any():
        return owner
    first = solver.start[:-1][active]
    counts = np.add.reduceat(live,first,axis=0,dtype=np.int32)
    # Process in strips to keep native-grid memory bounded.
    for d in range(0,owner.shape[1],16):
        sl = slice(d,d+16)
        rows,depth = np.nonzero(live[:,sl] & solver.reached[:,None])
        owner[solver.ray[rows],depth+d] = rows
    owner[active] = np.where(counts==1,owner[active],-1)
    owner[solver.blocked] = -1
    return owner


def score_rows(owner, angles, labels, centers, shape, tolerance=.10):
    """Count correct, wrong and all beta cells by detector row."""
    filled = (owner >= 0) & (labels >= 0)
    i,j = np.nonzero(filled)
    err = np.linalg.norm(angles[owner[i,j]]-centers[labels[i,j]],axis=1)
    count = lambda ray: np.bincount(ray//shape[1], minlength=shape[0])
    all_beta = (labels>=0).reshape(shape[0],-1).sum(1)
    return np.column_stack((count(i[err<=tolerance]), count(i[err>tolerance]), all_beta))


def metrics(rows):
    correct,wrong,total = map(int,rows.sum(0))
    filled = correct+wrong
    return dict(correct=correct,wrong=wrong,total=total,filled=filled,
                coverage=filled/total if total else None,
                precision=correct/filled if filled else None,
                recovery=correct/total if total else None)
