"""Bounded projection-only proposals for high multiplicity rays."""
import numpy as np
from .sudoku_orders import segments


def candidate_bank(lengths, start, neighbors, width, rng):
    """Carry linked midpoints inward, without fixing any grain or rank.

    neighbors contains target indices and possible midpoint vectors from
    adjacent rays. Score proposals by the nearest vector on each face.
    """
    n = len(lengths)
    if not (7<=n<=15 and 2*n<=width<=720 and width%2==0):
        raise ValueError("Expected 7–15 peaks and an even bounded proposal count")
    # A cyclic family ensures every peak can occur at every rank. Every
    # proposal also has its exact reverse, even when the donor is asymmetric.
    base = rng.permutation(n)
    cyclic = np.array([np.roll(base,i) for i in range(n)])
    samples = [cyclic,rng.random((width,n)).argsort(1)]
    for cols,anchors in neighbors:
        points = rng.uniform(start,start+lengths.sum(),(width,n))
        points[:,cols] = anchors[np.arange(width)%len(anchors)]
        samples.append(points.argsort(1,kind="stable"))
    candidates = np.vstack(samples)
    candidates = np.unique(np.where((candidates[:,0]<candidates[:,-1])[:,None],
                                    candidates,candidates[:,::-1]),axis=0)
    lo,hi = segments(lengths,start,candidates)
    mid = (lo+hi)*.5
    def score(m):
        loss = np.zeros(len(m))
        for cols,anchors in neighbors:
            delta = abs(m[:,None,cols]-anchors[None])
            loss += np.minimum(delta,8.).sum(2).min(1)
        return loss
    forward = score(mid)
    back = score(2*start+lengths.sum()-mid)
    pair_score = np.minimum(forward,back)
    # Resolve equal proposal priorities reproducibly, without relying on
    # the catalog's arbitrary local peak ordering.
    draw = rng.permutation(len(candidates))
    priority = draw[pair_score[draw].argsort(kind="stable")]
    bank = {}
    for x in np.vstack((cyclic,candidates[priority])):
        key = tuple(x if x[0]<x[-1] else x[::-1])
        bank[key] = None
        if len(bank)==width//2:
            break
    selected = np.array(list(bank),dtype=np.int8)
    result = np.vstack((selected,selected[:,::-1]))
    lo,hi = segments(lengths,start,result)
    m = (lo+hi)*.5
    return result,m[score(m).argsort(kind="stable")[:8]]


def expand(s,edges,width=128,seed=41321):
    """Grow simultaneous shells from the low-count solution using face links."""
    neighbors = {}
    for i,j in zip(*edges):
        for a,b in ((i,j),(j,i)):
            r,t = s.ray[a],s.ray[b]
            if s.count[r]>6:
                neighbors.setdefault(r,{}).setdefault(t,[]).append((a-s.start[r],b-s.start[t]))
    mids = {}
    for r,(lo,hi) in s.bounds.items():
        ix = np.flatnonzero(s.keep[r])
        if len(ix)>8:
            rng = np.random.default_rng([seed,int(r),0])
            ix = rng.choice(ix,8,replace=False)
        mids[r] = (lo[ix]+hi[ix])*.5
    banks = {}
    shell = np.zeros(s.n,dtype=np.int16)
    pending = set(np.flatnonzero((s.count>6)&s.beta.any(1)))
    step = 0
    while pending:
        step += 1
        wave = sorted(r for r in pending if any(t in mids for t in neighbors.get(r,{})))
        # Disconnected rays get a symmetric, rank-complete exploration set.
        disconnected = not wave
        if disconnected:
            wave = sorted(pending)
        update = {}
        for r in wave:
            near = []
            for t,pairs in neighbors.get(r,{}).items():
                if t in mids:
                    a,b = np.array(pairs).T
                    near.append((a,mids[t][:,b]))
            amount = s.amount[s.start[r]:s.start[r+1]]
            lengths = amount/amount.sum()*s.beta[r].sum()*s.step_um
            bank,mid = candidate_bank(lengths,s.beta[r].argmax()*s.step_um,
                                      near,width,np.random.default_rng([seed,int(r),1]))
            banks[r] = bank
            shell[r] = -1 if disconnected else step
            update[r] = mid
        mids.update(update)
        pending.difference_update(wave)
    return banks,shell
