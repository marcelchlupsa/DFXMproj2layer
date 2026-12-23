"""Experimental S05 order evidence. All indices in an anchor are local to one ray."""
import numpy as np


def associations(s, rays, depths, angles, inside, gate=.10):
    """Keep all angular alternatives. Only singly identified bins can order segments."""
    sites = {}
    match = np.zeros((len(rays), int(s.count.max())),bool)
    for i in np.flatnonzero(inside):
        r = int(rays[i])
        a,b = s.start[r:r+2]
        ok = np.linalg.norm(s.angle[a:b]-angles[i],axis=1)<=gate
        match[i,:b-a] = ok
        if ok.any():
            sites.setdefault((r,int(depths[i])),set()).update(np.flatnonzero(ok))
    anchors = {}
    for (r,d),peaks in sorted(sites.items()):
        if len(peaks)==1:
            anchors.setdefault(r,[]).append((d,int(next(iter(peaks)))))
    return match,anchors


def precedence(points):
    """Only separated depth ranges vote. Interleaving A B A gives no A/B precedence."""
    groups = {}
    for d,p in points:
        groups.setdefault(p,[]).append(d)
    return [(p,q) for p,x in groups.items() for q,y in groups.items() if max(x)<min(y)]


def violations(bank,pairs):
    rank = bank.argsort(axis=1)
    v = np.zeros(len(bank),int)
    for p,q in pairs:
        v += rank[:,p]>rank[:,q]
    return v


def extend(bank,points,lo,hi,limit=64):
    """Preserve original orders. Add interleavings guided by matched depths in bin units."""
    pairs = precedence(points)
    if not pairs:
        return bank
    mid = (lo+hi)/2
    target = mid.copy()
    for p in {p for _,p in points}:
        target[:,p] = np.mean([d+.5 for d,k in points if k==p])
    candidate = np.unique(target.argsort(axis=1,kind="stable"),axis=0)
    seen = set(map(tuple,bank))
    new = [row for row in candidate if tuple(row) not in seen]
    if not new:
        return bank
    extra = np.asarray(new,dtype=bank.dtype)
    # Prefer proximity to the original relative ranks when proposals exceed the budget.
    distance = abs(extra.argsort(1)[:,None]-bank.argsort(1)[None]).sum(2).min(1)
    return np.vstack((bank,extra[distance.argsort(kind="stable")[:limit]]))


def refine(order,edges,points,reserve=.1):
    """Move ordered boundaries minimally to contain anchored bins, retaining positive widths.

    Units are depth bins. Infeasible combinations keep the original geometry.
    Subtract cumulative minimum widths so residual boundaries are nondecreasing.
    """
    if not 0<reserve<=1 or np.any(np.diff(edges)<=0):
        raise ValueError("Positive widths and reserve in (0,1] required")
    if not points:
        return edges,True
    rank = np.argsort(order)
    minimum = (edges-edges[0])*reserve
    lower = np.full(len(edges),edges[0],float)
    upper = np.full(len(edges),edges[-1]-minimum[-1],float)
    for d,p in points:
        i = rank[p]
        upper[i] = min(upper[i], d-minimum[i])
        lower[i+1] = max(lower[i+1],d+1-minimum[i+1])
    lower = np.maximum.accumulate(lower)
    upper = np.minimum.accumulate(upper[::-1])[::-1]
    if np.any(lower>upper+1e-9):
        return edges,False
    adjusted = np.clip(edges-minimum,lower,upper)+minimum
    adjusted[[0,-1]] = edges[[0,-1]]
    return adjusted,True


def boundary_support(s,keep,anchors):
    """Union positive overlaps across survivors. No choice between tied orders."""
    live = np.zeros_like(s.live)
    flags = np.zeros(len(keep),np.int8)
    changes = []
    for r,(lo,hi) in s.bounds.items():
        first,last = s.offset[r:r+2]
        chosen = np.flatnonzero(keep[first:last])
        if not len(chosen):
            raise ValueError("Missing retained order")
        orders = s.permutations(r)
        for j in chosen:
            perm = orders[j]
            old = np.r_[lo[j,perm[0]],hi[j,perm]]/s.step_um
            new,ok = refine(perm,old,anchors.get(r,[]))
            changed = abs(new-old).max()>1e-8
            flags[first+j] = -1 if not ok else int(changed)
            if changed:
                changes.append((first+j,new))
            for p,left,right in zip(perm,new[:-1],new[1:]):
                live[s.start[r]+p,int(np.floor(left+1e-9)):int(np.ceil(right-1e-9))] = True
    return live,flags,changes
