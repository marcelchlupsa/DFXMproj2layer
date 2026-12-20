"""Conditional angular support along projected rays. No layer observations."""
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra


def interval_ids(mask):
    """Globally unique runs, zero outside. Never join neighboring rays."""
    start = mask & ~np.pad(mask[:, :-1], ((0, 0), (1, 0)))
    return np.where(mask, start.cumsum().reshape(mask.shape), 0).astype("i4")


def occupancy(total, material, fraction=.5):
    """Only sampled bins enter the fraction test."""
    return (total > 0) & (material >= fraction * total)


def edge_seeds(envelope, window, ray, ok, linked):
    """Short envelope, one substantial window run, one linked eligible peak."""
    if not envelope.any():
        raise ValueError("Empty envelope")
    depth = np.arange(envelope.shape[1])
    span = np.where(envelope,depth+1,0).max(1) - np.where(
        envelope,depth,envelope.shape[1]).min(1)
    span = np.maximum(span,0)
    cut = np.percentile(span[span>0],25)
    n = np.bincount(ray[ok],minlength=len(span))
    starts = window & ~np.pad(window[:,:-1],((0,0),(1,0)))
    short = (span>0)&(span<=cut)
    clean = short & (starts.sum(1)==1) & (window.sum(1)>=2) & (n==1)
    return span,short,clean[ray]&ok&linked


def propagate(window, ray, ok, seeds, edges, status, direct):
    """Return per-peak depth costs. Inf denotes no seed path, including gaps.

    Population mode collapses each continuous contrast interval to one node.
    Direct mode keeps every occupied depth bin as a separate candidate per
    observation and allows local angular competitors before segmentation.
    """
    active = window[ray] & ok[:,None]
    node = np.zeros(active.shape,np.int32)
    if direct:
        node[active] = np.arange(1,active.sum()+1)
        keep = (edges["distance"]<=.10)&(edges["cosine"]>=.30)
    else:
        node = interval_ids(active)
        keep = status==1
    cost = np.full(active.shape,np.inf,dtype="f")
    sources = np.unique(node[seeds & ok])
    sources = sources[sources>0]
    if not len(sources):
        return cost
    i,j = edges["left"][keep],edges["right"][keep]
    k,z = np.nonzero(active[i]&active[j])
    a,b = node[i[k],z],node[j[k],z]
    values = 1 + edges["distance"][keep][k]/.10 + 1-edges["cosine"][keep][k]
    if direct:
        p,d = np.nonzero(active[:,:-1]&active[:,1:])
        a,b = np.r_[a,node[p,d]],np.r_[b,node[p,d+1]]
        values = np.r_[values,np.ones(len(p))]
    else:
        # A wide overlap is one edge, irrespective of its width.
        _,unique = np.unique(a.astype("i8")*(int(node.max())+1)+b,return_index=True)
        a,b,values = a[unique],b[unique],values[unique]
    n = int(node.max())+1
    graph = sparse.csr_matrix((values,(a,b)),shape=(n,n))
    dist = dijkstra(graph,directed=False,indices=sources,min_only=True)
    cost[active] = dist[node[active]]
    return cost


def resolve(cost, ray, shape):
    """Count competing reachable parents. Only a single parent earns a label."""
    peak,z = np.nonzero(np.isfinite(cost))
    where = ray[peak],z
    count = np.zeros(shape,"i4")
    np.add.at(count,where,1)
    assignment = np.full(shape,-1,"i4")
    assignment[where] = peak
    assignment[count>1] = -2
    return assignment,count
