"""Candidate populations on a measured face-neighbor lattice, with auditable links."""
import numpy as np
from scipy import sparse


def candidates(sites, centers, profiles, eligible):
    """All positive-axis face neighbors. Retain nonreciprocal alternatives."""
    sites = np.asarray(sites,dtype=int)
    if np.any(sites<0) or not np.isfinite(centers).all():
        raise ValueError("Invalid coordinates")
    shape = sites.max(0)+2
    code = np.ravel_multi_index(sites.T,shape)
    ids = np.flatnonzero(eligible)
    ids = ids[np.argsort(code[ids],kind="stable")]
    keys = code[ids]
    links = []
    for step in np.eye(sites.shape[1],dtype=int):
        jump = np.ravel_multi_index(step,shape)
        lo = np.searchsorted(keys,keys+jump)
        count = np.searchsorted(keys,keys+jump,side="right")-lo
        a = np.repeat(ids,count)
        b = ids[np.repeat(lo-np.cumsum(count)+count,count)+np.arange(len(a))]
        gap = np.linalg.norm(centers[a]-centers[b],axis=1)
        left = np.full(len(sites),np.inf)
        right = left.copy()
        np.minimum.at(left,a,gap)
        np.minimum.at(right,b,gap)
        links.append((a,b,gap,(gap==left[a])&(gap==right[b])))
    a,b,gap,mutual = [np.concatenate(v) for v in zip(*links)]
    norm = np.sqrt(profiles.multiply(profiles).sum(1).A1)
    dot = profiles[a].multiply(profiles[b]).sum(1).A1
    cosine = dot/np.maximum(norm[a]*norm[b],1e-30)
    return code,dict(left=a,right=b,distance=gap,reciprocal=mutual,cosine=cosine)


def segment(code, edges, eligible, angle=.10, min_cos=.30):
    """Strongest angular links first. No population can visit one site twice."""
    n = len(code)
    root = np.arange(n)
    cells = [{s} for s in code]
    def find(i):
        while root[i]!=i:
            root[i] = root[root[i]]
            i = root[i]
        return i
    gap,cos = edges["distance"],edges["cosine"]
    ids = np.flatnonzero(edges["reciprocal"] & (gap<=angle) & (cos>=min_cos))
    status = np.zeros(len(gap),np.int8)
    for k in ids[np.lexsort((-cos[ids],gap[ids]))]:
        i,j = find(edges["left"][k]),find(edges["right"][k])
        if i!=j:
            if not cells[i].isdisjoint(cells[j]):
                status[k] = -1
                continue
            if len(cells[j])>len(cells[i]):
                i,j = j,i
            root[j] = i
            cells[i].update(cells[j])
            cells[j].clear()
        status[k] = 1
    labels = np.full(n,-1,int)
    labels[eligible] = np.unique([find(i) for i in np.flatnonzero(eligible)],return_inverse=True)[1]
    return labels,status


def moments(group, centers, weights):
    """Paired angular means and radial RMS spreads, one row per distinct site."""
    group = np.asarray(group)
    weights = np.asarray(weights)
    if np.any(weights<=0) or np.any(group<0):
        raise ValueError("Use eligible positive sites only")
    norm = np.bincount(group,weights)
    if np.any(norm==0):
        raise ValueError("Expected consecutive population indices")
    mean = np.stack([np.bincount(group,weights*c)/norm for c in centers.T],axis=1)
    r2 = np.sum((centers-mean[group])**2,axis=1)
    return mean,np.sqrt(np.bincount(group,weights*r2)/norm)


def group_sites(pop, pixel, profiles):
    """Coalesce multiple members of one layer population reaching a projected site."""
    key,idx = np.unique(np.stack([pop,pixel],axis=1),axis=0,return_inverse=True)
    reducer = sparse.csr_matrix((np.ones(len(idx)),(idx,np.arange(len(idx)))),
                                shape=(len(key),len(idx)))
    return key,reducer@profiles


def window_edges(rows, cols):
    """Perimeter of the observed union on a regular grid, in pixel edges."""
    mask = set(zip(rows,cols))
    return sum((y+j,x+i) not in mask for y,x in mask for j,i in [(1,0),(-1,0),(0,1),(0,-1)])
