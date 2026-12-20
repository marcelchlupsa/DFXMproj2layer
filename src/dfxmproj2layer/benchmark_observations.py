"""DARLING observations and historical comparison solver on a configurable grid."""
import numpy as np
from scipy import sparse
from scipy.spatial.distance import cdist

from .blind import label
from .partition_cube import combine, components
from .populations import candidates, segment
from .ray_assignment import edge_seeds, propagate, resolve


def catalogs(signal,grid,sigma):
    """Read signed rows in chunks, retain sparse thresholded angular domains."""
    nphi,nmu = grid.shape[1:]
    cells = nphi*nmu
    border = np.ones((nphi,nmu),bool)
    border[1:-1,1:-1] = False
    blocks = {3:[],6:[]}
    for start in range(0,len(signal),1024):
        signed = signal[start:start+1024]
        for cut,bank in blocks.items():
            retained = np.where(signed>=cut*sigma,signed,0.)
            tags = label(retained.reshape(-1,nphi,nmu)).reshape(retained.shape)
            r,k = np.nonzero(retained)
            keys,idx = np.unique(r*cells+tags[r,k]-1,return_inverse=True)
            prof = sparse.csr_matrix((retained[r,k],(idx.ravel(),k)),shape=(len(keys),cells))
            bank.append((keys//cells+start,prof))
    out = {}
    for cut,bank in blocks.items():
        rays = np.concatenate([r for r,_ in bank])
        prof = sparse.vstack([p for _,p in bank],format="csr")
        integral = prof.sum(1,dtype=float).A1
        angle = prof@grid.reshape(2,-1).T/integral[:,None]
        ok = (prof.getnnz(axis=1)>=3)&(prof[:,border.ravel()].getnnz(axis=1)==0)
        out[cut] = dict(ray=rays,profiles=prof,integral=integral,angle=angle,eligible=ok,
                        sigma_integral=sigma*np.sqrt(prof.getnnz(axis=1)))
    return out


def assignments(obs,shape,support,envelope):
    """Reuse historical eligibility, links, seed tests, propagation and hybrid rules."""
    ray,ok,angles,prof = (obs[k] for k in ("ray","eligible","angle","profiles"))
    profile_keys = np.column_stack((ray%shape[1],ray//shape[1]))
    code,edges = candidates(profile_keys,angles,prof,ok) if len(ray) else (
        np.empty(0,int),{n:np.empty(0,dtype=t) for n,t in
         [('left',int),('right',int),('distance',float),('reciprocal',bool),('cosine',float)]})
    group,status = segment(code,edges,ok)
    linked = np.zeros(len(ray),bool)
    for key in ("left","right"):
        linked[edges[key][status==1]] = True
    _,short,seed = edge_seeds(envelope,support,ray,ok,linked)
    picks,costs = {},{}
    for method in ("population","direct"):
        cost = propagate(support,ray,ok,seed,edges,status,method=="direct")
        picks[method],_ = resolve(cost,ray,support.shape)
        peak,depth = np.nonzero(np.isfinite(cost))
        costs[method] = dict(peak=peak,depth=depth,cost=cost[peak,depth])
    picks["hybrid"] = combine(picks["population"],picks["direct"],cost,ray)
    del cost
    results = {}
    for method,pick in picks.items():
        region = components(pick,group,shape) if (pick>=0).any() else np.full(pick.shape,-1)
        results[method] = dict(assignment=pick,component=region,**costs.get(method,{}))
    return dict(group=group,seed=seed,short=short),dict(status=status,**edges),results


def extend_integrals(high,low):
    """Only extend where a low-threshold domain and a high domain map one-to-one."""
    cells = high["profiles"].shape[1]
    def coordinates(obs):
        r,c = obs["profiles"].nonzero()
        return r,obs["ray"][r]*cells+c
    hi,hk = coordinates(high)
    li,lk = coordinates(low)
    order = np.argsort(lk)
    pos = np.searchsorted(lk[order],hk)
    if len(pos)==0:
        return high["integral"].copy(),high["sigma_integral"].copy(),np.empty(0,int)
    assert pos.max()<len(lk) and np.array_equal(lk[order[pos]],hk)
    pairs = np.unique(np.column_stack((hi,li[order[pos]])),axis=0)
    a,b = pairs.T
    n = np.bincount(a,minlength=len(high["ray"]))
    m = np.bincount(b,minlength=len(low["ray"]))
    only = (n[a]==1)&(m[b]==1)
    adopted = np.full(len(high["ray"]),-1,int)
    adopted[a[only]] = b[only]
    sums = high["integral"].copy()
    sigma = high["sigma_integral"].copy()
    sums[a[only]] = low["integral"][b[only]]
    sigma[a[only]] = low["sigma_integral"][b[only]]
    return sums,sigma,adopted


def signed_aperture(signal,grid,obs,sample_rays,radius=.45):
    """Signed sums using mutually exclusive angular apertures around eligible centers."""
    angle = obs["angle"]
    cells = grid.reshape(2,-1).T
    result = np.full(len(angle),np.nan)
    counts = np.zeros(len(angle),int)
    for ray in sample_rays:
        left,right = np.searchsorted(obs["ray"],[ray,ray+1])
        ids = np.arange(left,right)
        ids = ids[obs["eligible"][ids]]
        if not len(ids):
            continue
        dist = cdist(cells,angle[ids])
        k = dist.argmin(1)
        hit = dist[np.arange(len(cells)),k]<=radius
        # Equal-distance sectors remain unassigned, including duplicate centers.
        hit &= (dist==dist.min(1,keepdims=True)).sum(1)==1
        result[ids] = np.bincount(k[hit],weights=signal[ray,hit],minlength=len(ids))
        counts[ids] = np.bincount(k[hit],minlength=len(ids))
    return result,counts
