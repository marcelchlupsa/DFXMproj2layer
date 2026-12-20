"""Exploratory PCT material scores. No angular observations enter these functions."""
import numpy as np
from scipy.special import expit
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra


def reference(v):
    """Low artifact, exterior, candidate beta, candidate alpha, high artifact."""
    c = np.digitize(v,[-12.5,17.25,42.,52.75]).astype("i1")
    c[v==52.75] = 3
    c[~np.isfinite(v)] = -1
    return c


def scales(values):
    # Empirical half spacing of histogram modes, evaluated independently of peaks.
    hist,edges = np.histogram(values,bins=np.arange(34,51,.5))
    mid = (edges[:-1]+edges[1:])/2
    modes = [mid[np.argmax(np.where((mid>=lo)&(mid<hi),hist,-1))]
             for lo,hi in [(34,42),(42,50)]]
    return np.array(modes)


def phase_scores(v,width):
    """Geodesic distances from unambiguous cores over face neighbors in 2D or 3D."""
    if not np.isfinite(width) or width<=0:
        raise ValueError("Positive width required")
    shape = v.shape
    # Match the neighbor strides to the C-order linear indices below.
    x = np.ascontiguousarray(np.pad(v.astype("f"),1,constant_values=np.nan))
    a = x.ravel()
    # Do not let exterior partial-volume transitions seed a beta core.
    valid = (a>17.25)&(a<=52.75)
    beta = (a>=34)&(a<=40)
    alpha = (a>=44)&(a<=50)
    uncertain = valid & ~(alpha|beta)
    cells = np.flatnonzero(uncertain)
    index = np.full(len(a),-1,"i4")
    index[cells] = np.arange(len(cells))
    n = len(cells)
    links = []
    source_cost = np.full((2,n),np.inf,dtype=a.dtype)
    for step in np.array(x.strides)//x.itemsize:
        for ds in (step,-step):
            nbr = cells+ds
            use = np.flatnonzero(valid[nbr])
            k = nbr[use]
            penalty = 1+((a[k]-a[cells[use]])/width)**2
            # Each phase source represents several physical core voxels.
            # They are alternative edges. CSR would sum repeated coordinates.
            for costs,core in zip(source_cost,(beta,alpha)):
                adjacent = core[k]
                np.minimum.at(costs,use[adjacent],penalty[adjacent])
            ordinary = uncertain[k]
            links.append((index[k[ordinary]],use[ordinary],penalty[ordinary]))
    phase,cell = np.nonzero(np.isfinite(source_cost))
    links.append((n+phase,cell,source_cost[phase,cell]))
    i,j,cost = (np.concatenate(y) for y in zip(*links))
    graph = csr_matrix((cost,(i,j)),shape=(n+2,n+2))
    db,da = dijkstra(graph,directed=True,indices=[n,n+1])[:,:n]
    # One-sided paths can carry evidence only locally. Isolated sites stay unknown.
    db,da = np.minimum(db,12),np.minimum(da,12)
    edge = np.zeros(len(a),"f")
    edge[beta] = 1
    edge[cells] = expit((da-db)/2)
    edge[cells[(db==12)&(da==12)]] = 0
    sl = (slice(1,-1),)*len(shape)
    edge = edge.reshape(x.shape)[sl].copy()
    # Downweight the exterior transition in every refined model.
    interior = np.where(valid.reshape(x.shape)[sl],expit((v-17.25)/width),0.)
    soft = np.where(interior>0,interior*expit((42.-v)/width),0.)
    return soft,edge*interior


def chord_scores(cell,weights,shape):
    total = np.bincount(cell,minlength=np.prod(shape))
    mass = np.bincount(cell,weights,minlength=len(total))
    return (mass/np.maximum(total,1)).reshape(shape)


def runs(mask):
    return (mask & ~np.pad(mask[:,:-1],((0,0),(1,0)))).sum(1)
