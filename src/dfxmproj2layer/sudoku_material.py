"""Map cumulative candidate-material segments back to physical depth."""
import numpy as np


def physical_bounds(bounds,mask,pitch):
    """Map starts to the next run and ends to the previous run at a gap."""
    bins = np.flatnonzero(mask)
    lo,hi = (v/pitch for v in bounds)
    i = np.floor(lo+1e-9).astype(int).clip(0,len(bins)-1)
    j = (np.ceil(hi-1e-9).astype(int)-1).clip(0,len(bins)-1)
    return (bins[i]+lo-i)*pitch,(bins[j]+hi-j)*pitch


def overlap_length(low,high,left,right,pitch,slack=0.):
    """Intersect physical segments masked by two independently sampled paths.

    For the drift gate expand each path by half the allowed displacement.
    Slack below one pitch keeps separate runs disjoint after expansion.
    """
    if not 0<=slack<pitch:
        raise ValueError("Masked path drift must be smaller than a depth bin")
    def runs(mask):
        edges = np.flatnonzero(np.diff(np.r_[False,mask,False]))*pitch
        return edges[::2]-slack/2,edges[1::2]+slack/2
    a,b = runs(left)
    c,d = runs(right)
    start = np.maximum(a[:,None],c)
    end = np.minimum(b[:,None],d)
    good = end>start
    if not good.any():
        return np.zeros_like(low)
    # Disjoint intersections in physical order. Integrate only the common path.
    knots = np.column_stack([start[good],end[good]]).ravel()
    cumulative = np.r_[0,np.cumsum((end-start)[good])]
    values = np.repeat(cumulative,2)[1:-1]
    return np.maximum(0.,np.interp(high+slack/2,knots,values)-np.interp(low-slack/2,knots,values))
