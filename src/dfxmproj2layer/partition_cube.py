"""Planar alpha plates and beta pieces for the existing convex grain cube."""
import numpy as np


def pieces(bounds,width):
    """Return parent, band and limits of beta fragments. Protect against tangent cuts."""
    if width<0:
        raise ValueError("Negative plate width")
    out=[]
    for i,(lo,hi) in enumerate(bounds):
        if hi<=lo:
            raise ValueError("Degenerate parent")
        if not width:
            out.append((i,0,lo,hi))
            continue
        for j in range(int(np.floor(lo/(2*width))),int(np.ceil(hi/(2*width)))):
            a,b=max(lo,(2*j+1)*width),min(hi,(2*j+2)*width)
            if b-a>1e-9:
                out.append((i,j,a,b))
    return np.array(out,dtype=[("parent","i4"),("band","i4"),("lo","f8"),("hi","f8")])


def orientations(base,parts,step):
    """Piecewise constant centers with fixed adjacent spacing, zero within-piece gradient."""
    angle=np.deg2rad(137.5)
    phase=angle*parts["band"]+parts["parent"]*np.pi/7
    return base[parts["parent"]]+step/(2*np.sin(angle/2))*np.c_[np.cos(phase),np.sin(phase)]


def intersect(paths,parts,cosine):
    """Intersect parent chords in beam depth D with each beta interval, return t lengths."""
    a,b=paths[:,parts["parent"]].transpose(2,0,1)
    return np.maximum(0,np.minimum(b,parts["hi"])-np.maximum(a,parts["lo"]))/cosine


def combine(population,direct,dist,ray,margin=2.):
    """Use unique direct labels or a clear first arrival backed by the tracked population."""
    chosen=direct.copy()
    p,z=np.nonzero(np.isfinite(dist))
    r=ray[p]
    preferred=population[r,z]
    alt=np.full(direct.shape,np.inf)
    competitors=p!=preferred
    np.minimum.at(alt,(r[competitors],z[competitors]),dist[p[competitors],z[competitors]])
    i,j=np.nonzero((population>=0)&(direct==-2))
    leader=population[i,j]
    use=alt[i,j]>=dist[leader,j]+margin
    chosen[i[use],j[use]]=leader[use]
    return chosen


def components(assignment,group,shape):
    """Connected pieces of assigned population labels on the projected 3D grid."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    label=np.where(assignment>=0,group[np.maximum(assignment,0)],-1).reshape(*shape,-1)
    index=np.full(label.shape,-1,"i4")
    index[label>=0]=np.arange((label>=0).sum())
    pairs=[]
    for axis in range(3):
        x,y=np.moveaxis(label,axis,0),np.moveaxis(index,axis,0)
        same=(x[1:]==x[:-1])&(x[1:]>=0)
        pairs.append((y[1:][same],y[:-1][same]))
    a,b=map(np.concatenate,zip(*pairs))
    n=(index>=0).sum()
    graph=csr_matrix((np.ones(len(a),bool),(a,b)),shape=(n,n))
    index[index>=0]=connected_components(graph,directed=False)[1]
    return index.reshape(assignment.shape)


def overlap(truth,pred,total=None):
    """One-to-one spatial matching with unmatched true pieces scored zero."""
    from scipy.optimize import linear_sum_assignment
    valid=(pred>=0)&(truth>=0)
    m,n=total if total is not None else truth.max()+1,pred.max()+1
    co=np.zeros((m,n),int)
    np.add.at(co,(truth[valid],pred[valid]),1)
    sizes=np.bincount(truth[truth>=0],minlength=m)
    iou=co/(sizes[:,None]+co.sum(0)-co)
    i,j=linear_sum_assignment(-iou)
    best=np.zeros(m)
    best[i]=iou[i,j]
    # At least 5% of a true piece or a predicted component, respectively.
    fragments=((co>0)&(co>=.05*sizes[:,None])).sum(1)
    merges=(co>=.05*co.sum(0)).sum(0)
    return best,fragments,merges
