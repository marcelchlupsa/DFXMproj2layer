"""Continuous paths and sampled support for synthetic benchmark controls."""
from dataclasses import dataclass
import numpy as np

from .cylinder import limits


@dataclass(frozen=True)
class Detector:
    pitch: float
    u: np.ndarray
    v: np.ndarray
    depth: np.ndarray
    beta: float

    @property
    def uv(self):
        return tuple(a.ravel() for a in np.meshgrid(self.u,self.v))

    @property
    def c(self):
        return np.cos(np.deg2rad(self.beta))

    @property
    def tangent(self):
        return np.tan(np.deg2rad(self.beta))


def centers(n,pitch):
    return (np.arange(n)-(n-1)/2)*pitch


def footprints(det,sub):
    u,v = det.uv
    for y in centers(sub,det.pitch/sub):
        for x in centers(sub,det.pitch/sub):
            yield u+x,v+y


def coarse_average(array,shape,factor=4):
    ny,nx = shape
    return array.reshape(ny//factor,factor,nx//factor,factor,*array.shape[1:]).mean((1,3)).reshape(
        -1,*array.shape[1:])


def parent_paths(cells,u,v,beta):
    """Intersect each convex parent in beam depth, then clip to exact cylinder."""
    c,s = np.cos(np.deg2rad(beta)),np.sin(np.deg2rad(beta))
    lower,upper = limits(u,v,beta)
    xyz = np.array([np.zeros_like(u),u,v/c])
    d = np.array([1,0,s/c])
    path = np.empty((len(u),len(cells),2))
    for j,cell in enumerate(cells):
        n = cell.equations[:,:3]
        rhs = -cell.equations[:,3,None]-n@xyz
        rate = n@d
        positive,negative = rate>1e-12,rate< -1e-12
        lo = np.maximum(lower,(rhs[negative]/rate[negative,None]).max(0))
        hi = np.minimum(upper,(rhs[positive]/rate[positive,None]).min(0))
        if (~(positive|negative)).any():
            hi = np.where((rhs[~(positive|negative)]>=0).all(0),hi,lo)
        path[:,j] = np.stack((lo,np.maximum(lo,hi)),axis=1)
    np.testing.assert_allclose(np.diff(path,axis=2).sum(1).ravel(),upper-lower,atol=1e-8,rtol=0)
    return path


def sphere_placement(radius,count,seed):
    """Seeded subset of a jittered cubic lattice, wholly internal and disjoint."""
    stride = 2*radius+.8
    axis = np.arange(-int(50/stride),int(50/stride)+1)*stride
    xyz = np.stack(np.meshgrid(axis,axis,axis,indexing="ij"),-1).reshape(-1,3)
    rng = np.random.default_rng(seed)
    xyz += rng.uniform(-.15,.15,xyz.shape)
    inside = (np.linalg.norm(xyz[:,:2],axis=1)+radius<50)&(abs(xyz[:,2])+radius<50)
    valid = xyz[inside]
    if count>len(valid):
        raise ValueError("Too few disjoint interior sites")
    chosen = valid[rng.permutation(len(valid))[:count]]
    return chosen,int((~inside).sum()),int(len(valid)-count)


def sphere_intervals(u,v,c,xyz,radius):
    """Return exact sphere intersection in D (not t)."""
    s = np.sqrt(1-c*c)
    d,y,h = xyz
    gap = radius**2-(u-y)**2-(v-(h*c-d*s))**2
    half = np.sqrt(np.maximum(0,gap))*c
    mid = d*c*c+(h-v/c)*s*c
    return mid-half,mid+half


def plate_intervals(u,v,c,spec):
    xyz = np.array([np.zeros_like(u),u,v/c])
    a = spec.axes@xyz
    b = spec.axes@np.array([1.,0.,np.sqrt(1-c*c)/c])
    for bounds in spec.intervals():
        lo,hi = np.full(len(u),-50.),np.full(len(u),50.)
        for x,d,(left,right) in zip(a,b,np.reshape(bounds,(3,2))):
            if abs(d)<1e-12:
                hi = np.where((x>=left)&(x<right),hi,lo)
            else:
                l,r = (left-x)/d,(right-x)/d
                lo = np.maximum(lo,np.minimum(l,r))
                hi = np.minimum(hi,np.maximum(l,r))
        yield lo,np.maximum(lo,hi)


def beta_lengths(paths,gaps,c):
    a,b = paths.transpose(2,0,1)
    out = b-a
    for lo,hi in gaps:
        out -= np.maximum(0,np.minimum(hi[:,None],b)-np.maximum(lo[:,None],a))
    assert out.min()>-1e-8
    return np.maximum(out,0)/c


def boundary_paths(u,slope,mirror):
    """Symmetric depth support. Reversing depth keeps both lengths identical."""
    left = np.full_like(u,-45.)
    right = -left
    cut = np.clip(slope*u,-45,45)
    if mirror:
        return np.stack([np.stack([-cut,right],1),np.stack([left,-cut],1)],1)
    return np.stack([np.stack([left,cut],1),np.stack([cut,right],1)],1)
