"""Controlled parallel lamellae in D,U,H (µm). Truth construction only."""
from dataclasses import dataclass
import numpy as np
from scipy.ndimage import label
from scipy.spatial import ConvexHull, HalfspaceIntersection

from .cylinder import cylinder_planes


@dataclass(frozen=True)
class Plates:
    tilt: float = 0.
    plane: str = "DH"
    width: float = 6.25
    # Repeat this list of transverse spans on successive alpha slabs.
    spans: tuple = ((-100.,100.),)
    single: bool = False
    height: float = 100.  # half length along the second tangent
    origin: float = 0.

    @property
    def axes(self):
        c,s = np.cos(np.deg2rad(self.tilt)),np.sin(np.deg2rad(self.tilt))
        if self.plane=="DH":
            return np.array([[c,0,s],[0,1,0],[-s,0,c]])
        if self.plane!="DU" or self.spans!=((-100.,100.),):
            raise ValueError("Finite spans use the DH family")
        return np.array([[c,s,0],[-s,c,0],[0,0,1]])

    @property
    def edges(self):
        q = self.origin+self.width*(np.arange(2) if self.single else np.arange(-14,15))
        if not self.single and (q[0]>-71 or q[-1]<71):
            raise ValueError("Periodic edge range must cover the cylinder")
        x = np.unique(self.spans)
        y = np.array([-self.height,self.height])
        return q,x[abs(x)<80],y[abs(y)<80]

    def intervals(self):
        for j in ([0] if self.single else range(-7,7)):
            a = self.origin+2*j*self.width
            yield a,a+self.width,*self.spans[j%len(self.spans)],-self.height,self.height

    def alpha(self,local):
        q,x,y = local
        result = np.zeros_like(q,dtype=bool)
        for a,b,l,r,d,e in self.intervals():
            result |= (q>=a)&(q<b)&(x>=l)&(x<r)&(y>=d)&(y<e)
        return result

    def coordinates(self,xyz):
        return np.einsum("ij,j...->i...",self.axes,xyz)

    def indices(self,local):
        return tuple(np.searchsorted(e,a,side="right") for e,a in zip(self.edges,local))

    def bands(self):
        cell_centers = []
        for x in self.edges:
            edges = np.r_[-110,x,110]
            cell_centers.append((edges[:-1]+edges[1:])/2)
        return ~self.alpha(np.meshgrid(*cell_centers,indexing="ij"))


def split(points,axis,cuts):
    """Partition a convex body at parallel planes. Hull triangulation includes all edges."""
    for i,t in enumerate(cuts):
        delta = points[:,axis]-t
        if delta.min()>=-1e-9:
            continue
        if delta.max()<=1e-9:
            yield i,points
            return
        faces = ConvexHull(points).simplices
        a,b = faces.ravel(),np.roll(faces,-1,axis=1).ravel()
        crossing = (delta[a]<0)&(delta[b]>=0) | (delta[b]<0)&(delta[a]>=0)
        a,b = a[crossing],b[crossing]
        ratio = delta[a]/(delta[a]-delta[b])
        face = points[a]+ratio[:,None]*(points[b]-points[a])
        face = np.unique(np.round(face,10),axis=0)
        yield i,np.vstack((points[delta<0],face))
        rest = np.vstack((points[delta>0],face))
        points = rest[ConvexHull(rest).vertices]
    yield len(cuts),points


def volumes(spec,cells,n,outer):
    sides = cylinder_planes(n,outer)
    if spec.plane=="DU" and outer:
        # The exact circular support function along any transverse normal is 50.
        # Do not create outer-prism slivers beyond the tangent planes.
        normal = spec.axes[0]
        sides = np.vstack((sides,np.r_[normal,-50],np.r_[-normal,-50]))
    cuts = spec.edges
    result = np.zeros((len(cells),*(len(x)+1 for x in cuts)))
    for h,cell in enumerate(cells):
        vertices = HalfspaceIntersection(np.vstack((cell.equations,sides)),cell.seed).intersections
        points = np.unique(np.round(vertices@spec.axes.T,10),axis=0)
        for i,q in split(points,0,cuts[0]):
            for j,x in split(q,1,cuts[1]):
                for k,y in split(x,2,cuts[2]):
                    result[h,i,j,k] = ConvexHull(y).volume
        np.testing.assert_allclose(result[h].sum(),ConvexHull(vertices).volume,atol=1e-5,rtol=0)
    return result


def topology(spec,cells,n=256):
    """Bound every cell. Adjacent occupied boxes share area inside a convex body."""
    low,high = [volumes(spec,cells,n,outside) for outside in (False,True)]
    assert (high>=low-1e-5).all()
    np.testing.assert_array_equal(low>0,high>0)
    whole = np.pi*250000
    assert low.sum()<=whole<=high.sum()
    mask = spec.bands()
    beta = (low>0)&mask
    physical,num = label(beta.any(0))
    indices = np.full(low.shape,-1,"i4")
    pieces = []
    for parent,active in enumerate(beta):
        ids,count = label(active)
        for k in range(1,count+1):
            sel = ids==k
            indices[parent,sel] = len(pieces)
            q = np.nonzero(sel)[0][0]
            region, = np.unique(physical[sel])
            band = 0 if spec.single else (q-15)//2
            pieces.append((parent,band,region,low[parent][sel].sum(),high[parent][sel].sum()))
    parts = np.array(pieces,dtype=[("parent","i4"),("band","i4"),("region","i4"),
                                    ("lower","f8"),("upper","f8")])
    bounds = np.array([low[:,~mask].sum(),high[:,~mask].sum()])/whole
    assert bounds[1]-bounds[0]<.0002
    return parts,indices,bounds,num


def sample(spec,lookup,grain,xyz):
    local = spec.coordinates(xyz)
    truth = lookup[(grain,*spec.indices(local))]
    truth[grain<0] = -1
    np.testing.assert_array_equal(truth>=0,(grain>=0)&~spec.alpha(local))
    return truth,local


def trace(spec,paths,uv,c,lookup,parts):
    """Cut each nonempty parent path exactly at the plane crossings, then group runs."""
    u,v = uv
    sine = np.sqrt(1-c*c)
    start = spec.axes@np.array([np.zeros_like(u),u,v/c])
    slope = spec.axes@np.array([1.,0.,sine/c])
    cuts = [(edge[None,:]-a[:,None])/b for edge,a,b in zip(spec.edges,start,slope)
            if len(edge) and abs(b)>1e-12]
    planes = np.hstack(cuts) if cuts else np.empty((len(u),0))
    length = np.zeros((len(u),len(parts)))
    edges = spec.edges
    segments = []
    for r,row in enumerate(paths):
        last = -np.inf
        run = 0
        for h in np.argsort(row[:,0]):
            a,b = row[h]
            if b-a<=1e-9:
                continue
            inner = planes[r]
            points = np.sort(np.r_[a,inner[(inner>a)&(inner<b)],b])
            for l,t in zip(points[:-1],points[1:]):
                if t-l<=1e-9:
                    continue
                local = start[:,r]+slope*((t+l)/2)
                piece = lookup[(h,*[np.searchsorted(e,x,side="right")
                                    for e,x in zip(edges,local)])]
                if piece<0:
                    continue
                if l-last>1e-8:
                    run += 1
                last = t
                length[r,piece] += (t-l)/c
                segments.append((r,run,piece,l,t))
    return length,np.array(segments,dtype=[("ray","i4"),("run","i4"),("piece","i4"),
                                           ("lo","f8"),("hi","f8")])


def independent_lengths(spec,lo,hi,u,v,c):
    """Separate slab test on whole rays, without grain boundaries or component lookup."""
    origin = spec.axes@np.array([np.zeros_like(u),u,v/c])
    gradient = spec.axes@np.array([1.,0.,np.sqrt(1-c*c)/c])
    alpha = np.zeros_like(lo)
    for bounds in spec.intervals():
        a,b = lo.copy(),hi.copy()
        for x,d,(l,r) in zip(origin,gradient,np.reshape(bounds,(3,2))):
            if abs(d)<1e-12:
                b = np.where((x>=l)&(x<r),b,a)
            else:
                i,j = (l-x)/d,(r-x)/d
                a,b = np.maximum(a,np.minimum(i,j)),np.minimum(b,np.maximum(i,j))
        alpha += np.maximum(0,b-a)
    return (hi-lo-alpha)/c
