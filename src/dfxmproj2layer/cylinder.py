"""Clipping the existing 100 µm polycrystal in D,U,H. Lengths in µm."""
import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection
from .grain_cube import ordered


def limits(u, v, beta):
    """D bounds of a center ray. Empty intersections have zero length."""
    s, c = np.sin(np.deg2rad(beta)), np.cos(np.deg2rad(beta))
    radius = np.sqrt(np.maximum(0., 2500.-np.asarray(u)**2))
    lo = np.maximum(-radius, (-50*c-v)/s)
    hi = np.minimum(radius, (50*c-v)/s)
    return lo, np.maximum(lo,hi)


def clip_paths(paths, lo, hi):
    a = np.maximum(paths[...,0],lo[:,None])
    b = np.minimum(paths[...,1],hi[:,None])
    return np.stack([a,np.maximum(a,b)],axis=-1)


def cylinder_planes(n,outer):
    angle = (np.arange(n)+.5)*2*np.pi/n
    apothem = 50 if outer else 50*np.cos(np.pi/n)
    return np.c_[np.cos(angle),np.sin(angle),np.zeros(n),np.full(n,-apothem)]


def solid_bounds(cells, n, outer):
    """Inscribed or circumscribed prism gives one side of a volume/contact bound."""
    sides = cylinder_planes(n,outer)
    volumes,extents = [],[]
    areas = np.zeros((len(cells),len(cells)))
    for i,cell in enumerate(cells):
        planes = np.vstack([cell.equations,sides])
        vertices = HalfspaceIntersection(planes,cell.seed).intersections
        volumes.append(ConvexHull(vertices).volume)
        extents.append([vertices[:,0].min(),vertices[:,0].max()])
        for j,other in enumerate(cells[:i]):
            normal = other.seed-cell.seed
            normal /= np.linalg.norm(normal)
            mid = .5*(other.seed+cell.seed)
            face = vertices[np.abs((vertices-mid)@normal)<1e-8]
            if len(face)>=3:
                poly = face[ordered(face,normal)]-mid
                area = .5*np.cross(poly,np.roll(poly,-1,axis=0)).sum(0)@normal
                if area>1e-7:
                    areas[i,j] = areas[j,i] = area
    return np.array(volumes),np.array(extents),areas


def footprint(u,v,size,beta,order):
    """Average inclined path and illuminated fraction over a square footprint.

    Integrate the cap-clipped height interval exactly in v. Integrate U
    by midpoint quadrature after substitution U = R sin(theta).
    """
    s,c = np.sin(np.deg2rad(beta)),np.cos(np.deg2rad(beta))
    a,b = np.arcsin(np.clip((u+size*np.array([-.5,.5]))/50,-1,1))
    theta = a+(b-a)*(np.arange(order)+.5)/order
    half = 50*np.cos(theta)
    weight = (b-a)*half/(order*size)
    # Integrate the trapezoidal projection of a horizontal strip.
    x,y = v-size/2,v+size/2
    low,high = 50*c-half*s,50*c+half*s
    def primitive(z):
        return sum(sign*np.maximum(z-k,0)**2 for sign,k in
                   [(1,-high),(-1,-low),(-1,low),(1,high)])/(2*s*c)
    length = np.sum(weight*(primitive(y)-primitive(x)))/size
    illuminated = np.sum(weight*np.maximum(0,np.minimum(high,y)-np.maximum(-high,x)))/size
    return length,illuminated
