"""Convex synthetic grains in (incident depth D, transverse U, height H), in µm."""
from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection


@dataclass(frozen=True)
class Cell:
    seed: np.ndarray
    vertices: np.ndarray
    faces: tuple
    equations: np.ndarray  # outward unit normal, offset. Interior has n.x + offset <= 0
    volume: float


def sites(pitch):
    """ID 0 at the origin, 1-6 on the axes, 7-14 on the body diagonals."""
    if not np.isfinite(pitch) or pitch <= 0:
        raise ValueError("Expected a positive lattice constant")
    return pitch*np.vstack([np.zeros(3),np.eye(3),-np.eye(3),
                            np.array(list(product([-.5,.5], repeat=3)))])


def ordered(points, normal):
    """Order coplanar polygon vertices counterclockwise as seen from outside."""
    rel = points - points.mean(axis=0)
    e = rel[0]/np.linalg.norm(rel[0])
    return np.argsort(np.arctan2(rel @ np.cross(normal,e), rel @ e))


def _cell(seed, offsets, half=None):
    # In local coordinates the bisector is at half the distance to a site.
    lengths = np.linalg.norm(offsets,axis=1)
    normals = offsets/lengths[:,None]
    planes = np.column_stack((normals, -normals@seed-lengths/2))
    if half is not None:
        axes = np.vstack((np.eye(3),-np.eye(3)))
        planes = np.vstack((planes,np.column_stack((axes,np.full(6,-half)))))
    raw = HalfspaceIntersection(planes,seed).intersections
    vertices = np.unique(np.round(raw,11),axis=0)
    faces, active = [], []
    for plane in planes:
        ids = np.flatnonzero(abs(vertices@plane[:3]+plane[3]) < 1e-9)
        if len(ids) >= 3:
            faces.append(ids[ordered(vertices[ids],plane[:3])])
            active.append(plane)
    return Cell(seed,vertices,tuple(faces),np.array(active),float(ConvexHull(vertices).volume))


def build(pitch=30., side=100.):
    """First keep 14 bounding bisectors per grain. Then remove exterior neighbors."""
    seeds = sites(pitch)
    if not np.isfinite(side) or side < 3*pitch:
        raise ValueError("Cube must enclose all fifteen starting cells")
    cluster = [_cell(seed,seeds[1:]) for seed in seeds]
    cube = [_cell(seed,np.delete(seeds,i,axis=0)-seed,side/2) for i,seed in enumerate(seeds)]
    return cluster, cube


def contacts(cells):
    """Symmetric shared areas from coincident polygons. Unpaired faces are exterior."""
    areas = np.zeros((len(cells),len(cells)))
    external = {}
    for i,cell in enumerate(cells):
        for ids,plane in zip(cell.faces,cell.equations):
            pts = cell.vertices[ids]
            key = tuple(sorted(map(tuple,pts)))
            area = .5*np.cross(pts,np.roll(pts,-1,axis=0)).sum(axis=0) @ plane[:3]
            if area <= 0:
                raise ValueError("Reversed or degenerate facet")
            if key in external:
                j,other,normal = external.pop(key)
                if abs(area-other) > 1e-8 or abs(plane[:3] @ normal + 1) > 1e-10:
                    raise ValueError("Mismatched internal interface")
                areas[i,j] = areas[j,i] = area
            else:
                external[key] = (i,area,plane[:3])
    return areas, external


def section(cell, axis, position):
    """Polygon of the exact convex cell at one D, U or H coordinate."""
    pts = []
    for face in cell.faces:
        poly = cell.vertices[face]
        for a,b in zip(poly,np.roll(poly,-1,axis=0)):
            da,db = a[axis]-position,b[axis]-position
            if abs(da) < 1e-10:
                pts.append(a)
            if da*db < 0:
                pts.append(a+(b-a)*da/(da-db))
    if not pts:
        return np.empty((0,3))
    pts = np.unique(np.round(pts,10),axis=0)
    if len(pts) < 3:
        return np.empty((0,3))
    return pts[ordered(pts,np.eye(3)[axis])]


def raster(seeds, side, step):
    """Sample nearest sites in H,U,D array order. Lowest ID wins an exact tie."""
    if not np.isfinite([side,step]).all() or min(side,step) <= 0:
        raise ValueError("Expected positive side and pitch")
    n = round(side/step)
    if n < 1 or not np.isclose(n*step,side,rtol=0,atol=1e-10):
        raise ValueError("Voxel pitch must divide the cube side")
    x = (np.arange(n)+.5)*step-side/2
    labels = np.empty((n,n,n),dtype=np.uint8)
    d,u,h = np.asarray(seeds).T
    planar = (x-d[:,None,None])**2 + (x[:,None]-u[:,None,None])**2
    for j,height in enumerate(x):
        labels[j] = (planar+(height-h[:,None,None])**2).argmin(axis=0)
    return x,labels


def trace(cells, u, v, beta_deg):
    """Return ordered (ID, t_start, t_stop) for one ray, with ties resolved by ID."""
    if not np.isfinite([u,v,beta_deg]).all():
        raise ValueError("Expected finite coordinates and angle")
    s,c = np.sin(np.deg2rad(beta_deg)), np.cos(np.deg2rad(beta_deg))
    base = np.array([-v*s,u,v*c])
    direction = np.array([c,0,s])
    intervals = []
    for i,cell in enumerate(cells):
        n = cell.equations[:,:3]
        bound = -cell.equations[:,3]-n@base
        speed = n@direction
        if np.any((abs(speed)<1e-12) & (bound < -1e-10)):
            continue
        neg,pos = speed < -1e-12,speed > 1e-12
        low = np.max(bound[neg]/speed[neg])
        high = np.min(bound[pos]/speed[pos])
        if high-low > 1e-9:
            intervals.append((i,low,high))
    cuts = sorted({t for _,lo,hi in intervals for t in (lo,hi)})
    pieces = []
    for lo,hi in zip(cuts,cuts[1:]):
        if hi-lo <= 1e-9:
            continue
        ids = [i for i,a,b in intervals if a < (lo+hi)/2 < b]
        if ids:
            i = min(ids)
            if pieces and pieces[-1][0] == i and abs(pieces[-1][2]-lo) < 1e-9:
                lo = pieces.pop()[1]
            pieces.append((i,float(lo),float(hi)))
    return pieces
