"""Coordinate mapping and sampling for the TF57/PCT export."""
import numpy as np

ANCHOR = np.array([251., 325., 261.5])
DETECTOR_CENTER = np.array([449., 649.])
FULL_OFFSET = np.array([-1., -1., 348.])


class Registration:
    """Model C, between zero-based full tomo3 XYZ and native detector centers."""
    def __init__(self, matrix, pitch_xy, heights, shifts):
        self.matrix = np.asarray(matrix, dtype=float)
        self.inverse_matrix = np.linalg.inv(self.matrix)
        self.pitch = np.asarray(pitch_xy, dtype=float)
        self.height = np.asarray(heights, dtype=float)
        self.centered = self.height - self.height.mean()
        self.shifts = np.asarray(shifts, dtype=float)
        if np.any(np.diff(self.height) <= 0):
            raise ValueError("Expected strictly increasing measured layer heights")

    def to_pct(self, col, row, layer):
        layer = np.asarray(layer)
        ref = np.arange(len(self.height))
        shift = np.stack([np.interp(layer, ref, s) for s in self.shifts.T], axis=-1)
        xy = (np.stack([col, row], axis=-1)-DETECTOR_CENTER)*self.pitch + shift
        local = np.concatenate([xy, np.interp(layer, ref, self.centered)[..., None]], axis=-1)
        scaled = local/self.pitch[0] + ANCHOR
        return scaled@self.inverse_matrix[:3,:3] + self.inverse_matrix[3,:3] + FULL_OFFSET

    def from_pct(self, xyz, shape):
        scaled = ((xyz-FULL_OFFSET)@self.matrix[:3,:3] + self.matrix[3,:3] - ANCHOR)
        local = scaled*self.pitch[0]
        height = local[...,2]
        knots = (self.centered[:-1]+self.centered[1:])/2
        nearest = np.searchsorted(knots, height, side="left")
        # Interpolate the coordinate correction with physical height before
        # choosing which measured sheet supplies the observation.
        shifts = np.stack([np.interp(height,self.centered,s) for s in self.shifts.T], axis=-1)
        xy = (local[...,:2]-shifts)/self.pitch + DETECTOR_CENTER
        col, row = np.moveaxis(xy,-1,0)
        # The tolerance only handles roundoff at exact source centers.
        eps = 1e-8
        covered = ((height>=self.centered[0]-eps) & (height<=self.centered[-1]+eps)
                   & (row>=-eps) & (row<=shape[0]-1+eps)
                   & (col>=-eps) & (col<=shape[1]-1+eps))
        return (col.clip(0,shape[1]-1),row.clip(0,shape[0]-1),nearest,
                abs(height-self.centered[nearest]),covered)


def masked_zsum(zsum, layer, row, col):
    """Bilinear on the nearest sheet, restricted to the nearest pixel's support."""
    iy, ix = np.floor(row+.5).astype(int), np.floor(col+.5).astype(int)
    reference = zsum[layer,iy,ix]
    positive = reference>0
    y0, x0 = np.floor(row).astype(int), np.floor(col).astype(int)
    fy, fx = row-y0, col-x0
    value = np.zeros_like(row)
    weight = np.zeros_like(row)
    for dy, wy in [(0,1-fy),(1,fy)]:
        for dx, wx in [(0,1-fx),(1,fx)]:
            tap = zsum[layer,np.minimum(y0+dy,zsum.shape[1]-1),
                       np.minimum(x0+dx,zsum.shape[2]-1)]
            use = np.isfinite(tap) & ((tap>0)==positive)
            w = np.where(use,wy*wx,0)
            value += np.where(use,tap,0)*w
            weight += w
    return np.divide(value,weight,out=reference.astype(float),where=weight>0), positive


def colorize(phi, mu, valid, key, phi_axis, mu_axis):
    """Darfix 6 lookup, phi on the first axis and mu on the second."""
    def index(values, axis):
        norm = (values[valid]-axis[0])/(axis[-1]-axis[0])
        return np.floor(norm*(len(axis)-1)).clip(0,len(axis)-1).astype(int)
    rgb = np.zeros((*phi.shape,3),dtype=key.dtype)
    rgb[valid] = key[index(phi,phi_axis),index(mu,mu_axis)]
    return rgb


def xyz_grid(x,y,z):
    return np.stack(np.broadcast_arrays(x[None,None,:],y[None,:,None],
                                        z[:,None,None]),axis=-1)
