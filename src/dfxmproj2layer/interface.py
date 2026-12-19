"""Exact parallel rays through a homogeneous slab with one planar interface."""
import numpy as np


def chords(x, thickness, slope, midpoint=0.):
    """B occupies x >= midpoint + slope*(z - thickness/2). Return A,B lengths."""
    x = np.asarray(x, dtype=float)
    if (x.ndim != 1 or not np.isfinite(x).all() or thickness <= 0 or
            not np.isfinite([thickness,slope,midpoint]).all()):
        raise ValueError("Need finite coordinates and positive thickness")
    if slope == 0.:
        b = (x >= midpoint)*thickness
    else:
        crossing = np.clip(thickness/2+(x-midpoint)/slope,0.,thickness)
        b = crossing if slope > 0 else thickness-crossing
    return np.column_stack((thickness-b,b))


def project(lengths, profiles, ratio):
    """Unit integrated scattering per µm for A and ratio times that for B."""
    lengths = np.asarray(lengths, dtype=float)
    profiles = np.asarray(profiles, dtype=float)
    if not (ratio>0 and np.isfinite(ratio) and lengths.ndim==profiles.ndim==2
            and lengths.shape[1]==profiles.shape[0]==2 and np.isfinite(lengths).all()
            and np.all(lengths>=0) and np.all(profiles>=0)
            and np.allclose(profiles.sum(axis=1),1,rtol=0,atol=1e-12)):
        raise ValueError("Invalid chords, ratio or normalized pair")
    return (lengths*[1.,ratio]) @ profiles
