"""One-based MATLAB XYZ row-vector transforms. Volumes index [y,x,z]."""
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation


def rigid_fit(x, y, sigma, scale=1., starting_rotation=None):
    """Weighted fit from PCT x to DFXM y, given a fixed relative pixel pitch."""
    x = x * scale
    a, b = x - x.mean(0), y - y.mean(0)
    if starting_rotation is None:
        u, _, vt = np.linalg.svd(a.T @ b)
        starting_rotation = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    t = y.mean(0) - x.mean(0) @ starting_rotation
    spread = max(1, *(np.sqrt(np.mean(np.sum(z*z, axis=1))) for z in (a,b)))
    q0 = np.r_[Rotation.from_matrix(starting_rotation.T).as_rotvec(), t/spread]

    def unpack(q):
        return Rotation.from_rotvec(q[:3]).as_matrix().T * scale, q[3:]*spread

    def cost(q):
        m, offset = unpack(q)
        return np.sum(((y - x/scale @ m - offset)/sigma)**2)

    result = minimize(cost, q0, method="Nelder-Mead",
                      options=dict(xatol=1e-10, fatol=1e-10, maxiter=10000))
    if not result.success:
        raise RuntimeError(result.message)
    return unpack(result.x)


def affine(m, offset):
    transform = np.eye(4)
    transform[:3,:3], transform[3,:3] = m, offset
    return transform


def centers(n, resized):
    return (np.arange(n)+.5)*resized/n + .5


def pull_xyz(xyz, transform):
    """Map one-based DFXM coordinates back into the one-based cropped PCT grid."""
    return (xyz-transform[3,:3]) @ np.linalg.inv(transform[:3,:3])
