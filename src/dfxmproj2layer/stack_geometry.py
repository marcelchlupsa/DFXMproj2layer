"""Stage 2D diagnostics. All shifts ADD to native DFXM (column, row) positions."""
import numpy as np
from scipy.linalg import polar


def grid(xyz, inverse=False):
    """Zero-based bin4 col,row,layer <-> one-based MATLAB isotropic centers."""
    ratio = np.array([1.,649/201,522/48])
    scale = np.array([4.,4.,1.])
    offset = np.array([1.5-199,1.5-549,0.])
    xyz = np.asarray(xyz)
    if inverse:
        return ((xyz-.5)/ratio-.5-offset)/scale
    return (xyz*scale+offset+.5)*ratio+.5


def physical(linear):
    """M = Q L, row vectors. L is lower triangular with positive diagonal."""
    m = np.asarray(linear)
    if m.shape != (3,3) or np.linalg.det(m)<=0:
        raise ValueError("Expected a proper 3D transformation")
    lower = np.linalg.cholesky((m.T@m)[::-1,::-1]).T[::-1,::-1]
    rotation = m @ np.linalg.inv(lower)
    np.testing.assert_allclose(rotation.T@rotation,np.eye(3),atol=1e-10)
    u,stretch = polar(m)
    correction = -lower[2,:2]/lower[2,2]
    return dict(rotation=rotation, lower=lower, slope=correction, polar_rotation=u,
                stretch=stretch, principal=np.linalg.svd(m,compute_uv=False),
                polar_inverse=np.linalg.inv(stretch)[2]-[0,0,1])


def residual(linear, height, shifts):
    """Linear trend of corrections versus the historical output height."""
    model = np.eye(3)
    model[2,:2] = np.polyfit(height,shifts,1)[0]
    return physical(linear@model)


def excess(fit, nominal, pitch):
    """Translate the TF57 residual motion back into layer coordinates."""
    fit,nominal = np.asarray(fit),np.asarray(nominal)
    jac = np.array([[fit[2],fit[7]],[fit[6],fit[3]]])
    return np.linalg.solve(jac.T,fit[4:6]-nominal[4:6])*pitch


def control_shifts(z, samx, tf, pct, old_height):
    """Centered physical corrections. Both possible motor axes and both signs."""
    x = samx-samx.mean()
    models = {"A":np.zeros((len(z),2)), "Bx":np.column_stack((x,x*0)),
              "By":np.column_stack((x*0,x)), "C":(z-z.mean())[:,None]*tf,
              "D":old_height[:,None]*pct}
    return {**models,**{"rev"+k:-v for k,v in models.items() if k!="A"}}
