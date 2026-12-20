"""Frame controls for the Stage 2D diagnostic."""
import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from src.dfxmproj2layer.stack_geometry import grid, physical, residual, excess, control_shifts


class StackTests(unittest.TestCase):
    def test_crop_and_layer_centers(self):
        # Crop midpoint is raw column 449 and row 649, inclusive MATLAB crop.
        mid = [(449-1.5)/4,(649-1.5)/4,23.5]
        np.testing.assert_allclose(grid(mid),[251,325,261.5])
        p = np.array([[1,2,0],[125,100,47]])
        np.testing.assert_allclose(grid(p)[:,2],[5.9375,517.0625])
        np.testing.assert_allclose(grid(grid(p),True),p,atol=1e-12)

    def test_rigid_only_and_reversal(self):
        r = Rotation.from_euler("xyz",[.23,-.19,.51]).as_matrix()
        np.testing.assert_allclose(physical(r)["slope"],0,atol=1e-12)
        with self.assertRaises(ValueError):
            physical(-r)

    def test_recover_shift_after_rotation_and_scale(self):
        r = Rotation.from_euler("xyz",[.33,-.19,.11]).as_matrix()
        m = r@np.array([[1.1,0,0],[.02,.98,0],[.06,-.3,1.2]])
        z = np.array([-11.,-1.,3.,9.])
        s = physical(m)["slope"]
        np.testing.assert_allclose(s,[-.05,.25])
        p = np.column_stack([2+z*0,z*0-8,z])@r.T
        q = p@m
        np.testing.assert_allclose(q[:,:2]+q[:,2,None]*s,np.tile([2.04,-7.84],(4,1)))
        np.testing.assert_allclose(residual(m,z,z[:,None]*s)["slope"],0,atol=1e-12)

    def test_excess_and_sign(self):
        nominal = [100,90,1,.8,0,-.5,0,0]
        fit = [110,75,1,.8,.03,-.54,0,0]
        s = excess(fit,nominal,[2,6])
        np.testing.assert_allclose(s,[.06,-.3])
        z = np.array([3.,8.,12.])
        q = control_shifts(z,np.array([2.,3.,5.]),s,s,z-z.mean())
        np.testing.assert_allclose(q["C"],-q["revD"])
        np.testing.assert_allclose(q["Bx"][-1]-q["Bx"][0],[3,0])
        np.testing.assert_allclose(q["By"][:,0],0)
