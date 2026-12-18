"""Synthetic checks of the MATLAB XYZ conventions and PCT resampling."""
import unittest

import numpy as np

from src.dfxmproj2layer.registration import affine, centers, pull_xyz, rigid_fit
from experiments.export_pct import warp


class RegistrationTests(unittest.TestCase):
    def test_known_scaled_rigid_fit(self):
        x = np.array([[1,1,1], [1,7,1], [5,1,1], [2,3,9], [1,1,4]], float)
        y = 1.4 * np.column_stack([-x[:,1], x[:,0], x[:,2]]) + [20,3,-4]
        m, t = rigid_fit(x, y, np.array([1,2,4]), scale=1.4)
        np.testing.assert_allclose(x @ m + t, y, atol=1e-8, rtol=0)
        self.assertAlmostEqual(np.linalg.det(m), 1.4**3)
        np.testing.assert_allclose(pull_xyz(y, affine(m,t)), x, atol=1e-8, rtol=0)

    def test_one_based_resize(self):
        np.testing.assert_allclose(centers(2, 4), [1.5, 3.5])
        self.assertAlmostEqual(centers(48, 522).mean(), 261.5)

    def test_native_axes_depth_and_crop(self):
        y, x, z = np.indices((4,5,352))
        source = (10000*y + 1000*x + z).astype(float)
        points = np.array([[3.,2.,1.], [3.5,2.,0.], [0.,1.,1.]])
        np.testing.assert_allclose(warp(source, points, np.eye(4)),
                                   [12349,12848,np.nan])
        np.testing.assert_allclose(warp(source, points, np.eye(4), cropped=True),
                                   [12349,np.nan,np.nan])
