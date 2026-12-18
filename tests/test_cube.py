"""No archived data or animation dependencies required."""
import unittest

import numpy as np

from src.dfxmproj2layer.cube import Cube


class CubeTest(unittest.TestCase):
    def test_convolution_matches_quadrature(self):
        cube = Cube()
        h = np.linspace(-150, 150, 6001)
        alpha = np.linspace(5.95084, 5.98284, 101)
        direct = np.trapezoid(cube.local(h[:, None], alpha), h, axis=0)/300
        np.testing.assert_allclose(cube.total(alpha), direct, rtol=0, atol=1e-7)
        np.testing.assert_allclose(direct, direct[::-1], rtol=0, atol=1e-12)

    def test_cube_edges_and_inverted_detector(self):
        cube = Cube()
        coords = np.arange(-199.5, 200, 1.)
        for angle in [5.95084, 5.96364, 5.96684, 5.97004, 5.98284]:
            detector = cube.detector(coords, angle)
            self.assertTrue((detector[:, :50] == 0).all())
            self.assertTrue((detector[:, 350:] == 0).all())
            np.testing.assert_array_equal(detector[:, 200], cube.local(coords, angle))
            self.assertAlmostEqual(detector.sum()/300**2, cube.total(angle), delta=4e-6)
        self.assertEqual(cube.local(151, cube.reference_deg), 0.)
        self.assertEqual(cube.local(0, cube.reference_deg), 1.)
        self.assertGreater(cube.detector(coords, 5.96364)[:, 200].argmax(), 200)
        self.assertLess(cube.detector(coords, 5.97004)[:, 200].argmax(), 200)
