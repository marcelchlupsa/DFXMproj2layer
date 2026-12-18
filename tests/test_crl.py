"""Independent checks for the paraxial stack and absorption center."""
import unittest
import numpy as np
from scipy.optimize import minimize_scalar
from src.dfxmproj2layer.crl import trace, characteristic_distance


class StackTest(unittest.TestCase):
    def test_single_lens_at_cell_midpoint(self):
        # 100 mm to the lens and 400 mm from lens to detector, f = 80 mm.
        rays, matrix = trace(1, 2, 80, 99, 500)
        self.assertAlmostEqual(characteristic_distance(rays), 100.)
        self.assertAlmostEqual(matrix[0, 1], 0.)
        self.assertAlmostEqual(matrix[0, 0], -4.)

    def test_absorption_maximum_by_independent_ray_march(self):
        rays, matrix = trace(87, 1.6, 26475., 280., 5258.)
        def loss(angle):
            slope = angle
            height = .12 + 280*slope
            total = 0.
            for _ in range(87):
                height += .8*slope
                total += height**2
                slope -= height/26475.
                height += .8*slope
            return total
        best = minimize_scalar(loss, bracket=(-.001, 0.))
        self.assertTrue(best.success)
        self.assertAlmostEqual(best.x, -.12/characteristic_distance(rays), delta=1e-10)
        self.assertAlmostEqual(np.linalg.det(matrix), 1., places=11)
