"""Finite-sheet integration, independent of any saved projection or PCT."""
import unittest

import numpy as np
from scipy.integrate import quad

from src.dfxmproj2layer.sheets import plane_slopes, sheet_grid


class SheetTests(unittest.TestCase):
    def test_crossing_and_edge(self):
        grid = sheet_grid([0], 20, 30, 5, [0], .5)
        # At 30 degrees the two end sheets illuminate half a Gaussian each.
        np.testing.assert_allclose(grid.heights, [[-5, 0, 5]])
        sheets = grid.measure([0], 0, 1)[0, :, 0, 0]
        np.testing.assert_allclose(sheets/grid.area, [[0, 1], [1, 1], [1, 0]], atol=1e-13)
        np.testing.assert_allclose(grid.gap_um, 20-32*grid.sigma)
        self.assertAlmostEqual(grid.integrate(grid.measure([0], 0, 1)).sum(), 20)

    def test_displaced_row_against_quadrature(self):
        grid = sheet_grid([-3, 2], 30, 22, 4, [.35], .6)
        sin_b, cos_b = np.sin(np.deg2rad(22)), np.cos(np.deg2rad(22))
        for a, b in [(.2, -.1), (-.2, .1)]:
            measured = grid.measure([1.3], a, b)
            for j, h in enumerate(grid.heights[0]):
                for k, v in enumerate(grid.rows):
                    def value(t):
                        d, height = t*cos_b-v*sin_b, t*sin_b+v*cos_b
                        if abs(height-h) > 4*grid.sigma or 1.3 < a*d+b*height:
                            return 0.
                        return np.exp(-.5*((height-h)/grid.sigma)**2)
                    cut = (1.3 + v*(a*sin_b-b*cos_b))/(a*cos_b+b*sin_b)
                    edges = [(h+i*grid.sigma-v*cos_b)/sin_b for i in (-4, 4)]
                    expected = quad(value, -15, 15, points=[*edges, cut], epsabs=1e-12)[0]
                    self.assertAlmostEqual(measured[0, j, k, 0, 1], expected, places=11)

    def test_distinct_planes_same_center_and_parallel_control(self):
        beta = np.deg2rad(18)
        grid = sheet_grid([-2, 0, 2], 100, 18, 5, [0, .5], .5)
        depth = grid.measure([0], .2/np.cos(beta), 0)
        height = grid.measure([0], 0, .2/np.sin(beta))
        np.testing.assert_allclose(depth[:, :, 1], height[:, :, 1], atol=1e-13)
        # At v=2 the H=0 sheet is all B for D<=0, half B for H<=0.
        j = int(np.argmin(abs(grid.heights[0])))
        full = grid.area/np.sin(beta)
        self.assertAlmostEqual(depth[0, j, 2, 0, 1], full)
        self.assertAlmostEqual(height[0, j, 2, 0, 1], full/2)
        self.assertEqual(plane_slopes(18, -np.tan(beta), 1)[0], 0)
        parallel = grid.measure([0], -np.tan(beta), 1)
        self.assertEqual(parallel[:, :, :2, :, 0].sum(), 0)
        self.assertEqual(parallel[:, :, 2, :, 1].sum(), 0)

    def test_gap_and_dense_limit(self):
        empty = sheet_grid([0], 1, 30, 10, [.5], .5)
        self.assertEqual(empty.gap_um.item(), 1)
        self.assertEqual(empty.integrate(empty.measure([0], 1, 0)).sum(), 0)
        dense = sheet_grid([0], 20, 30, .05, [.31], .5)
        self.assertAlmostEqual(dense.gap_um.item(), 0)
        result = dense.integrate(dense.measure([1.1], 0, 1))
        np.testing.assert_allclose(result.ravel(), [7.8, 12.2], atol=1e-5, rtol=0)

    def test_invalid_inputs(self):
        for angle, pitch, phase in [(0, 5, 0), (30, 0, 0), (30, 5, 1)]:
            with self.assertRaises(ValueError):
                sheet_grid([0], 10, angle, pitch, [phase], .5)
        with self.assertRaises(ValueError):
            plane_slopes(18, np.inf, 0)
