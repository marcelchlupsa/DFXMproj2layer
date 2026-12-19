"""Synthetic fixtures for the 3B.4 comparison. No experimental inputs."""
import unittest
import numpy as np

from src.dfxmproj2layer.error_budget import angular_catalog, bounds, crossings, extent, fraction


class BudgetTests(unittest.TestCase):
    def test_scattering_correction(self):
        f = np.linspace(0, 1, 9)
        for r in [.5, 1, 2]:
            np.testing.assert_allclose(fraction(r*f/(1-f+r*f), r), f, atol=1e-14, rtol=0)
        self.assertTrue(np.isnan(fraction(np.nan, 1)))
        with self.assertRaises(ValueError):
            fraction(.5, 0)

    def test_bracket_and_ties(self):
        result = crossings([-1, 0, 1], [[-1,0,1], [-1,-1,1], [1,-1,1], [0,0,1]])
        np.testing.assert_array_equal(result[:2], [[-1,1],[0,1]])
        self.assertTrue(np.isnan(result[2:]).all())

    def test_overlap_censoring(self):
        active = [[0,1,1,0,0], [1,1,0,0,0], [0,1,0,1,0], [0,0,0,0,0]]
        z = extent(np.arange(5)*.5, active)
        np.testing.assert_allclose(z[0], [.75,1])
        self.assertTrue(np.isnan(z[1:]).all())

    def test_sheet_limits(self):
        intervals = np.array([[[-4,-3],[-1,1],[3,4]]])[:, :, None, :]
        observed = np.array([[0,0,0],[0,1,0],[1,1,0],[1,1,1]]).T[None,:,None,:,None]
        n, low, high = bounds(intervals, observed, 10)
        np.testing.assert_array_equal(n.ravel(), [0,1,2,3])
        np.testing.assert_array_equal(low.ravel(), [0,0,2,6])
        np.testing.assert_array_equal(high.ravel(), [2,6,8,10])
        with self.assertRaises(ValueError):
            bounds(intervals, np.array([1,0,1])[None,:,None,None,None], 10)

    def test_labels_and_rank(self):
        def reversed_order(images, loop_outer_dims):
            self.assertTrue(loop_outer_dims)
            lab = np.broadcast_to([2,2,0,1],images.shape)
            return lab, np.full(images.shape[:2],2)
        pair = np.array([[.55,.45,0,0],[0,0,0,1]])
        grid = np.array([[[0,1,2,3]],[[2,2,2,2]]])
        cat = angular_catalog(np.array([[6,4],[5,5]]), pair, grid, reversed_order)
        np.testing.assert_array_equal(cat["integral"], [2,0])
        np.testing.assert_array_equal(cat["height"], [1,1])
        np.testing.assert_array_equal(cat["ids"], [[2,1],[2,1]])
        np.testing.assert_array_equal(cat["best_b"], [1,1])
        np.testing.assert_allclose(cat["com"][0], [1.47,2])

    def test_unresolved_peak(self):
        def merged(images, loop_outer_dims):
            return np.ones(images.shape,int), np.ones(images.shape[:2],int)
        grid = np.array([[[0,1]],[[0,0]]])
        cat = angular_catalog(np.array([[1,1],[3,1]]),np.eye(2),grid,merged)
        self.assertFalse(cat["linked"].any())
        np.testing.assert_array_equal(cat["ids"],[[0,0],[1,0]])
        np.testing.assert_allclose(cat["mass"][:,0],[[1,1],[3,1]])
