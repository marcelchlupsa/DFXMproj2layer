"""Unit and controlled regression checks with no private data dependency."""
import unittest

import numpy as np
from scipy.optimize import nnls as scipy_nnls

from src.dfxmproj2layer.blind import FLANK, crossings, infer, nnls, variants


class ProjectionTests(unittest.TestCase):
    def setUp(self):
        self.grid = np.indices((17, 19)) * .1
        self.valid = np.ones((17, 19), bool)
        self.valid[:, -1] = False
        self.pair = np.array([np.exp(-((self.grid[0]-.8)**2+(self.grid[1]-mu)**2)/.018)
                              for mu in (.5, 1.2)])
        self.row = np.concatenate([np.repeat(self.pair[:1], FLANK, 0),
                                   self.pair.mean(0, keepdims=True), self.pair[:1],
                                   np.zeros_like(self.pair[:1]),
                                   np.repeat(self.pair[1:], FLANK, 0)]) * 60

    def test_solver_matches_scipy(self):
        rng = np.random.default_rng(51)
        y = rng.normal(size=(11, 17))
        design = rng.random((7, 2, 17))
        design[0, 0] = 0
        design[1, 0] = design[1, 1]
        w, gain = nnls(y, design)
        self.assertTrue((w >= 0).all())
        for i, a in enumerate(y):
            for j, mat in enumerate(design):
                _, err = scipy_nnls(mat.T, a)
                self.assertAlmostEqual(np.linalg.norm(a - w[i, j] @ mat), err, places=9)
                self.assertAlmostEqual(a @ a - gain[i, j], err**2, places=9)

    def test_mask_and_mass(self):
        bank = variants(self.pair, self.grid, self.valid)
        np.testing.assert_allclose(bank.sum((2, 3)), 1)
        self.assertFalse(bank[:, :, ~self.valid].any())

    def test_flanks_and_residuals(self):
        self.row[:, :, -1] = 1e6
        original = self.row.copy()
        fit = infer(self.row, self.grid, self.valid, 6)
        np.testing.assert_array_equal(self.row, original)
        self.assertEqual(fit["state"][FLANK], 3)
        self.assertNotEqual(fit["state"][FLANK+1], 3)
        self.assertEqual(fit["state"][FLANK+2], 0)
        self.assertFalse(fit["labels"][:, :, -1].any())
        self.assertFalse(fit["roi"][:, -1].any())
        w = fit["coefficients"][FLANK]
        self.assertAlmostEqual(w[0]/w[1], 1., places=5)
        for m in range(4):
            idx = fit["variants"][FLANK, m]
            prediction = fit["weights"][FLANK, m] @ fit["bank"][np.arange(2),idx][:,fit["roi"]]
            np.testing.assert_allclose(prediction + fit["residual"][FLANK, m],
                                       self.row[FLANK][fit["roi"]], atol=1e-12)

    def test_anchor_independence_and_signed_fit(self):
        a = infer(self.row, self.grid, self.valid, 6)
        self.row[FLANK, 8, 7] = -4.
        b = infer(self.row, self.grid, self.valid, 6)
        np.testing.assert_array_equal(a["bank"], b["bank"])
        np.testing.assert_array_equal(a["labels"], b["labels"])
        self.assertFalse(np.allclose(a["rss"], b["rss"]))

    def test_no_second_flank(self):
        self.row[-FLANK:] = self.row[:FLANK]
        fit = infer(self.row, self.grid, self.valid, 6)
        self.assertTrue(fit["anchor_failure"])
        self.assertTrue((fit["state"] == 2).all())

    def test_crossing_gaps_ties_and_competition(self):
        diff = np.array([-1., 0., 0., 1., np.nan, -1., 1., -1.])
        result = crossings(np.arange(8), diff, np.ones(8, bool))
        np.testing.assert_array_equal(result["ties"], [1, 2])
        np.testing.assert_array_equal(result["missing"], [4])
        np.testing.assert_allclose(result["crossings"], [5.5, 6.5])
        self.assertTrue(result["disconnected"])
        self.assertTrue(result["competing"])
        alone = crossings(np.arange(4), diff[:4], np.ones(4, bool))
        self.assertFalse(alone["competing"])
        self.assertEqual(len(alone["crossings"]), 0)
        gap = crossings(np.arange(3), np.array([-1., 0., 1.]), np.array([True, False, True]))
        self.assertEqual(len(gap["ties"]) + len(gap["crossings"]), 0)
        self.assertTrue(gap["disconnected"])


if __name__ == "__main__":
    unittest.main()
