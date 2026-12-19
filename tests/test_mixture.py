"""Synthetic Stage 3A controls with known positions and domain assignments."""
import unittest

import numpy as np

from src.dfxmproj2layer.mixture import domains, mixture, moments, normalize, winner


class MixtureTests(unittest.TestCase):
    def setUp(self):
        self.grid = np.array([[[1,1],[4,4]],[[7,9],[7,9]]],float)
        self.pair = np.array([[2,0,0,0],[0,0,0,7]],float)

    def test_exact_ramp_with_unequal_original_intensity(self):
        w = np.linspace(0,1,41)
        values = mixture(self.pair,w)
        np.testing.assert_allclose(values.sum(1),1,atol=1e-14)
        xy = moments(values,self.grid)
        np.testing.assert_allclose(xy,np.column_stack([1+3*w,7+2*w]),rtol=0,atol=1e-13)
        np.testing.assert_allclose(np.diff(xy,axis=0)/.5,
                                   np.tile([.15,.10],(40,1)),rtol=0,atol=1e-13)

    def test_constant_ratio_and_swapped_labels(self):
        first = mixture(self.pair,[.3]*4)
        np.testing.assert_allclose(first,mixture(self.pair[::-1],[.7]*4))
        np.testing.assert_allclose(np.diff(moments(first,self.grid),axis=0),0)

    def test_domain_ranks_labels_and_tie(self):
        def fixture(v,loop_outer_dims):
            self.assertFalse(loop_outer_dims)
            return np.array([[2,2],[0,1]]),2
        labels,ids,rows,xy = domains([3,3,0,5],self.grid,fixture)
        np.testing.assert_array_equal(labels,[2,2,0,1])
        np.testing.assert_array_equal(ids,[2,1])
        np.testing.assert_allclose(xy,[[1,8],[4,9]])
        self.assertEqual(winner(rows.sum(1)),0)
        self.assertEqual(winner(rows.max(1)),1)
        self.assertIsNone(winner([.5,.5+1e-15]))

    def test_reject_invalid_input(self):
        for v in ([[0,0]],[[1,-1]],[[np.nan,1]]):
            with self.assertRaises(ValueError):
                normalize(v)
        for w in ([-.1],[1.01],[np.nan]):
            with self.assertRaises(ValueError):
                mixture(self.pair,w)
