"""Synthetic regression checks for the 2C registration diagnostics."""
import unittest
import numpy as np

from experiments.fit_pct_contrast import change, inverse, split
from experiments.score_pct_contrast import boundary, internal, masks, sweep


class ContrastTests(unittest.TestCase):
    def test_sampling_split(self):
        raw = np.zeros((751,701,48), dtype=np.uint8)
        raw[0,:650,17] = 1
        raw[0,:651,18] = 1
        raw[600,:,19] = 1
        outside, flagged, train = split(raw,[21,25])
        self.assertEqual(outside[19],200)
        np.testing.assert_array_equal(flagged,[19])
        self.assertIn(18,train)
        self.assertFalse(set(train).intersection([19,21,25,*range(1,17)]))

    def test_thresholds_and_shared_coverage(self):
        a = np.array([0,1,120,150,0,0,230])
        b = np.array([12,17.25,33,42,48,49,30])
        valid = np.arange(7)<6
        values = sweep(a,b,valid)
        for idx in np.ndindex(values.shape):
            x,y = masks(a,b,idx)
            self.assertAlmostEqual(values[idx],2*(x&y&valid).sum()/
                                   max(1,(x&valid).sum()+(y&valid).sum()))
        self.assertEqual(values[0,1,3],.5)

    def test_global_shear(self):
        q = np.zeros(12)
        q[10:] = [-5,20]
        m = change(np.eye(4),q,.46)
        x = np.array([251.,325.,361.5])
        y = x@m[:3,:3]+m[3,:3]
        np.testing.assert_allclose(y,[246,345,361.5])
        a,b = inverse(m)
        np.testing.assert_allclose(y@a+b,x)

    def test_internal_contrast_and_distance(self):
        y,x = np.indices((40,80))
        a = np.sin(x/2)+np.cos(y/3)
        roi = (x>5)&(x<74)
        b = np.where(roi,42-a,100.)
        self.assertAlmostEqual(internal(a,b,roi,[1.,.5]),1.)
        self.assertAlmostEqual(boundary(x==12,x==16,roi,[1.,.5]),2.)
