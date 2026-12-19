"""Analytic fixtures for signed COM subtraction with independent weights."""
import unittest
import numpy as np

from experiments.s05_geometric_gradient import chord_share, derivative, signal_share


class GeometricGradientTests(unittest.TestCase):
    def test_clipped_and_reversed(self):
        u = np.array([-20., -9., 1., 11., 20.])
        for s in (.2, -.2):
            np.testing.assert_allclose(chord_share(u, 5, 100, s, .2), [0, 0, .5, 1, 1])
        with self.assertRaises(ValueError):
            chord_share(u, 0, 100, 0, 0)

    def test_preserve_common_drift(self):
        u = np.array([-11., -8., -.5, 1., 11.])
        delta = np.array([.115, -.234])
        drift = np.array([.001, -.002])
        for r in [.5, 1., 2.]:
            w = signal_share(chord_share(u, 0, 100, .2, 0), r)[:, None]
            a = np.array([4.3, 12.6]) + drift*u[:, None]
            b = a + delta
            raw = derivative((1-w)*a+w*b, u, 0)
            corrected = raw - derivative(w*delta, u, 0)
            expected = np.broadcast_to(np.deg2rad(drift)*1000,corrected.shape)
            np.testing.assert_allclose(corrected, expected, atol=1e-12, rtol=0)

    def test_distinct_slopes_and_midpoint_product_rule(self):
        v = np.array([-5.,0.,5.])
        w = np.array([.2,.5,.55])[:,None,None]
        a = np.array([.002,-.004])*v[:,None,None]
        b = np.array([.1,-.2]) + np.array([-.003,.001])*v[:,None,None]
        average = lambda q: .5*(q[:-1]+q[1:])
        raw = derivative((1-w)*a+w*b,v,0)
        corrected = raw - average(b-a)*derivative(w,v,0)
        expected = (1-average(w))*derivative(a,v,0)+average(w)*derivative(b,v,0)
        np.testing.assert_allclose(corrected, expected, atol=1e-12, rtol=0)
        with self.assertRaises(ValueError):
            derivative(a,v[::-1],0)
