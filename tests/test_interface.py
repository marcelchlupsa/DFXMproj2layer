"""Analytical checks for the continuous slab, through Stage 3B.2."""
import unittest
import numpy as np
from src.dfxmproj2layer.interface import chords, project


class SlabTests(unittest.TestCase):
    def test_mirrored_and_clipped(self):
        x = [-15,-10,-5,0,10,15]
        for slope in (.2,-.2):
            lengths = chords(x,100,slope)
            np.testing.assert_allclose(lengths[:,1],[0,0,25,50,100,100])
            np.testing.assert_allclose(lengths.sum(1),100)

    def test_sharp_step_at_offset(self):
        np.testing.assert_array_equal(chords([1,2,3],40,0,midpoint=2),
                                      [[40,0],[0,40],[0,40]])

    def test_signal_share_is_not_chord_fraction(self):
        lengths = chords([0,-10/3],100,.2)
        y = project(lengths,np.eye(2),2)
        np.testing.assert_allclose(y.sum(1),[150,400/3])
        np.testing.assert_allclose(y[:,1]/y.sum(1),[2/3,.5])

    def test_unscaled_overlap(self):
        profiles = [[.25,.75,0],[0,.4,.6]]
        signal = project([[3,7]],profiles,1)
        np.testing.assert_allclose(signal,[[.75,5.05,4.2]])

    def test_input_checks(self):
        with self.assertRaises(ValueError):
            chords([0],0,1)
        with self.assertRaises(ValueError):
            project([[4,1]],np.eye(2)*2,1)
        with self.assertRaises(ValueError):
            project([[4,1]],np.eye(2),-1)
