import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from dfxmproj2layer.sudoku_anchors import associations,precedence,violations,extend,refine,boundary_support
from dfxmproj2layer.sudoku_orders import segments


class TestAnchors(unittest.TestCase):
    def test_alternatives_are_not_votes_for_one_peak(self):
        s = SimpleNamespace(count=np.array([2]),angle=np.array([[0.,0.],[.15,0.]]),start=[0,2])
        angles = np.array([[0,0],[.15,0],[.075,0],[0,1],[0,0],[.15,0]])
        inside = np.array([1,1,1,1,1,0],bool)
        match,anchors = associations(s,np.zeros(6,int),[1,1,2,3,4,5],angles,inside)
        np.testing.assert_array_equal(match.sum(1),[1,1,2,0,1,0])
        self.assertEqual(anchors,{0:[(4,0)]})

    def test_interleaving_and_reverse(self):
        pairs = precedence([(2,0),(3,1),(4,0),(7,2)])
        self.assertEqual(set(pairs),{(0,2),(1,2)})
        np.testing.assert_array_equal(violations(np.array([[0,1,2],[2,1,0]]),pairs),[0,2])

    def test_proposals_are_additive(self):
        bank = np.array([[2,1,0]])
        anchors = [(0,0),(4,2)]
        new = extend(bank,anchors,*segments(np.array([1.,2.,2.]),0,bank))
        np.testing.assert_array_equal(new,[[2,1,0],[0,1,2]])

    def test_boundaries_preserve_mass_and_order(self):
        old = np.array([0.,2.,4.,10.])
        new,ok = refine([1,2,0],old,[(4,1),(7,0)])
        self.assertTrue(ok)
        self.assertEqual(new[1],5)
        self.assertTrue(np.all(np.diff(new)>=.1*np.diff(old)-1e-10))
        np.testing.assert_array_equal(new[[0,-1]],[0,10])

    def test_infeasible_preserves_all_segments(self):
        for points in [[(1,2),(3,0)],[(0,0),(1,2)]]:
            old = np.arange(4.)
            new,ok = refine([0,1,2],old,points)
            self.assertFalse(ok)
            np.testing.assert_array_equal(new,old)

    def test_union_keeps_ties_and_partial_bins(self):
        bank = np.array([[0,1],[1,0]])
        s = SimpleNamespace(live=np.zeros((2,3),bool),start=[0,2],offset=[0,2],step_um=1.,
                            bounds={0:segments(np.array([1.5,1.5]),0,bank)},permutations=lambda r:bank)
        self.assertTrue(boundary_support(s,np.array([True,True]),{})[0].all())
        np.testing.assert_array_equal(boundary_support(s,np.array([True,False]),{})[0],
                                      [[True,True,False],[False,True,True]])
