"""Contiguous-order tests including the selected six-peak observation."""
import sys
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"experiments"))
from check_sudoku_orders import Scene, evaluate, RUNS
from dfxmproj2layer.sudoku_orders import OrderSudoku, orders, segments, compatible
from dfxmproj2layer.sudoku_steps import Policy


class TestOrders(unittest.TestCase):
    def test_permutation_and_length_conservation(self):
        lengths = np.array([2,3,7,1,5,4])
        lo,hi = segments(lengths,8)
        self.assertEqual(len(set(map(tuple,orders(6)))),720)
        self.assertTrue(np.all(hi-lo == lengths))
        self.assertTrue(np.all(lo.min(1)==8))
        self.assertTrue(np.all(hi.max(1)==30))

    def test_missing_peak_preserves_relative_order(self):
        i,j = compatible(segments(np.ones(3),0),segments(np.ones(2)*1.5,0),
                         np.array([0,2]),np.array([1,0]),3)
        self.assertEqual(len(i),6)
        for x,y in zip(i,j):
            self.assertEqual(list(orders(3)[x]).index(0)<list(orders(3)[x]).index(2),
                             orders(2)[y,0]==1)

    def test_reversal_without_asymmetric_support(self):
        mask = np.ones((2,10),bool)
        s = OrderSudoku((1,2),mask,mask,1.,np.array([0,0,1,1]),np.zeros((4,2)),
                        np.array([1.,4.,1.,4.]),(np.arange(2),np.arange(2)+2),Policy(drift_um=0))
        s.seek(26)
        np.testing.assert_array_equal(s.totals,[2,2])
        np.testing.assert_array_equal(s.live,s.live[:,::-1])
        self.assertEqual(s.live[0].sum(),4)

    @unittest.skipUnless((RUNS/"work-b-v3/study.h5").is_file(),"Local B archive required")
    def test_pixel_27_43(self):
        scene = Scene({"scene":"cylinder"})
        for slack, expected, conflicts in [(2,55,0),(0,2,37)]:
            q = evaluate(scene,slack)
            self.assertTrue(q["retained"])
            self.assertEqual(q["history"][0]["orders"],720)
            self.assertEqual(len(q["survivors"]),expected)
            self.assertEqual(q["history"][-1]["conflicts"],conflicts)
            self.assertFalse(q["conflict"])
            self.assertEqual(q["skipped"],0)
            self.assertAlmostEqual(q["mae_um"],.788571839,places=6)
            self.assertTrue(scene.solver.done)
            self.assertIn("stable",q["history"][-1]["label"])
        self.assertEqual(q["survivors"],[[4,8,3,0,12,1],[4,8,0,3,12,1]])
        scene.solver.seek(2)
        self.assertEqual(scene.solver.totals[2521],720)
        self.assertFalse(scene.solver.blocked.any())
