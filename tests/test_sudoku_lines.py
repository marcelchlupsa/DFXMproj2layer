"""Costs, ambiguity, scoring isolation and the archived transverse example."""
import sys
from pathlib import Path
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"experiments"))
from sudoku_scene import Scene, RUNS, RULES, config
from dfxmproj2layer.sudoku_steps import Policy
from sudoku_tuning import choose, split_rows, utility, tune
from dfxmproj2layer.sudoku_lines import LineSudoku, LineRules, directional
from dfxmproj2layer.sudoku_quality import score_rows, unique_owner, metrics


class TestLines(unittest.TestCase):
    def test_minimum_matches_enumeration(self):
        # Three pixels with two choices each. The second edge allows a break.
        prior = np.array([.8, .1, .5, 1., 0., 0.])
        a = np.array([[1., 2.], [0., 4.]])
        b = np.array([[9., 0.], [10., 4.]])
        def batch(i, cost):
            r, t = np.indices((2,2)).reshape(2,4)
            return (r+i,t,cost.flatten(),np.arange(i,i+2),np.arange(i+2,i+4),
                    ([0],[0]),[2])
        batches = [batch(0,a),batch(2,b)]
        actual = directional(batches,prior,1.)
        expected = [min(prior[i]+a[i,j]+prior[j+2]+min(8,b[j,k])
                        for i in range(2) for j in range(2)) for k in range(2)]
        np.testing.assert_allclose(actual[4:],expected-np.min(expected))
        np.testing.assert_array_equal(directional(batches,prior,0),np.zeros(6))

    def test_ties_missing_and_blocked(self):
        mask = np.ones((3,10),bool)
        s = LineSudoku((1,3),mask,mask,1.,np.array([0,0,1,1]),np.zeros((4,2)),
                       np.array([1.,4.,1.,4.]),(np.arange(2),np.arange(2)+2),Policy())
        s.seek(14)
        np.testing.assert_array_equal(s.totals,[2,2,0])
        np.testing.assert_array_equal(s.cost,0.)
        np.testing.assert_array_equal(s.live,s.live[:,::-1])
        self.assertTrue((unique_owner(s)[2]==-1).all())
        s.blocked[0] = True
        self.assertTrue((unique_owner(s)[0]==-1).all())

    def test_cell_centers_preserve_short_segments_and_skipped_rays(self):
        mask = np.ones((2,10),bool)
        s = LineSudoku((1,2),mask,mask,1.,np.array([0,0]+[1]*7),np.zeros((9,2)),
                       np.array([.1,9.9]+[1.]*7),(np.array([],int),np.array([],int)),
                       Policy(),line_rules=LineRules(sample_centers=True))
        s.seek(14)
        self.assertEqual(s.live[0].sum(),2)
        self.assertTrue(s.live[2:].all())
        self.assertFalse(s.reached[2:].any())
        self.assertTrue((unique_owner(s)[1]==-1).all())

    def test_denominators(self):
        counts = score_rows(np.array([[0,1,-1,0]]),np.array([[.06,.08],[.09,.09]]),
                            np.array([[0,0,0,-1]]),np.zeros((1,2)),(1,1))
        self.assertEqual(metrics(counts)["precision"],.5)
        self.assertEqual(metrics(counts)["coverage"],2/3)
        self.assertIsNone(metrics(np.array([[0,0,1]]))["precision"])

    def test_cost_of_error(self):
        a = dict(correct=90,wrong=10,filled=100,total=100,coverage=1.)
        b = dict(correct=82,wrong=2,filled=84,total=100,coverage=.84)
        def winner(p):
            return choose([dict(utility=utility(x,p),calibration=x) for x in (a,b)])["calibration"]
        self.assertEqual(winner(None),a)
        self.assertEqual(winner(2.),b)
        cal,test = split_rows(72)
        self.assertFalse(np.any(cal & test))
        self.assertEqual(test.sum(),16)
        self.assertEqual(np.flatnonzero(~(cal|test)).tolist(),[7,43])
        for k in ("vertical","feedback","margin"):
            with self.assertRaises(ValueError):
                config({k:-1},RULES)

    def test_withheld_truth_cannot_change_selection(self):
        mask = np.ones((72,4),bool)
        s = LineSudoku((72,1),mask,mask,1.,np.arange(72),np.zeros((72,2)),
                       np.ones(72),(np.array([],int),np.array([],int)),Policy())
        labels = np.zeros_like(mask,int)
        centers = np.array([[0.,0.],[.5,.5]])
        before = tune(s,labels,centers)
        labels[split_rows(72)[1]] = 1
        after = tune(s,labels,centers)
        self.assertEqual(before["winner"],after["winner"])
        self.assertEqual(before["withheld"]["precision"],1.)
        self.assertEqual(after["withheld"]["precision"],0.)

    @unittest.skipUnless((RUNS/"work-b-v3/study.h5").is_file(),"Local B archive required")
    def test_reversal_then_replay(self):
        scene = Scene({"scene":"cylinder"})
        scene.configure({"continuation":"lines"})
        s = scene.solver
        def check(step, expected, correct):
            s.seek(step)
            self.assertEqual(s.describe(429,scene.ids)["examples"],[expected])
            q = metrics(score_rows(unique_owner(s)[429:430],s.angle,
                                   scene.labels[429:430],scene.centers,(1,1)))
            self.assertEqual((q["filled"],q["correct"]),(52,correct))
        check(4,[231,232],13)
        check(6,[232,231],52)
        self.assertTrue(any(r.get("reopened",0)>0 for r in s.history))
        s.seek(14)
        self.assertEqual(scene.state(124)["quality"]["correct"],339017)
        check(4,[231,232],13)
        check(6,[232,231],52)
