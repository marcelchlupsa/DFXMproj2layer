"""Control cases for conditional placements and the linked synthetic section."""
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
sys.path.insert(0,str(ROOT/"experiments"))
from dfxmproj2layer.sudoku_steps import Policy, Sudoku
from dfxmproj2layer.benchmark_geometry import plate_intervals
from dfxmproj2layer.lamella import Plates as Legacy
from sudoku_scene import Plates, DEFAULT, config, Scene


def problem(mask, ray, links, amount=None, **kwargs):
    mask = np.array(mask, bool)
    n = len(ray)
    links = np.asarray(links,int).reshape(-1,2).T
    return Sudoku((1,len(mask)),mask,mask,1.,np.array(ray,int),
                  np.column_stack([np.arange(n), np.zeros(n)]),
                  np.ones(n) if amount is None else np.array(amount),links,Policy(**kwargs))


class Steps(unittest.TestCase):
    def test_two_orders_skip_alpha_and_remain_symmetric(self):
        s = problem([[1,1,1,0,1,1,1]], [0,0], [], [1,2], tolerance=0)
        s.seek(2)
        np.testing.assert_array_equal(s.live[0],[1,1,0,0,0,1,1])
        np.testing.assert_array_equal(s.live[1],[1,1,1,0,1,1,1])
        self.assertTrue((s.live == s.live[:,::-1]).all())
        self.assertEqual(s.maps(2)["provisional"][0],0)
        s.live[0,0] = False
        s._prune_orders()
        np.testing.assert_array_equal(s.live[0],[0,0,0,0,0,1,1])
        np.testing.assert_array_equal(s.live[1],[1,1,1,0,1,0,0])

    def test_short_seed_and_unobserved_material(self):
        s = problem([[1,1],[1,1],[1,1]],[0,1],[(0,1)])
        self.assertFalse(s.reached.any())
        s.advance()
        self.assertEqual(s.reached.sum(),2)
        np.testing.assert_array_equal(s.maps(0)["unobserved"],[0,0,2])
        np.testing.assert_array_equal(s.maps(0)["provisional"],[2,2,0])

    def test_directions_and_replay(self):
        for mode in ("fixed","gradual","overlap","relaxed"):
            s = problem([[1,1,0,0],[1,1,1,1],[0,0,1,1]],[0,1,1,2],[(0,1),(2,3)],
                        continuation=mode,drift_um=1, length=False)
            s.seek(26)
            self.assertTrue(s.done)
            self.assertTrue(s.reached.all())
            if mode=="fixed":
                np.testing.assert_array_equal(s.live[1],[1,1,0,0])
                np.testing.assert_array_equal(s.live[2],[0,0,1,1])
            elif mode=="gradual":
                np.testing.assert_array_equal(s.live[1],[1,1,1,0])
            else:
                self.assertTrue(s.live[1].all())
            saved = s.live.copy(),s.history.copy()
            s.seek(1)
            s.seek(26)
            np.testing.assert_array_equal(saved[0],s.live)
            self.assertEqual(saved[1],s.history)

    def test_conflict_rolls_back_dependents(self):
        s = problem([[1,1,0,0],[0,0,1,1],[0,0,1,1]],[0,1,2,2],[(0,1),(1,2)],
                    continuation="fixed",length=False)
        s.seek(3)
        self.assertTrue(s.blocked[1])
        self.assertFalse(s.reached[2])
        self.assertFalse(s._conflicts().any())
        np.testing.assert_array_equal(s.live,s.initial)

    def test_empty_and_no_seed(self):
        s = problem([[1,1],[0,0]],[],[])
        s.seek(26)
        self.assertEqual(s.maps(0)["placements"].sum(),0)
        self.assertEqual(s.maps(0)["unobserved"].sum(),2)
        self.assertTrue(s.done)

    def test_tied_peaks_are_never_length_split(self):
        s = problem([[1]*10],[0,0],[],[1,9])
        s.angle[:] = 0
        s.seek(2)
        np.testing.assert_array_equal(s.live,s.initial)


class SceneChecks(unittest.TestCase):
    def test_default_plates_reproduce_physical_intersections(self):
        rng = np.random.default_rng(1234)
        u,v = rng.uniform(-50,50,(2,80))
        c = np.cos(np.deg2rad(18.01727))
        d = np.arange(-49.6875,50,.625)
        def cut(spec):
            mask = np.zeros((len(u),len(d)),bool)
            for lo,hi in plate_intervals(u,v,c,spec):
                mask |= (d>=lo[:,None]) & (d<hi[:,None])
            return mask
        np.testing.assert_array_equal(cut(Plates(DEFAULT)),cut(Legacy(30,spans=((-100.,.7),(-.7,100.)))))
        q = Plates(DEFAULT | {"azimuth":72}).axes
        np.testing.assert_allclose(q @ q.T, np.eye(3),atol=1e-12)

    def test_control_validation(self):
        for x in ({"spacing":0},{"cut":5},{"scene":"arbitrary"},{"angles":[[1,2]]}):
            with self.assertRaises(ValueError):
                config(x,DEFAULT)

    @unittest.skipUnless((ROOT/"results/synthetic/work-b-v3/study.h5").is_file(),"Local B study required")
    def test_mirror_equal_inference_and_independent_inspection(self):
        a,b = [Scene(dict(scene="slab",reverse=r)) for r in [False,True]]
        np.testing.assert_array_equal(a.signal,b.signal)
        np.testing.assert_array_equal(a.labels,b.labels[:,::-1])
        self.assertFalse(np.array_equal(a.labels,b.labels))
        for scene in [a,b]:
            scene.configure({})
            scene.solver.seek(26)
        np.testing.assert_array_equal(a.solver.live,b.solver.live)
        before = a.solver.live.copy()
        import base64
        display = a.inspect(725, True)
        different = b.inspect(725, False)
        self.assertNotEqual(display["inclined"],different["inclined"])
        self.assertEqual(display["assigned"],different["assigned"])
        y = 725//len(a.u)
        selection = slice(y*len(a.u),(y+1)*len(a.u))
        assigned = np.frombuffer(base64.b64decode(display["assigned"]),"<f4").reshape(len(a.u),160,2)
        np.testing.assert_array_equal((assigned[:,:,0] > 0).sum(1),
                                      a.solver.maps(0)["provisional"][selection])
        counts = np.frombuffer(base64.b64decode(display["multiplicity"]),"<u2")
        np.testing.assert_array_equal(counts,a.solver.counts()[selection].ravel())
        np.testing.assert_array_equal(before,a.solver.live)
        self.assertEqual(a.solver.blocked.sum(),0)
        self.assertEqual(len(a.ids),2220)
