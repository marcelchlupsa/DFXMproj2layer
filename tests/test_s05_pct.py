"""Cumulative material geometry, fixed validation denominators and PCT mode isolation."""
import unittest
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"experiments"))
from s05_sudoku import Strip, PRIOR_LAYERS, RAYS, STEPS, LAYERS, reverse_depth
from s05_views import Explorer
from dfxmproj2layer.sudoku_lines import LineSudoku
from dfxmproj2layer.sudoku_steps import Policy
from dfxmproj2layer.sudoku_priors import layer_costs
from dfxmproj2layer.sudoku_material import physical_bounds,overlap_length


class TestMaterial(unittest.TestCase):
    def fixture(self,**kwargs):
        env = np.ones((1,8),bool)
        s = LineSudoku((1,1),env,env,1.,np.array([0,0]),np.array([[1.,0.],[2.,0.]]),
                       np.array([1.,2.]),(np.array([],int),np.array([],int)),
                       Policy(drift_um=.5),**kwargs)
        s.seek(14)
        return s

    def test_endpoints_and_conservation(self):
        mask = np.array([False,True,True,False,False,True,True,True])
        lo,hi = physical_bounds((np.array([0,2,3.4]),np.array([2,3.4,5])),mask,1.)
        np.testing.assert_allclose(lo,[1,5,6.4])
        np.testing.assert_allclose(hi,[3,6.4,8])
        rng = np.random.default_rng(401)
        for _ in range(25):
            left,right = rng.random((2,30))>.4
            a,b = np.sort(rng.random((2,12))*30,axis=0)
            bins = np.flatnonzero(left&right)
            explicit = np.maximum(0,np.minimum(b[:,None],bins+1)-np.maximum(a[:,None],bins)).sum(1)
            np.testing.assert_allclose(overlap_length(a,b,left,right,1.),explicit,atol=1e-10)
        self.assertEqual(overlap_length(0,8,mask,~mask,1.),0.)
        self.assertEqual(overlap_length(0,8,mask,mask,1.),5.)

    def test_physical_gap_and_reverse(self):
        mask = np.array([[1,1,0,0,0,0,1,1]],bool)
        s = self.fixture(material=mask)
        self.assertFalse(s.live[:,2:6].any())
        self.assertTrue(s.live.any(0)[mask[0]].all())
        self.assertAlmostEqual(s.lengths.sum(),4.)
        self.assertTrue(s.live[1,1] and s.live[1,6])
        rev = reverse_depth(mask,np.arange(8),np.zeros(8,int))
        np.testing.assert_array_equal(rev,[7,6,-1,-1,-1,-1,1,0])
        np.testing.assert_array_equal(layer_costs(s,np.array([0]),np.array([3]),np.array([[1.,0.]])),0.)
        empty = self.fixture(material=np.zeros_like(mask))
        self.assertFalse(empty.live.any())
        self.assertTrue(empty.skip[0])

    def test_no_false_overlap_and_weighting(self):
        left = np.array([1,0,0,1],bool)
        right = np.array([0,1,1,0],bool)
        self.assertEqual(overlap_length(0,4,left,right,1.,0.),0.)
        self.assertAlmostEqual(overlap_length(0,4,left,right,1.,.5),1.)
        a = self.fixture()
        b = self.fixture(weights=np.ones((1,8)))
        np.testing.assert_array_equal(a.live,b.live)
        s = self.fixture(weights=np.array([[.5]*4+[1.]*4]))
        self.assertAlmostEqual(s.bounds[0][1][0,0],4.)
        with self.assertRaises(ValueError):
            self.fixture(weights=np.zeros((1,8)))

    @unittest.skipUnless(all(p.exists() for p in (RAYS,STEPS,LAYERS)),"Local S05 archive required")
    def test_masked_run(self):
        t = Strip()
        t.load_reference()
        t.prepare()
        q = t.constrained(.5)
        self.assertEqual(q.s.material.sum(),34615)
        self.assertEqual(q.s.material[3147].sum(),32)
        self.assertEqual(q.s.skip[q.s.ray].sum(),245)
        self.assertEqual(q.eval.sum(),7509)
        view = Explorer(q)
        result = view.view(dict(layers=PRIOR_LAYERS,strength=8,ray=3147,sheet=30,step=12,frame=True))
        self.assertEqual(result["frame"]["held"]["hits"],627)
        self.assertEqual(result["frame"]["masked"],3549)
        self.assertEqual(len(result["detail"]["spans"]),128)
        self.assertFalse(np.any((view.owner>=0)&~q.s.material))
        self.assertEqual((t.baseline>=0).sum(),52216)
        np.testing.assert_array_equal(t.s.proposals[3147],q.s.proposals[3147])
        self.assertIs(t.constrained(0),t)
        with self.assertRaises(ValueError):
            t.constrained(.85)
