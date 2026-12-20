"""Independent interval, connectivity and spatial scoring checks."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"experiments"))
import lamella_challenge as study
from dfxmproj2layer.lamella import Plates,independent_lengths,topology
from dfxmproj2layer.partition_cube import orientations


class LamellaTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cells = study.build()[1]

    def test_thickness_and_slope(self):
        beta = np.deg2rad(18.01727)
        c = np.cos(beta)
        for axis in ["DH","DU"]:
            for angle in [-30,30,60]:
                plate = Plates(angle,axis,single=True)
                n = plate.axes[0]
                np.testing.assert_allclose(plate.axes@plate.axes.T,np.eye(3),atol=1e-15)
                p = np.array([-.001,.001,6.249,6.251])
                np.testing.assert_array_equal(plate.alpha(plate.coordinates(n[:,None]*p)),
                                              [False,True,True,False])
                t = np.array([24.])
                length = independent_lengths(plate,-t,t,t*0,t*0,c)
                expected = plate.width/abs(n@np.array([c,0,np.sin(beta)]))
                np.testing.assert_allclose(2*t/c-length,expected,atol=1e-10)

    def test_internal_precipitate(self):
        plate = study.CASES["island"]
        parts,_,bounds,n = topology(plate,self.cells)
        self.assertEqual(n,1)
        exact = 6.25*38.6*40.6
        np.testing.assert_allclose(bounds*study.study.VOLUME,exact,atol=1e-6,rtol=0)
        self.assertTrue(parts["lower"].sum()<=study.study.VOLUME-exact<=parts["upper"].sum())
        np.testing.assert_array_equal(plate.alpha(np.array([[1.,1,1],[19.,19.4,0],[0.,0,21]])),
                                      [True,False,False])

    def test_transverse_tangent_and_inheritance(self):
        plate = study.CASES["U60"]
        parts,_,bounds,n = topology(plate,self.cells)
        self.assertEqual(n,8)
        self.assertTrue(bounds[0]<=.5<=bounds[1])
        base = np.arange(30).reshape(15,2)
        np.testing.assert_array_equal(orientations(base,parts,0),base[parts["parent"]])
        self.assertEqual(len(set(parts["parent"])),15)

    def test_slot_and_continuous_detour(self):
        plate = study.CASES["slot"]
        self.assertEqual(topology(plate,self.cells)[3],1)
        # Whole straight path between both sides exists at U=49 but no sampled U.
        d = np.linspace(-1,7,101)
        self.assertTrue(np.all(d*d+49**2<2500))
        for u,blocks in [(48,True),(49,False)]:
            self.assertEqual(plate.alpha((d,u+0*d,0*d)).any(),blocks)

    def test_interval_census(self):
        segments = np.array([(0,1,0),(0,1,1),(0,2,1),(0,2,1),(2,1,3)],
                            dtype=[("ray",int),("run",int),("piece",int)])
        runs,multi,counts,_,_ = study.census(segments,3)
        np.testing.assert_equal(runs,[2,0,1])
        np.testing.assert_equal(multi,[True,False,False])
        np.testing.assert_equal(counts,[2,1,1])

    def test_join_and_break(self):
        x = np.zeros((len(study.u),5),int)
        x[0] = [1,2,2,0,1]
        _,joined,broken = study.connectivity(x>0,x)
        self.assertEqual((joined,broken),(1,1))

    def test_paths_require_correct_interior(self):
        labels = np.full((len(study.u),4),-1)
        labels[:2] = [[0,-1,-1,0],[0,0,0,0]]
        correct = labels==0
        left,right,eligible = ([0],[0]),([0],[3]),np.array([True])
        for ok in [True,False]:
            correct[1,2] = ok
            self.assertEqual(study.verified_paths(labels,labels,correct,left,right,eligible),int(ok))
