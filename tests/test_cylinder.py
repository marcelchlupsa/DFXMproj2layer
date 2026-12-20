"""Clipped rays, historical sampling and scoring safeguards."""
import inspect
import sys
from pathlib import Path
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"experiments"))
import cylinder_challenge as study
from dfxmproj2layer.cylinder import limits,clip_paths,solid_bounds,footprint


class CylinderTests(unittest.TestCase):
    def test_side_cap_and_tangent(self):
        beta = 18.01727
        c = np.cos(np.deg2rad(beta))
        x = np.array([0,48,49.999,50,51,0,0,0])
        lo,hi = limits(x,np.array([0,0,0,0,0,50*c,-50*c,70]),beta)
        np.testing.assert_allclose(hi-lo,[100,28,2*np.sqrt(2500-x[2]**2),0,0,50,50,0])
        np.testing.assert_allclose([hi[5],lo[6]],[0,0],atol=1e-12)
        p = clip_paths(np.array([[[-50,2],[2,50]]]),lo[1:2],hi[1:2])
        np.testing.assert_allclose(p,[[[-14,2],[2,14]]])

    def test_partial_area(self):
        t,f = footprint(50,0,2,18,1024)
        a = np.arccos(.98)
        exact = 2500*(a-.5*np.sin(2*a))/2/np.cos(np.deg2rad(18))
        self.assertAlmostEqual(t,exact,5)
        self.assertAlmostEqual(f,.5,6)
        self.assertEqual(footprint(52,0,2,18,64),(0,0))

    def test_volume_and_contacts(self):
        _,cells = study.build()
        a,_,interfaces = solid_bounds(cells,128,False)
        b,_,_ = solid_bounds(cells,128,True)
        self.assertLess(a.sum(),study.VOLUME)
        self.assertGreater(b.sum(),study.VOLUME)
        self.assertTrue((a>13000).all())
        self.assertAlmostEqual(a[0],13500)
        old = study.contacts(cells)[0]
        np.testing.assert_array_equal(interfaces>0,old>0)

    def test_unseen_piece_and_unresolved(self):
        iou,_,_ = study.overlap(np.array([[0,0,1]]),np.array([[0,-2,-1]]),3)
        np.testing.assert_array_equal(iou,[.5,0,0])

    def test_observation_boundary(self):
        self.assertEqual(list(inspect.signature(study.observe).parameters),
                         ["g","signal","grid","support","envelope"])
        self.assertIs(study.observe,study.bench.observe)
        np.testing.assert_allclose(study.D, np.arange(-49.6875,50,.625))
        np.testing.assert_allclose(study.u.reshape(study.SHAPE)[0],np.arange(-48,49,2))
        np.testing.assert_allclose(study.v.reshape(study.SHAPE)[:,0],np.arange(-62,63,2))

    def test_mass_and_paired_indices(self):
        grid = np.zeros((2,41,40))
        base = dict(phi_mu_deg=grid,profiles=[np.ones(1640)/1640])
        paths = np.array([[20.,0],[1,2],[0,0]])
        signal,profiles = study.forward(paths,np.zeros((2,2)),base)
        np.testing.assert_allclose(profiles.sum(1),1)
        np.testing.assert_allclose(signal[:,0],[35,5.25,0])
        noise = np.arange(3.)[:,None]
        paired = noise[[1,0,2]]
        np.testing.assert_allclose((signal+paired)-(signal/2+paired),signal/2)
