"""Small graph and geometry checks for conditional projection assignments."""
import unittest

import numpy as np

from src.dfxmproj2layer.ray_assignment import (
    edge_seeds,interval_ids,occupancy,propagate,resolve)


class RayTests(unittest.TestCase):
    def test_empty_and_half(self):
        np.testing.assert_array_equal(occupancy(np.array([0,2,4]),np.array([0,1,1])),
                                      [False,True,False])

    def test_run_boundaries(self):
        mask = np.array([[1,0,1],[1,1,0]],bool)
        np.testing.assert_array_equal(interval_ids(mask),[[1,0,2],[3,3,0]])

    def test_exclude_unlinked_multiple_and_ineligible(self):
        mask = np.ones((4,2),bool)
        ray = np.array([0,1,1,2,3])
        ok = np.array([1,1,1,1,0],bool)
        linked = np.array([1,1,1,0,1],bool)
        np.testing.assert_array_equal(edge_seeds(mask,mask,ray,ok,linked)[2],
                                      [True,False,False,False,False])

    def compute(self,direct,sources=(1,0,0)):
        mask = np.array([[1,1,0,0],[0,1,0,1]],bool)
        ray = np.array([0,1,1])
        edges = dict(left=np.array([0,0]),right=np.array([1,2]),
                     distance=np.array([.02,.04]),cosine=np.array([.9,.8]))
        cost = propagate(mask,ray,np.ones(3,bool),np.array(sources,bool),
                         edges,np.array([1,0]),direct)
        return cost,resolve(cost,ray,mask.shape)[0]

    def test_alternative_and_gap(self):
        _,pop = self.compute(False)
        cost,direct = self.compute(True)
        self.assertEqual(pop[1,1],1)
        self.assertEqual(direct[1,1],-2)
        self.assertTrue(np.isfinite(cost[1:,1]).all())
        self.assertTrue(np.isinf(cost[:,3]).all())
        self.assertEqual(direct[1,3],-1)

    def test_no_seed_no_label(self):
        for mode in (False,True):
            cost,labels = self.compute(mode,(0,0,0))
            self.assertTrue(np.isinf(cost).all())
            self.assertTrue((labels==-1).all())
