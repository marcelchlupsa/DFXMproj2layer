"""Small controls for the within-panel spatial check."""
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from experiments.s05_continuity import library, match


class ContinuityTests(unittest.TestCase):
    def test_cardinality_before_distance(self):
        # Matching the nearest point first would strand the second center.
        centers = np.array([[0.,0.],[.09,0.]])
        held = np.array([[.01,0.],[-.08,0.]])
        links = match(centers,held)
        self.assertEqual({j:i for j,(i,_) in links.items()},{0:1,1:0})

    def test_centers_cannot_reuse_one_detection(self):
        centers = np.array([[0.,0.],[.04,0.]])
        self.assertEqual(match(centers,np.array([[.01,0.]])),{0:(0,.01)})
        self.assertEqual(match(centers,np.empty((0,2))),{})
        self.assertEqual(match(centers[:1],np.array([[.10,0.]])),{})

    def test_omit_whole_neighbor_before_clustering(self):
        dtype = [("id",int),("pixel",int),("edge",bool),("support",int),("center_deg",float,2),
                 ("assigned_counts",float)]
        p = np.zeros(5,dtype=dtype)
        p["id"] = np.arange(5)
        p["pixel"] = [0,1,1,2,3]
        p["support"] = 4
        p["assigned_counts"] = 1
        p["center_deg"] = [.05,.05]
        grid = np.indices((2,2))*.1
        xy = np.array([[0,0],[1,0],[1,0],[0,1],[-1,0]])
        def donors():
            return library(np.array([0,0]),np.array([1,0]),xy,p,csr_matrix(np.full((5,4),.25)),
                           grid,p["center_deg"][0],np.ones(4,bool))
        np.testing.assert_array_equal(donors()[0][2],[3,4])
        p["support"][4] = 2
        self.assertEqual(donors(),[])
