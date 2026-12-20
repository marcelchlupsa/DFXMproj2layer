"""Public controls for the 4B population catalogs."""
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from src.dfxmproj2layer.populations import candidates,segment,moments,group_sites,window_edges
from experiments.match_populations import transfer
from experiments.depth_order import intervals


class PopulationTests(unittest.TestCase):
    def test_no_wrap_and_no_bridge(self):
        sites = np.array([[0,0,0],[0,0,1],[0,0,2],[0,1,0],[1,0,2]])
        keep = np.array([True,False,True,True,True])
        code,edges = candidates(sites,np.zeros((5,2)),csr_matrix(np.ones((5,3))),keep)
        pop,_ = segment(code,edges,keep)
        self.assertEqual(pop[1],-1)
        self.assertEqual(pop[0],pop[3])
        self.assertEqual(pop[2],pop[4])
        self.assertNotEqual(pop[0],pop[2])

    def test_no_collision_even_along_loop(self):
        code = np.array([0,1,2,3,0])
        edges = dict(left=np.arange(4),right=np.arange(1,5),distance=np.arange(4)*.02,
                     cosine=np.ones(4),reciprocal=np.ones(4,bool))
        labels,state = segment(code,edges,np.ones(5,bool))
        self.assertNotEqual(labels[0],labels[-1])
        np.testing.assert_array_equal(state,[1,1,1,-1])

    def test_reciprocal_angular_and_shape_gates(self):
        sites = np.array([[0,0],[1,0],[1,0],[2,0]])
        ctr = np.array([[0,0],[0,.02],[0,.08],[0,.10]])
        prof = csr_matrix([[1,0],[1,0],[1,0],[0,1]])
        valid = np.ones(4,bool)
        code,edges = candidates(sites,ctr,prof,valid)
        labels,_ = segment(code,edges,valid)
        self.assertEqual(labels[0],labels[1])
        self.assertNotEqual(labels[0],labels[2])
        self.assertNotEqual(labels[2],labels[3])
        alt,_ = segment(code,edges,valid,min_cos=0)
        self.assertEqual(alt[2],alt[3])

    def test_coalesce_only_same_site_and_population(self):
        pop,pix = [1,1,2,1],[4,4,4,5]
        a = csr_matrix([[1,0],[2,1],[0,3],[0,2]])
        sites,agg = group_sites(pop,pix,a)
        np.testing.assert_array_equal(sites,[[1,4],[1,5],[2,4]])
        np.testing.assert_array_equal(agg.toarray(),[[3,1],[0,2],[0,3]])

    def test_site_and_intensity_weights(self):
        index = [0,0,1]
        angles = np.array([[0.,0.],[0.,2.],[1.,2.]])
        a,spread = moments(index,angles,[1,1,1])
        b,weighted = moments(index,angles,[1,3,2])
        np.testing.assert_allclose(a,[[0,1],[1,2]])
        np.testing.assert_allclose(b,[[0,1.5],[1,2]])
        np.testing.assert_allclose(spread,[1,0])
        np.testing.assert_allclose(weighted,[np.sqrt(.75),0])

    def test_motor_resampling_and_mask(self):
        source = np.indices((3,3),dtype=float)
        target = np.array([[.25,2.,3.],[1.5,2.,1.]])
        op = transfer(source,target)
        np.testing.assert_allclose(op.sum(1).A1,[1,1,0])
        np.testing.assert_allclose(op@(source[0]+2*source[1]).ravel(),[3.25,6,0])

    def test_gaps_and_cropped_edges(self):
        runs = intervals(np.array([True,True,False,False,True]))
        np.testing.assert_array_equal(runs,[[0,2],[4,5]])
        self.assertEqual(window_edges([0,0,1],[0,1,0]),8)


if __name__=="__main__":
    unittest.main()
