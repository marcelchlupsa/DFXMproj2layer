"""Small controls for material masks, partition geometry and depth attribution."""
import unittest
import numpy as np
from src.dfxmproj2layer.phase_paths import reference,phase_scores,chord_scores,runs
from src.dfxmproj2layer.partition_cube import (
    pieces,orientations,intersect,combine,components,overlap)


class MaterialTests(unittest.TestCase):
    def test_tails(self):
        x=np.array([[-30.,-12.5,0.,18.,39.,42.,46.,52.75,60.,np.nan]])
        np.testing.assert_array_equal(reference(x),[[0,1,1,2,2,3,3,3,4,-1]])
        for w in phase_scores(x,1.375):
            self.assertTrue(np.all(w[0,[0,1,2,8,9]]==0))
            self.assertGreater(w[0,4],w[0,6])

    def test_edge_and_artifact_barrier(self):
        x=np.array([[39.,41.,42.,80.,42.,43.,46.]])
        soft,edge=phase_scores(x,1.375)
        self.assertEqual(soft[0,2],soft[0,4])
        self.assertGreater(edge[0,2],edge[0,4])
        self.assertEqual(edge[0,3],0)

    def test_bins(self):
        a=chord_scores(np.array([0,0,2]),np.array([1.,0.,1.]),(1,4))
        np.testing.assert_array_equal(a,[[.5,0,1.,0]])
        self.assertEqual(runs(a>=.5)[0],2)


class PlateTests(unittest.TestCase):
    def test_exact_planes(self):
        parts=pieces([(-15,15),(15,50)],10.)
        np.testing.assert_array_equal(parts["parent"],[0,0,1,1])
        length=intersect(np.array([[[-15.,15.],[15.,50.]]]),parts,.8)
        np.testing.assert_allclose(length,[[12.5,6.25,6.25,12.5]])
        # Exact tangency gives no extra fragment.
        self.assertEqual(len(pieces([(-10,10)],10)),1)

    def test_angles(self):
        parts=pieces([(-50,50)],6.25)
        base=np.array([[3.5,12.65]])
        angles=orientations(base,parts,.12)
        np.testing.assert_allclose(np.linalg.norm(np.diff(angles,axis=0),axis=1),.12)
        np.testing.assert_array_equal(orientations(base,parts,0),base[parts["parent"]])

    def test_disconnected_same_angle(self):
        a=np.array([[0,0,-1,0],[1,1,-1,1]])
        pred=components(a,np.array([3,3]),(1,2))
        self.assertEqual(pred[0,0],pred[1,1])
        self.assertNotEqual(pred[0,0],pred[0,3])
        best,_,_=overlap(pred,pred,total=3)
        np.testing.assert_array_equal(best,[1,1,0])

    def test_conflicts_and_abstention(self):
        a=np.array([[0,0,-1,-1]])
        b=np.array([[-2,-2,-1,1]])
        dist=np.array([[2.,3.,np.inf,np.inf],[4.,4.,np.inf,2.]])
        np.testing.assert_array_equal(combine(a,b,dist,np.array([0,0])),[[0,-2,-1,1]])
        np.testing.assert_array_equal(overlap(np.array([[0,1]]),np.array([[-1,-1]]))[0],[0,0])
