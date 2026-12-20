"""Numerical controls for Work Package B geometry, scoring and censoring."""
import unittest
from pathlib import Path
import sys

import numpy as np
from scipy import sparse

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from dfxmproj2layer.benchmark_geometry import (
    Detector,centers,coarse_average,footprints,sphere_placement,sphere_intervals,
    beta_lengths,boundary_paths
)
from dfxmproj2layer.benchmark_observations import catalogs,extend_integrals,signed_aperture,assignments
from dfxmproj2layer.benchmark_scoring import match_faces,boundary_scores,spatial_scores


class GeometryTests(unittest.TestCase):
    def test_matched_grid_conserves_signal(self):
        u = centers(8,.5)
        v = centers(4,.5)
        det = Detector(.5,u,v,np.arange(10),18.)
        x,y = det.uv
        all_x,all_y = zip(*footprints(det,4))
        np.testing.assert_allclose(np.mean(all_x,axis=0),x)
        np.testing.assert_allclose(np.mean(all_y,axis=0),y)
        self.assertAlmostEqual(max(a[0] for a in all_x)-min(a[0] for a in all_x),.375)
        data = np.column_stack((x*x+y*y,x*y))
        coarse = coarse_average(data,(4,8))
        np.testing.assert_allclose(16*coarse.sum(0),data.sum(0))

    def test_sphere_ray_and_volume(self):
        radius = 3.
        c = .9
        d,u,h = 1.7,2.8,4.2
        v = h*c-d*np.sqrt(1-c*c)
        lo,hi = sphere_intervals(np.array([u,u+radius,u+2*radius]),np.full(3,v),
                                 c,[d,u,h],radius)
        np.testing.assert_allclose((hi-lo)/c,[2*radius,0,0],atol=1e-12)
        np.testing.assert_allclose((hi[0]+lo[0])/2,d,atol=1e-12)
        xy = centers(128,.05)
        x,y = np.meshgrid(xy+u,xy+v)
        a,b = sphere_intervals(x.ravel(),y.ravel(),c,[d,u,h],radius)
        np.testing.assert_allclose((b-a).sum()*.05**2/c,4*np.pi*radius**3/3,rtol=1e-4)
        path = np.broadcast_to([-10.,10.],(3,1,2))
        np.testing.assert_allclose(beta_lengths(path,[(lo,hi)],c).ravel(),20/c-np.array([2*radius,0,0]))

    def test_disjoint_sphere_layouts(self):
        from scipy.spatial.distance import pdist
        for r,n,s in [(8.,93,462508),(10.,23,462510)]:
            xyz,*_ = sphere_placement(r,n,s)
            self.assertGreater(pdist(xyz).min(),2*r)
            self.assertLess(max(abs(xyz[:,2]))+r,50)
            self.assertLess(max(np.linalg.norm(xyz[:,:2],axis=1))+r,50)

    def test_boundary_ambiguity(self):
        u = np.arange(-49.,50.)
        a,b = [boundary_paths(u,1.65,m) for m in [False,True]]
        np.testing.assert_array_equal(np.diff(a,axis=2),np.diff(b,axis=2))
        np.testing.assert_array_equal(np.diff(a,axis=2).sum(1).ravel(),90.)
        self.assertEqual(a[len(u)//2,0,1],0)
        self.assertGreater(a[-1,0,1],a[0,0,1])


class ScoringTests(unittest.TestCase):
    def test_unique_boundary_pairs(self):
        true = np.array([1.,2.])
        predicted = np.array([0.,1.,10.])
        a,b = match_faces(true,predicted,1.)
        np.testing.assert_array_equal(a,[0,1])
        np.testing.assert_array_equal(b,[0,1])

    def test_boundary_localization(self):
        truth = np.array([[0,0,0,1,1,1],[0,0,0,1,1,1]])
        centers = np.array([[0.,1.],[2.,3.]])
        for shift in [0,1]:
            pred = np.array([[0,0,0,1,1,1],[0,0,0,1,1,1]])
            if shift:
                pred[0,3] = 0
                pred[1] = [0,0,0,0,0,1]
            stats = boundary_scores(truth,pred,centers[pred],centers,np.arange(6)*.75,.75)
            self.assertEqual(stats["local_matches"],2 if not shift else 1)
            self.assertEqual(stats["local_fp"],shift)
            self.assertEqual(stats["local_fn"],shift)
            self.assertEqual(stats["exact_matches"],2 if not shift else 0)
            self.assertEqual(stats["local_correct"],2 if not shift else 1)
            self.assertEqual(stats["local_mae_um"],.75 if shift else 0.)
        pred[:,:] = -2
        missing = boundary_scores(truth,pred,np.full((*truth.shape,2),np.nan),centers,
                                   np.arange(6)*.75,.75)
        self.assertEqual(missing["local_recall"],0.)
        self.assertTrue(np.isnan(missing["local_precision"]))

    def test_distinguishes_repeated_angle_and_spatial_join(self):
        truth = np.array([[0,0,1,1,2,2,2,2]])
        pred = np.array([[0,0,0,0,1,1,2,-2]])
        good_angle = pred>=0
        s = spatial_scores(truth,pred,good_angle,2.,[1.,1.,4.,2.])
        self.assertEqual(s["false_joins"],1)
        self.assertEqual(s["fragmented"],1)
        self.assertEqual(s["samples_missed"],1)
        self.assertAlmostEqual(s["iou_unweighted"],.25)
        self.assertAlmostEqual(s["iou_volume"],.3125)
        self.assertLess(spatial_scores(truth,pred,np.zeros_like(good_angle),2.,
                                       [1.,1.,4.,2.])["iou_angular"],s["iou_angular"])

    def test_unmatched_extra_boundary(self):
        truth = np.array([[0,0,0,1,1,1]])
        pred = np.array([[0,2,2,1,1,1]])
        centers = np.array([[0.,0.],[1.,1.]])
        assigned = centers[np.where(pred==2,0,pred)]
        s = boundary_scores(truth,pred,assigned,centers,np.arange(6),1.)
        self.assertEqual(s["local_matches"],1)
        self.assertEqual(s["local_correct"],1)
        self.assertEqual(s["local_fp"],1)


class ObservationTests(unittest.TestCase):
    def test_reconstruct_censoring_without_truth(self):
        grid = np.indices((9,9)).astype(float)*.1
        signal = np.zeros((2,81))
        signal[0,[29,30,31,32,33]] = [4.,8.,10.,7.,4.]
        signal[0,34] = -2.
        obs = catalogs(signal,grid,1.)
        hi,lo = obs[6],obs[3]
        self.assertEqual(len(hi["ray"]),1)
        np.testing.assert_array_equal(hi["integral"],[25.])
        total,_,lower = extend_integrals(hi,lo)
        np.testing.assert_array_equal(total,[33.])
        np.testing.assert_array_equal(lower,[0])
        signed,count = signed_aperture(signal,grid,hi,[0])
        self.assertEqual(signed[0],31)
        self.assertGreater(count[0],5)
        empty = np.zeros((2,5),bool)
        empty[0] = True
        summary,links,result = assignments(hi,(1,2),empty,empty)
        self.assertFalse(summary["seed"].any())
        np.testing.assert_array_equal(result["hybrid"]["assignment"],np.full((2,5),-1))

    def test_low_domain_merger_prevents_extension(self):
        high = dict(ray=np.array([0,0]),profiles=sparse.csr_matrix([[10,0,0],[0,0,7]]),
                    integral=np.array([10,7]),sigma_integral=np.ones(2))
        low = dict(ray=np.array([0]),profiles=sparse.csr_matrix([[10,4,7]]),
                   integral=np.array([21]),sigma_integral=np.ones(1))
        result,_,adopted = extend_integrals(high,low)
        np.testing.assert_array_equal(result,high["integral"])
        np.testing.assert_array_equal(adopted,[-1,-1])

class PhysicalMatching(unittest.TestCase):
    def test_large_piece_wins_on_physical_objective(self):
        truth = np.repeat([0, 1], [90, 10])
        pred = np.where(np.arange(100) >= 70, 19, -1)
        s = spatial_scores(truth, pred, truth == 0, 1, [90, 10])
        self.assertAlmostEqual(s["iou_unweighted"], 1/6)
        self.assertAlmostEqual(s["historical_iou_volume"], 1/30)
        self.assertAlmostEqual(s["historical_iou_angular"], .18)
        self.assertAlmostEqual(s["iou_volume"], .18)
        self.assertAlmostEqual(s["iou_angular"], .18)
        self.assertEqual(s["unmatched_true"], 1)
        self.assertEqual(spatial_scores(truth, pred, truth == 1, 1, [90, 10])["iou_angular"], 0)

    def test_permutation_fragments_joins_and_background(self):
        t = np.array([0, 0, 0, 1, 1, -1, -1])
        p = np.array([0, 0, 1, 1, 2, 2, 3])
        result = []
        for ids in ([0, 1, 2, 3], [101, 20, 12, 6]):
            s = spatial_scores(t, np.array(ids)[p], p != 2, [2, 1, 1, 1, 1, 2, 1], [4, 2, 1])
            self.assertEqual(s["fragmented"], 2)
            self.assertEqual(s["false_joins"], 1)
            self.assertEqual(s["extra_predictions"], 2)
            self.assertEqual(s["samples_missed"], 1)
            self.assertLessEqual(s["iou_angular"], s["iou_volume"])
            result.append(s["iou_volume"])
        np.testing.assert_allclose(result, (3+2/3)/7)

    def test_no_samples_or_intersection(self):
        for pred in ([-1, -1], [-1, 7]):
            s = spatial_scores([0, -1], pred, [True, True], 1, [1, 2])
            self.assertEqual(s["iou_volume"], 0)
            self.assertEqual(s["iou_angular"], 0)
            self.assertEqual(s["unmatched_true"], 2)
        s = spatial_scores(np.array([], int), np.array([], int), [], 1, [])
        self.assertTrue(np.isnan(s["iou_volume"]))
