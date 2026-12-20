"""Small public controls for projection-only inference and post-freeze geometry."""
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from src.dfxmproj2layer.projection_panel import anchors, capture, fit, rebin, selected_profiles
from experiments.check_s05_panel import assign, overlap_weights, screen, transform


class ProjectionPanelTests(unittest.TestCase):
    def setUp(self):
        self.grid = np.indices((15,17))*.1
        profiles = np.array([np.exp(-((self.grid[0]-.7)**2+(self.grid[1]-mu)**2)/.023)
                             for mu in (.6,1.0)]).reshape(2,-1)
        self.profiles = profiles/profiles.sum(1,keepdims=True)
        self.roi = np.ones(profiles.shape[1],bool)

    def test_projection_choices_and_parents(self):
        data = np.array([[800,650],[800,0],[0,0]]) @ self.profiles
        original = data.copy()
        result = fit(data,self.grid,self.roi,self.profiles)
        np.testing.assert_array_equal(data,original)
        self.assertEqual(result["state"].tolist(),[b"pair",b"single",b"missing"])
        np.testing.assert_allclose(selected_profiles(result,0).sum(0),data[0],atol=1e-10)
        np.testing.assert_allclose(result["cv"],(result["held_residual"]**2).sum(2))
        for m in range(4):
            np.testing.assert_allclose(selected_profiles(result,1,m).sum(0)+result["residual"][1,m],
                                       data[1],atol=1e-10)

    def test_one_anchor_cannot_split(self):
        data = np.array([[600,300]]) @ self.profiles
        fit1 = fit(data,self.grid,self.roi,self.profiles[:1])
        self.assertEqual(fit1["state"][0],b"one_anchor")
        self.assertEqual(fit1["weights"].shape,(1,2,2))
        self.assertTrue(np.isnan(fit1["centers"][0,0,1]).all())

    def test_anchor_excludes_center_duplicates_and_edges(self):
        dtype = [("id",int),("pixel",int),("edge",bool),("support",int),("center_deg",float,2),
                 ("assigned_counts",float)]
        p = np.zeros(5,dtype=dtype)
        p["id"] = np.arange(5)
        p["pixel"] = [0,1,1,2,3]
        p["edge"][4] = True
        p["support"] = 5
        p["assigned_counts"] = 1
        p["center_deg"] = [.7,.6]
        xy = np.array([[0,0],[1,0],[1,0],[0,1],[-1,0]])
        def candidates():
            return anchors([0,0],[.7,.6],p,csr_matrix(np.tile(self.profiles[0],(5,1))),
                           xy,self.grid.reshape(2,-1))
        np.testing.assert_array_equal(candidates()[0][2],[1,3])
        p["support"][3] = 2
        self.assertEqual(candidates(),[])

    def test_mask_excludes_neighboring_signal(self):
        self.roi[:20] = False
        y = np.array([[700,300]]) @ self.profiles
        a = fit(y,self.grid,self.roi,self.profiles)
        y[:,:20] += 1e4
        b = fit(y,self.grid,self.roi,self.profiles)
        np.testing.assert_array_equal(a["cv"],b["cv"])
        frac,inside = capture(self.profiles,self.grid[1].ravel()<.8)
        self.assertTrue(frac[0]>.9 and frac[1]<.1)
        self.assertEqual(inside.tolist(),[True,False])

    def test_rebin_undoes_both_backgrounds(self):
        raw = np.arange(40).reshape(4,10)
        frame,pixel = np.arange(10)*.4,np.arange(4)*1.5
        fine = raw-frame-pixel[:,None]
        actual = rebin(fine,frame,pixel,frame*2,3.)
        np.testing.assert_allclose(actual,raw.mean(0)-frame*2-3.)

    def test_transform_and_half_bin_support(self):
        params = [141.,98.,1.,.98,.04,-.5,.03,-.01]
        xy = np.array([[110.,155.],[112.,157.]])
        d = np.array([44.,49.])
        proj = transform(xy,d,params)
        np.testing.assert_allclose(transform(proj,d,params,True),xy,atol=1e-10)
        w = overlap_weights(np.array([0,0]),np.array([[0.,0.],[.8,.2]]))
        np.testing.assert_allclose(w[0],[1.,.16])
        self.assertEqual(w[1,1],0.)

    def test_distinct_matching_and_strict_share(self):
        ref = np.eye(2)
        order,err = assign(ref[::-1],ref)
        self.assertEqual(order,[1,0])
        np.testing.assert_array_equal(err,[0,0])
        src = np.zeros(2,dtype=[("layer",int),("support",int),("edge",bool),("center_deg",float,2)])
        src["layer"] = [27,28]
        src["support"] = 3
        passed = screen(np.array([.1,.9]),np.eye(2),src,np.ones(2,bool),np.zeros(2))
        self.assertEqual(passed.tolist(),[False,True])


if __name__=="__main__":
    unittest.main()
