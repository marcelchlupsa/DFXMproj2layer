"""Projection-only controls, including ambiguous identity and gradient retention."""
import inspect
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
from dfxmproj2layer import projected_tracks
from dfxmproj2layer.projected_tracks import Projection, Rule, infer, evidence
from dfxmproj2layer.projected_scoring import (
    LayerDeposits, boundary_distance, correspondence, identify, piece_support, reference_links)


def panel(ray, phi, strength, shape=(1, 3)):
    grid = np.stack((np.linspace(-.5, .5, 101), np.zeros(101)))
    angle = np.column_stack((phi, np.zeros(len(phi))))
    value = np.exp(-((grid[0]-angle[:, :1])/.13)**2)
    value *= np.array(strength)[:, None]/value.sum(1)[:, None]
    return Projection(shape, np.array(ray, int), angle, np.ones(len(ray), bool),
                      np.array(strength, float), sparse.csr_matrix(value), grid)


class Tracks(unittest.TestCase):
    def test_ranking_reversals_and_overlap(self):
        obs = panel([0,0,1,1,2,2], [0,.27]*3, [100,1,2,80,75,1])
        group, status = infer(obs, obs.graph())
        np.testing.assert_array_equal(group, [0,1]*3)
        np.testing.assert_array_equal(np.flatnonzero(obs.dominant()), [0,3,4])
        self.assertEqual((status == 1).sum(), 4)
        mask = np.ones((3,2), bool)
        records, aligned, meta = correspondence(mask, obs.ray, 42-3*group, group)
        self.assertEqual(meta["merged"], 0)
        self.assertEqual(records[1]["iou"], 1)
        np.testing.assert_array_equal(aligned, group)

    def test_underdetermined_identity(self):
        obs = panel([0,1,2], [0,.02,.2], [1,1,1])
        for gap in [0, .08]:
            identity, index, _ = identify(obs, np.ones((3,2), bool), [[0,0],[gap,0]])
            np.testing.assert_array_equal(identity, [-2,-2,-1])
            self.assertTrue((index < 0).all())

    def test_real_gradient_over_many_steps(self):
        phi = np.arange(8)*.04
        obs = panel(range(8), phi, [1,3,6,20,1,9,4,3], (1,8))
        graph = obs.graph()
        for cfg in (Rule(), Rule(.15,.30,True)):
            group, status = infer(obs, graph, cfg)
            self.assertEqual(len(np.unique(group)), 1)
            self.assertTrue((status == 1).all())
            self.assertAlmostEqual(np.polyfit(obs.ray*2, obs.angle[:,0], 1)[0], .02)
        self.assertLess(evidence(obs, graph)["acceleration"].max(), 1e-10)

    def test_extra_missing_and_duplicate(self):
        obs = panel([0,0,1], [.01,0,.4], [1,1,1])
        m = np.ones((3,1), bool)
        identity, index, _ = identify(obs, m, [[0,0]])
        np.testing.assert_array_equal(identity, [-3,0,-1])
        np.testing.assert_array_equal(index.ravel(), [1,-1,-1])
        records, _, _ = correspondence(m, obs.ray, np.array([11,22,22]), identity)
        self.assertAlmostEqual(records[0]["iou"], 1/3)

    def test_merged_and_fragmented(self):
        m = np.eye(2, dtype=bool)[[0,0,1,1]]
        rows, _, meta = correspondence(m, np.arange(4), np.array([7,8,8,8]), np.array([0,0,1,1]))
        self.assertEqual((meta["merged"],meta["fragmented"]), (1,1))
        self.assertAlmostEqual(rows[1]["iou"], 2/3)

    def test_empty(self):
        obs = panel([],[],[])
        group, status = infer(obs, obs.graph())
        self.assertEqual(len(group)+len(status), 0)
        for n in (0,2):
            rows, _, meta = correspondence(np.zeros((3,n), bool), obs.ray, group, group)
            self.assertEqual(meta["tracks"], 0)
            self.assertEqual(len(rows), n)

    def test_anisotropic_face_coordinates(self):
        a = np.zeros((3,5), bool)
        a[1,1] = True
        u, v = np.arange(5)*3, np.arange(3)*10
        x = boundary_distance(a, np.roll(a, 1, axis=1), u, v)
        y = boundary_distance(a, np.roll(a, 1, axis=0), u, v)
        self.assertGreater(y[0], x[0])
        q = np.arange(15)[:,None]
        for axis, delta in [(0,1),(1,5)]:
            left, right = reference_links(q, a.shape, axis)
            self.assertTrue(((right-left) == delta).all())

    def test_piece_and_deposit_overlaps(self):
        np.testing.assert_array_equal(piece_support(np.array([[0,1,-1],[1,1,1]]),2),
                                      [[True,True],[False,True]])
        d = LayerDeposits(*map(np.array, ([1,1,2], [5,5,10], [0,1,2], [7,8,7], [0,0,0],
            [[0,0],[0,0],[0,0]], [.5,.3,.2], [1,1,1], [True]*3,
            ["validation","validation","calibration"])))
        ids, ref = d.reference("validation", 2)
        np.testing.assert_array_equal(ids, [7,8])
        np.testing.assert_allclose(ref.toarray(), [[.5,.3],[0,0]])
        d.sheet_id[2] = 1
        with self.assertRaises(ValueError):
            d.reference("validation", 2)

    def test_projection_only_boundary(self):
        self.assertEqual(set(Projection.__slots__),
                         {"shape","ray","angle","eligible","integral","profiles","grid"})
        for word in ("h5py","truth","projected_scoring","layer_id","support_mask"):
            self.assertNotIn(word, inspect.getsource(projected_tracks))
        obs = panel([0,1],[0,0],[1,2])
        with self.assertRaises(ValueError):
            infer(obs, dict(obs.graph(), truth=np.ones(2)))
