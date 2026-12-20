"""Verify core paths against an explicit heap search over physical voxels."""
from heapq import heappop, heappush
from itertools import product
import unittest

import numpy as np
from scipy.special import expit

from src.dfxmproj2layer.phase_paths import phase_scores


WIDTH = 1.375
TOL = 8e-8


def reference_edge(values):
    """Every physical core voxel starts at zero. Paths continue through uncertain voxels."""
    intensity = values.astype(np.float32)
    valid = (intensity > 17.25) & (intensity <= 52.75)
    beta = (intensity >= 34) & (intensity <= 40)
    alpha = (intensity >= 44) & (intensity <= 50)
    uncertain = valid & ~(beta | alpha)
    distances = []
    for core in (beta, alpha):
        dist = np.full(values.shape, 12.)
        queue = [(0., pos) for pos in zip(*np.nonzero(core))]
        dist[core] = 0.
        while queue:
            distance, pos = heappop(queue)
            if distance != dist[pos]:
                continue
            for axis, sign in product(range(values.ndim), (-1, 1)):
                neighbor = list(pos)
                neighbor[axis] += sign
                if not 0 <= neighbor[axis] < values.shape[axis]:
                    continue
                p = tuple(neighbor)
                if uncertain[p]:
                    step = 1 + ((intensity[p] - intensity[pos]) / np.float32(WIDTH)) ** np.float32(2)
                    new = distance + float(step)
                    if new < dist[p]:
                        dist[p] = new
                        heappush(queue, (new, p))
        distances.append(dist)
    db, da = distances
    score = np.where(uncertain & ((db < 12) | (da < 12)), expit((da-db)/2), beta)
    return score * expit((values-17.25)/WIDTH), distances


class PhasePathTests(unittest.TestCase):
    def check_reference(self, img):
        expected, distances = reference_edge(img)
        got = phase_scores(img, WIDTH)[1]
        np.testing.assert_allclose(got, np.nan_to_num(expected), atol=TOL, rtol=0)
        return got, distances

    def test_alternative_neighbors(self):
        for dim, phase in product((2, 3), (0, 1)):
            query, near, far = [(41., 40., 39.), (43., 44., 45.)][phase]
            center = (1,)*dim
            primary = (0,) + center[1:]
            alternative = (1,0) + center[2:]
            observed, distances = [], []
            for existing, extra in [(near,np.nan),(near,near),(near,far),(far,np.nan),(far,near)]:
                with self.subTest(dim=dim, phase=phase, existing=existing, extra=extra):
                    img = np.full((3,)*dim,np.nan)
                    img[center], img[primary], img[alternative] = query, existing, extra
                    got, dist = self.check_reference(img)
                    observed.append(got[center])
                    distances.append(dist[phase][center])
            self.assertEqual(observed[0], observed[1])
            self.assertEqual(observed[0], observed[2])
            self.assertEqual(observed[0], observed[4])
            self.assertEqual(distances[0], distances[4])
            self.assertLess(distances[4], distances[3])
            self.assertGreater((observed[4]-observed[3]) * (1 if phase==0 else -1), 0.)

    def test_competing_cores_boundaries_and_saturation(self):
        img = np.array([[40.,42.,44.,np.nan,39.,51.,-22.],
                        [np.nan,42.,52.,65.,0.,31.,np.nan],
                        [39.,42.,np.nan,38.,42.,17.,53.]])
        edge, (db, da) = self.check_reference(img)
        self.assertAlmostEqual(edge[0,1], .5, places=7)
        self.assertEqual(db[0,5], 12.)
        self.assertEqual(da[0,5], 12.)
        self.assertEqual(edge[0,5], 0.)
        self.assertEqual(edge[0,6], 0.)
        self.assertEqual(edge[2,6], 0.)
        self.assertEqual(edge[1,3], 0.)
        self.check_reference(img[None])

    def test_random_masks_and_symmetries(self):
        rng = np.random.default_rng(4027)
        values = [np.nan, 0., 17.25, 20., 33., 34., 37., 40., 42., 43., 44., 48., 50., 51., 52.75, 60.]
        for shape in [(2,4),(5,7),(2,3,4),(4,5,6)]:
            for _ in range(15):
                img = rng.choice(values, size=shape)
                got, _ = self.check_reference(img)
                reflected = np.flip(img.T,axis=0)
                other, _ = self.check_reference(reflected)
                np.testing.assert_allclose(other,np.flip(got.T,axis=0),atol=TOL,rtol=0)
