"""Small regression cases for the saved scan format."""

from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np
from scipy import sparse

from src.dfxmproj2layer.scan import angular_centroids, read_sparse_scan


class ReadSparseScanTest(unittest.TestCase):
    def setUp(self):
        workspace = Path(__file__).resolve().parents[1]
        scratch = workspace / ".dfxm"
        scratch.mkdir(exist_ok=True)
        tmp = self.enterContext(tempfile.TemporaryDirectory(dir=scratch))
        self.metadata = Path(tmp) / "scan.h5"
        self.signal = Path(tmp) / "scan.npz"
        self.phi = np.array([[4.0, 4.0, 4.0], [3.0, 3.0, 3.0]])
        self.mu = np.array([[8.0, 9.0, 10.0], [10.0, 9.0, 8.0]])
        self.matrix = sparse.csr_matrix(([11, 17, 23], ([0, 3, 5], [2, 1, 0])), shape=(6, 4))
        with h5py.File(self.metadata, "x") as handle:
            handle["phi"] = self.phi
            handle["mu_center"] = self.mu
            handle["sec"] = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
        sparse.save_npz(self.signal, self.matrix)

    def test_preserves_grid_order_signal_and_median_exposure(self):
        signal, motors, exposure = read_sparse_scan(self.metadata, self.signal)
        np.testing.assert_array_equal(motors, np.stack((self.phi, self.mu)))
        self.assertEqual((signal != self.matrix).nnz, 0)
        self.assertEqual(exposure, 3.5)

    def test_rejects_signal_with_missing_angular_row(self):
        sparse.save_npz(self.signal, self.matrix[:-1])
        with self.assertRaisesRegex(ValueError, "one row per angular setting"):
            read_sparse_scan(self.metadata, self.signal)

    def test_centroids_use_measured_motor_pairs_and_mask_empty_bins(self):
        signal = sparse.csr_matrix([[0, 0], [1, 0], [0, 0], [0, 0], [3, 0], [0, 0]])
        centers, counts = angular_centroids(signal, np.stack((self.phi, self.mu)))
        np.testing.assert_array_equal(counts, [4, 0])
        np.testing.assert_array_equal(centers[0], [3.25, 9.0])
        self.assertTrue(np.isnan(centers[1]).all())
