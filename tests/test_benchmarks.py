"""Small verifications of the S05 and strain benchmark conventions."""

import unittest

import numpy as np

from src.dfxmproj2layer.secondary_support import supports_peak
from src.dfxmproj2layer.strain import aperture_gradient, fit_strain_rows


class BenchmarkTest(unittest.TestCase):
    def test_s05_layer_shares_are_strict_but_capture_threshold_is_inclusive(self):
        np.testing.assert_array_equal(
            supports_peak(
                np.array([True, True, True, True, False, True]),
                np.array([True, True, True, True, True, False]),
                np.array([.11, .10, .11, .11, .11, .11]),
                np.array([.11, .11, .10, .11, .11, .11]),
                np.array([.50, .60, .60, .49, .60, .60]),
            ),
            [True, False, False, False, False, False],
        )

    def test_strain_fit_uses_saved_bin_centers_and_supported_rows(self):
        image = np.tile([2.0, -6.0, -14.0, -22.0], (3, 1)).T
        image[1, 1:] = np.nan
        image[2, 2] = 1000.0
        fit = fit_strain_rows(image, minimum_valid=2)
        np.testing.assert_array_equal(fit.row, [1.5, 9.5, 13.5])
        self.assertAlmostEqual(fit.slope, -2.0)
        self.assertAlmostEqual(fit.intercept, 5.0)

    def test_aperture_gradient_agrees_with_centered_ray_and_bragg_law(self):
        pitch_um, distance_mm, two_theta = 0.46, 330.3, 18.0
        theta = np.deg2rad(two_theta / 2)
        ray = np.arctan(pitch_um / (distance_mm * 1000)) / 2
        finite_difference = 1e6 * (np.sin(theta + ray) - np.sin(theta - ray)) / (2 * np.sin(theta))
        self.assertAlmostEqual(aperture_gradient(pitch_um, distance_mm, two_theta), finite_difference, places=8)
