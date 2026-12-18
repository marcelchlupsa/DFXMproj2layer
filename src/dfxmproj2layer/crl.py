"""Paraxial ray transfer for identical parabolic lenslets. All lengths in mm."""
import numpy as np


def propagate(length):
    return np.array([[1., length], [0., 1.]])


def trace(n, spacing, focal, entrance, detector):
    """Return lens-plane height coefficients and the sample-to-image matrix.

    Each cell drifts half a pitch before and after its thin refractive kick.
    Column 0 multiplies sample height, column 1 multiplies launch angle.
    """
    if min(n, spacing, focal, entrance) <= 0 or detector <= entrance+n*spacing:
        raise ValueError("Expected positive dimensions with detector beyond the stack")
    half = propagate(spacing/2)
    kick = np.array([[1., 0.], [-1/focal, 1.]])
    matrix = propagate(entrance)
    heights = []
    for _ in range(n):
        matrix = half @ matrix
        heights.append(matrix[0].copy())
        matrix = half @ kick @ matrix
    return np.array(heights), propagate(detector-entrance-n*spacing) @ matrix


def characteristic_distance(heights):
    """Inverse slope of the most transmitted direction for equal absorption weights."""
    a, b = heights.T
    return float((b @ b)/(a @ b))
