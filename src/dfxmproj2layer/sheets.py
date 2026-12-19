"""Horizontal illumination sheets through a slab normal to parallel outgoing rays."""
from dataclasses import dataclass

import numpy as np
from scipy.special import erf


def _axis(values):
    z = np.asarray(values, dtype=float)
    if z.ndim != 1 or not z.size or not np.isfinite(z).all():
        raise ValueError("Expected a nonempty finite vector")
    return z


def plane_slopes(beta_deg, a, b):
    """U = a D + b H = s t + c v in the centered ray coordinate system."""
    if not (0 < beta_deg < 90 and np.isfinite([a, b]).all()):
        raise ValueError("Use a finite plane and an acute scattering angle")
    beta = np.deg2rad(beta_deg)
    s = a*np.cos(beta) + b*np.sin(beta)
    c = -a*np.sin(beta) + b*np.cos(beta)
    # Exact parallelism can leave roundoff after a change of basis.
    if abs(s) <= 8*np.finfo(float).eps * (abs(a) + abs(b)):
        s = 0.
    return float(s), float(c)


@dataclass(frozen=True)
class SheetGrid:
    rows: np.ndarray
    thickness: float
    beta_deg: float
    pitch: float
    sigma: float
    area: float
    heights: np.ndarray
    intervals: np.ndarray
    gap_um: np.ndarray

    def measure(self, columns, a, b):
        """Return unit-peak illuminated lengths [phase,sheet,row,column,A/B] in µm."""
        u = _axis(columns)
        s, c = plane_slopes(self.beta_deg, a, b)
        sin_b = np.sin(np.deg2rad(self.beta_deg))
        mid = self.rows*np.cos(np.deg2rad(self.beta_deg))
        offset = u[None, :] - c*self.rows[:, None]
        # Indicator for B is offset >= s*t. Include equality for a parallel ray.
        if s == 0:
            cut = np.where(offset >= 0, self.thickness/2, -self.thickness/2)
        else:
            cut = np.clip(offset/s, -self.thickness/2, self.thickness/2)

        def primitive(t):
            dh = sin_b*t + mid[:, None] - self.heights[:, :, None, None]
            z = np.clip(dh/self.sigma, -4., 4.)
            return (self.sigma*np.sqrt(np.pi/2)/sin_b)*erf(z/np.sqrt(2))

        split = primitive(cut)
        low = split - primitive(-self.thickness/2)
        high = primitive(self.thickness/2) - split
        return np.stack((high, low) if s >= 0 else (low, high), axis=-1)

    def integrate(self, measurements):
        """Rectangle quadrature over sheet center H, preserving absolute gain."""
        if measurements.shape[:3] != self.intervals.shape[:3]:
            raise ValueError("Expected phase, sheet and row axes of this grid")
        return measurements.sum(axis=1) * (self.pitch/self.area)


def sheet_grid(rows, thickness, beta_deg, pitch, phases, fwhm):
    """Build a common sheet lattice for all rows. Phase is a fraction of pitch."""
    v, phase = _axis(rows), _axis(phases)
    if (not np.isfinite([thickness, pitch, fwhm]).all() or min(thickness, pitch, fwhm) <= 0
            or not 0 < beta_deg < 90 or np.any((phase < 0) | (phase >= 1))):
        raise ValueError("Invalid slab, angle, sampling pitch, phase or sheet width")
    beta = np.deg2rad(beta_deg)
    sigma = fwhm/np.sqrt(8*np.log(2))
    area = sigma*np.sqrt(2*np.pi)*erf(4/np.sqrt(2))
    mid = v*np.cos(beta)
    radius = thickness/2*np.sin(beta) + 4*sigma
    # Include exterior centers whenever a finite tail reaches any ray.
    first = int(np.ceil((mid.min()-radius)/pitch - phase.max()))
    last = int(np.floor((mid.max()+radius)/pitch - phase.min()))
    heights = pitch*(np.arange(first, last+1)[None, :] + phase[:, None])
    bounds = (heights[:, :, None, None] - mid[:, None] + np.array([-4, 4])*sigma)/np.sin(beta)
    bounds = np.clip(bounds, -thickness/2, thickness/2)
    # Intervals have ordered starts and ends. Count overlapping illuminations once.
    lo, hi = bounds[..., 0], bounds[..., 1]
    start = lo.copy()
    start[:, 1:] = np.maximum(lo[:, 1:], hi[:, :-1])
    gaps = np.maximum(0., thickness - (hi-start).sum(axis=1))
    return SheetGrid(v, thickness, beta_deg, pitch, sigma, area, heights, bounds, gaps)
