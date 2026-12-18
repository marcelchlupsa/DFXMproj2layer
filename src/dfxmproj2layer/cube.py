"""Height-resolved and integrated signals for a rocked, uniform projected cube."""
from dataclasses import dataclass

import numpy as np
from scipy.special import ndtr


@dataclass(frozen=True)
class Cube:
    side_um: float = 300.
    distance_mm: float = 347.332012912119
    sigma_mrad: float = .165
    two_theta_deg: float = 18.017274
    reference_deg: float = 5.96684

    @property
    def sigma_um(self):
        return self.distance_mm * self.sigma_mrad

    def center(self, alpha_deg):
        """Preferred projected height. Angles use the first-order Bragg relation."""
        slope = 2*np.tan(np.deg2rad(self.two_theta_deg/2))/np.tan(np.deg2rad(self.reference_deg))
        return -1000*self.distance_mm*slope*np.deg2rad(np.asarray(alpha_deg)-self.reference_deg)

    def box(self, h):
        return np.abs(h) <= self.side_um/2

    def acceptance(self, h, alpha_deg):
        return np.exp(-.5*((h-self.center(alpha_deg))/self.sigma_um)**2)

    def local(self, h, alpha_deg):
        return self.box(h) * self.acceptance(h, alpha_deg)

    def total(self, alpha_deg):
        """Mean response across the cube. Equivalent to total flux / open-pupil flux."""
        c = self.center(alpha_deg)
        half = self.side_um/2
        return (np.sqrt(2*np.pi)*self.sigma_um/self.side_um *
                (ndtr((half-c)/self.sigma_um) - ndtr((-half-c)/self.sigma_um)))

    def detector(self, coordinates, alpha_deg):
        """Square image. Detector rows increase down, corresponding to increasing h."""
        return self.local(coordinates, alpha_deg)[:, None] * self.box(coordinates)[None, :]
