"""Complete null-plane momentum and a finite-size incoming preparation test."""
from math import cosh, isfinite, sinh
import cmath

import numpy as np


def squeeze_moments(r, angle=0.):
    """One normalized mode: <a†a> and <aa> with the standard squeeze phase."""
    if not (isfinite(r) and r >= 0 and isfinite(angle)):
        raise ValueError("finite nonnegative squeeze and finite phase required")
    s = sinh(r)
    return s*s, -cmath.exp(1j*angle)*s*cosh(r)


def squeezed_vv(derivative, r, angle=0.):
    """Vacuum-subtracted minimal scalar T_vv/hbar for this one mode."""
    z = np.asarray(derivative)
    n, m = squeeze_moments(r, angle)
    return 2*n*np.abs(z)**2+2*np.real(m*z*z)


def plane_charge(momentum, occupation):
    """Return P_v/hbar; occupation contains number weights, including quadrature."""
    p, n = np.asarray(momentum, dtype=float), np.asarray(occupation, dtype=float)
    if not (p.shape == n.shape and np.all(np.isfinite(p)) and np.all(p > 0)
            and np.all(np.isfinite(n)) and np.all(n >= 0)):
        raise ValueError("matching positive momenta and finite nonnegative occupation weights required")
    return float(np.sum(p*n))


def localized_floor(number, radius, total_u, mass=0.):
    """Lower P_v/hbar given mean number, canonical 2D rms radius, and P_u/hbar.

    Wave-number mass is m_physical/hbar (c=1); input moments refer to the incoming flat region.
    """
    if not (all(isfinite(x) for x in (number, radius, total_u, mass))
            and number > 0 and radius > 0 and total_u > 0 and mass >= 0):
        raise ValueError("positive finite number, rms radius, and total_u; nonnegative mass required")
    return number**2 * (mass**2+radius**-2) / (2*total_u)
