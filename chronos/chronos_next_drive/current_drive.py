"""Force-balanced dipole, finite-cut exterior response, and a synchronized clock control.

Magnetic extremal RN benchmark: G=c=|Q|=M_inner=1.
"""
from math import acos, isfinite, log, pi, sin, sqrt


def arm(r):
    """(f, V_plus, regular u, decaying v, their r-log derivatives)."""
    if not isfinite(r) or r <= 1:
        raise ValueError("a finite exterior radius r>1 is required")
    x = r - 1
    q = 3*r - 2
    p = 30*x*x + 15*x + 2
    f = (x/r)**2
    V = 2*(9*x**4+36*x**3+36*x*x+16*x+3)/(r**4*q*q)
    return f, V, r*x*x/q, r*p/(30*x**3*q), 1/r+2/x-3/q, 1/r+(60*x+15)/p-3/x-3/q


def terminal_trace(r, load, moment):
    """Static W at the inner cut and the exact Robin threshold, proper-normal units."""
    if not all(map(isfinite,(load,moment))):
        raise ValueError("finite load and source moment required")
    f, _, _, v, _, dv = arm(r)
    nf = sqrt(f)
    critical = nf*dv
    if load <= critical:
        raise ValueError("zero or negative static stiffness")
    return moment/(nf*v*(critical-load)), critical


def stress_weight(r):
    """Exact Green moment weight after eliminating the compact tangential stress."""
    if not isfinite(r) or r <= 1:
        raise ValueError("a finite exterior radius r>1 is required")
    return r**3*(25*r-17)/(60*(r-1)**4)


def tortoise(r):
    """Normalized ERN tortoise, with a constant fixed by this formula."""
    if not isfinite(r) or r <= 1:
        raise ValueError("a finite exterior radius r>1 is required")
    x = r-1
    return x+2*log(x)-1/x


def synchronized_control(f_tip, lapse_a, lapse_b, n0):
    """Supported BR–RN reference at r=|Q|=1; both clock pullbacks equal t."""
    if not all(map(isfinite,(f_tip,lapse_a,lapse_b,n0))) or not (
        0<f_tip<1 and 0<n0<min(lapse_a,lapse_b)
    ):
        raise ValueError("timelike RN cuts and global BR lapse are required")
    half_angles = [acos(n0/lapse) for lapse in (lapse_a,lapse_b)]
    one_way = sum(half_angles)/n0
    sigma = -sqrt(f_tip)/(4*pi)
    pressures = [(sqrt(f_tip)/2-sin(a))/(8*pi) for a in half_angles]
    return dict(half_angles=half_angles, one_way_t=one_way,
                same_clock_echo_at_a=2*lapse_a*one_way,
                surface_density=sigma, surface_pressures=pressures)
