"""Radial Einstein-source checks on physically specified spherical cuts."""
import math


def opening_support(entry_slope,exit_slope,clock_rate):
    """-4πG ∫ R T_kk dλ, with entry affine energy one and g'=dτ_exit/dτ_entry."""
    if not all(map(math.isfinite,(entry_slope,exit_slope,clock_rate))) or clock_rate<=0:
        raise ValueError('require finite slopes and an increasing clock map')
    return exit_slope/clock_rate-entry_slope


def radial_nec_margin(A,B,radius,vacuum_sum,vacuum_j,G=1.):
    """Nonnegative iff the residual source meets both radial null projections."""
    if not all(map(math.isfinite,(A,B,radius,vacuum_sum,vacuum_j,G))) or min(radius,G)<=0:
        raise ValueError('require finite Hessian projections and positive radius and G')
    factor=4*math.pi*G*radius
    return -A-factor*vacuum_sum-2*abs(B+factor*vacuum_j)
