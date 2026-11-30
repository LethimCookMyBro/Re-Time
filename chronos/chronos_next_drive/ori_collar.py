"""Bounds for an Ori core joined in Gaussian polar tubes to an open-FLRW collar."""
from __future__ import annotations

import math


def tube_gate(kappa_u, offset_ratio):
    """Dimensionless open-collar bounds; offset_ratio=ell/u>1 for an embedded tube."""
    if not (0<kappa_u<150 and 1<offset_ratio and kappa_u*(1+offset_ratio)<350):
        raise ValueError("need a nondegenerate open collar and a disjoint tube/axis")
    d=kappa_u*(1+offset_ratio)
    alpha_min=1/math.cosh(2*kappa_u)**2
    alpha_max=1/math.cosh(d)**2
    return {"kappa_u":kappa_u,"offset_to_tube_radius":offset_ratio,
            "density_fraction_strictly_above_for_matching":alpha_min,
            "density_fraction_strictly_below_for_untrapped_round_sphere":alpha_max,
            "enclosing_compactness_strictly_above":(math.sinh(d)/math.sinh(2*kappa_u))**2}


def exact_flight_budget(alpha, chi_in, chi_out):
    """Conformal light-cone headroom if the whole annulus were homogeneous open dust.

    A round outer dust surface is matched directly to Schwarzschild. This is a
    stand-alone timing control; it does not supply an Ori gluing.
    """
    if not 0<alpha<1 or not 0<=chi_in<chi_out:
        raise ValueError("need a contracting open dust annulus")
    until_horizon=2*(math.acosh(1/math.sqrt(alpha))-chi_out)
    return {"available_conformal_time_to_outer_horizon":until_horizon,
            "one_way_conformal_flight_time":chi_out-chi_in,
            "initial_signal_headroom":until_horizon-(chi_out-chi_in)}


def leaf_budget(H,p,variance,mean_shear_sq,mean_scalar):
    """Exact Gaussian-torus area rate identity, where shear is trace-free II."""
    if H<=0 or variance<0 or mean_shear_sq<0:
        raise ValueError("use positive collapse H and nonnegative moment squares")
    return -.75*(p*p-4*H*H)+variance/4-mean_shear_sq/2-(mean_scalar+6*H*H)/2


def dec_expansion_rate_upper(a,b,k_n,k1,k2):
    """Upper bound on (area-averaged outgoing expansion)' from the DEC."""
    x,y=a-k1,b-k2
    return -(k_n+k1+k2)*(x+y)-(x*x+y*y+x*y)


def run():
    return {"circular_tube_gates":[tube_gate(x,d) for x,d in ((.5,1.25),(1,1.25),(2,1.25),(1,1.01))],
            "standalone_open_annulus_timing_control":[exact_flight_budget(a,.5,1.5) for a in (.01,.1,.2)],
            "scope":"positive-dust CMC matching screen and exact independent FLRW control; not 4D escape"}

