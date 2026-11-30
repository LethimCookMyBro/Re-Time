"""Matched FKZ cap, local Maxwell benchmark, and separate prescribed loop."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from ori_ltb import quadrature
from shell_front import bisect

C = 299_792_458
G = 6.67430e-11
HBAR = 1.054571817e-34
UNIT = C**4 / (8 * math.pi * G)
NODES, WEIGHTS = quadrature(96)


def quad(fn, lo, hi, breaks=()):
    edges = (lo, *breaks, hi)
    return sum((b-a)*math.fsum(w*fn(a+(b-a)*x) for x,w in zip(NODES, WEIGHTS))
               for a,b in zip(edges, edges[1:]))


def step(t):
    """Smooth step and its first two derivatives."""
    if t <= 0:
        return 0., 0., 0.
    if t >= 1:
        return 1., 0., 0.
    logit = 1/(1-t) - 1/t
    # The value and both derivatives are below double precision at these tails.
    if abs(logit) > 745:
        return float(logit > 0), 0., 0.
    z = math.exp(-abs(logit))
    s = (1 if logit >= 0 else z)/(1+z)
    w = z/(1+z)**2
    l1, l2 = (1-t)**-2+t**-2, 2*((1-t)**-3-t**-3)
    return s, w*l1, w*(l2+(1-2*s)*l1*l1)


def shape(x):
    return step(5*(x-.2))[0]*step(5*(.8-x))[0]


def cap(a, b, n=1000):
    """a: ring radius; b: proper radial extent, not exterior collar R."""
    if not 0 < b < a < math.inf or not isinstance(n, int) or n < 100:
        raise ValueError("require 0 < b < a, n >= 100")
    h = 1/n
    samples = [shape(i*h/2) for i in range(2*n+1)]

    def profile(k):
        u, v = 0., 1.
        y = [(u, v)]
        for i in range(n):
            p, q, r = (k*k*z for z in samples[2*i:2*i+3])
            a1, b1 = v, p*u
            a2, b2 = v+h*b1/2, q*(u+h*a1/2)
            a3, b3 = v+h*b2/2, q*(u+h*a2/2)
            a4, b4 = v+h*b3, r*(u+h*a3)
            u += h*(a1+2*a2+2*a3+a4)/6
            v += h*(b1+2*b2+2*b3+b4)/6
            y.append((u, v))
        return y

    k = bisect(lambda k: profile(k)[-1][1]-2, 0, 5)
    y = profile(k)

    def sol(x):
        i = min(int(n*x), n-1)
        t = n*x-i
        u0, v0 = y[i]
        u1, v1 = y[i+1]
        A = 3*(u1-u0)-h*(2*v0+v1)
        B = 2*(u0-u1)+h*(v0+v1)
        return u0+t*(h*v0+t*(A+t*B)), v0+t*(2*A+3*t*B)/h

    def geometry(x, theta):
        if not 0 <= x <= 1:
            raise ValueError("outside cap")
        u, ux = sol(x)
        if x <= .2:
            return b*x, a, 0., np.zeros((2, 2))
        uxx = k*k*shape(x)*u
        s, s1, s2 = step(5*(x-.7))
        p, p1, p2 = u*s/2, (ux*s+5*u*s1)/2, (uxx*s+10*ux*s1+25*u*s2)/2
        f, ct, st = b*u, math.cos(2*theta), math.sin(2*theta)
        B = a+b*p*ct
        Q11 = p2*ct/b/B
        Q12 = (-2*p1+2*ux*b*p/f)*st/(f*B)
        Q22 = (-4*b*p/f**2+ux*p1/f)*ct/B
        return f, B, -k*k*shape(x)/b**2, np.array(((Q11, Q12), (Q12, Q22)))

    return k, sol, geometry


def maxwell_cap():
    """Finite retarded flux in the unshifted, globally hyperbolic seed; c=mu0=a=1."""
    source_radius, d_a, detector_r, source_duration = 1/32, 1/8, 1/4, 1/32
    angle = math.pi/6

    def bump(x):
        return math.exp(1-1/(1-x*x)) if abs(x) < 1 else 0.

    def bump_x(x):
        return -2*x*bump(x)/(1-x*x)**2 if abs(x) < 1 else 0.

    E0 = (4*math.pi/3)*source_radius*quad(lambda x: x*x*bump_x(x)**2, 0, 1)
    radial_flux = source_radius/2*quad(lambda x: (bump(x)+x*bump_x(x))**2, 0, 1)
    ct = math.cos(angle)
    cap_flux = math.pi*(4-3*ct-ct**3)/3*radial_flux
    return {"E0": E0, "cap_flux": cap_flux, "fraction": cap_flux/E0,
            "fraction_exact": (32-15*math.sqrt(3))/64,
            "axial_E_y_bit1": -1/(2*detector_r), "axial_E_y_bit0": 0.,
            "cone_radial_bound_over_a": detector_r*math.sin(angle)+detector_r+source_radius+source_duration,
            "source_clear_of_mouth_at_t0": source_radius+2*source_duration < d_a,
            "cap_wholly_on_B": detector_r*ct > d_a, "arrival_window_a_over_c": [detector_r-source_radius, detector_r+source_radius]}


def prescribed_loop(period, length, send, pace=1.25):
    """Returns clock length c*tau on a fixed guided curve, not a Green function."""
    if not all(math.isfinite(x) for x in (period, length, send, pace)) or not (length > 0 and pace >= 1):
        raise ValueError("require finite inputs, length > 0 and pace >= 1")
    J = quad(lambda x: math.exp(-period*step(2*(x-.25))[0]), 0, 1, (.25, .75))*length
    threshold = pace*J/math.expm1(-period) if period < 0 else None
    receive = math.exp(period)*(send+pace*J)
    return {"period": period, "path_m": length, "send_ct_m": send, "receive_ct_m": receive,
            "interval_s": (receive-send)/C, "threshold_ct_m": threshold, "pace": pace}


def qei_gate(k, b, beta=.09, reference_coefficient=1):
    """Conditional necessary free-scalar count; reference bound is an input, not a result."""
    if not (k > 0 and b > 0 and 0 < beta < .1 and 0 <= reference_coefficient < math.inf):
        raise ValueError("sampling must stay strictly inside plateau and reference bound must be nonnegative")
    norm = quad(lambda u: (1-u*u)**6, -1, 1)
    ratio = quad(lambda u: (-6+36*u*u-30*u**4)**2, -1, 1)/norm
    curvature = k/b
    required = UNIT*curvature**2
    cost = HBAR*C*ratio/(16*math.pi**2*(beta*b)**4)
    ref = reference_coefficient*HBAR*C*curvature**4
    return {"sample_half_seconds": beta*b/C, "sample_ratio_dimensionless": ratio,
            "reference_coefficient_assumed": reference_coefficient, "difference_cost_upper_J_m3": cost,
            "required_negative_magnitude_J_m3": required, "conditional_min_species": required/(cost+ref),
            "single_species_reference_must_be_at_most_J_m3": cost-required}


def run(a=1., b=.01):
    k, sol, geom = cap(a, b)
    # Use angular mean B=a and vanishing mean of laplacian B, before quadrature.
    mean_energy = -4*math.pi**2*UNIT*a*quad(lambda x: k*k*shape(x)*sol(x)[0], 0, 1, (.2, .4, .6, .8))
    ray_anec = -2*UNIT*k*k/b*quad(shape, 0, 1, (.2, .4, .6, .8))
    exterior_R = geom(1, 0)[0]/2
    q = math.sqrt(1-(exterior_R/a)**2)
    area = 2*math.pi*b*quad(lambda x: sol(x)[0]*b, 0, 1, (.2, .4, .6, .8))
    deficit = 2*math.pi-4*math.pi*(1/q-1)
    tx = maxwell_cap()
    tx["cone_clear_of_core"] = tx["cone_radial_bound_over_a"] < 1-exterior_R/a
    R_outer = geom(.97, .21)
    return {
        "status": "mathematical geometry and independent forward test-field; no physical source or earlier bit",
        "ring_radius_m": a, "cap_proper_radius_m": b, "collar_coordinate_m": exterior_R,
        "k_dimensionless": k, "collar_slope": sol(1)[1],
        "collar_max_abs_Ricci_scale_m2_inv": max(abs(R_outer[2]), float(np.abs(R_outer[3]).max())),
        "negative_proper_energy_J": mean_energy, "negative_proper_energy_exact_J": -4*math.pi**2*UNIT*a,
        "full_NEC_excluded_for_every_ultrastatic_matched_disk": True,
        "full_WEC_excluded_for_every_static_matched_disk_with_constant_collar_lapse": True,
        "WEC_disk_upper_over_unit": -deficit,
        "ultrastatic_NEC_disk_upper_over_unit": 2*math.pi*(1/q-2),
        "nonnegative_density_initial_data_same_spatial_disk": {
            "disk_area_m2": area, "maximal_slice_excluded": deficit > 0,
            "necessary_sup_abs_trace_extrinsic_per_m": math.sqrt(max(0., 3*deficit/area))},
        "two_end_radial_ANEC_J_m2": ray_anec, "seed_qei": qei_gate(k, b),
        "unshifted_maxwell_cap": tx, "prescribed_guide": prescribed_loop(-.1, 100, 1300),
        "zero_period_control": prescribed_loop(0, 100, 1300)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    data = run()
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(f"FKZ cap E = {data['negative_proper_energy_J']:.6e} J; local Maxwell cap fraction = "
          f"{data['unshifted_maxwell_cap']['fraction']:.9f}; earlier independently selectable bit = NOT_DEMONSTRATED")
