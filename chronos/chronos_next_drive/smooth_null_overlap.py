"""Exact shear-free interaction of smooth incoming null-dust beam cores."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_precursor_gate import rk4
from fkz_finite_core import quad
from shell_front import bisect


def bump(s):
    return math.exp(-1/(s*(1-s))) if 0 < s < 1 else 0.


NORM = quad(bump, 0., 1.)


def incoming(kappa, steps):
    """Unit-width C-infinity pulse in a range with regular incoming lenses."""
    if not math.isfinite(kappa) or not 0 < kappa <= 1:
        raise ValueError("require 0 < kappa <= 1")
    if not isinstance(steps,int) or steps < 64:
        raise ValueError("at least 64 RK4 steps required")
    def rhs(s,y): return np.array([y[1],-kappa*bump(s)*y[0]/NORM])
    vals = [np.array([1.,0.])]
    for i in range(steps):
        vals.append(rk4(rhs,i/steps,vals[-1],1/steps))
    def evaluate(s):
        i = int(s*steps)
        return rk4(rhs,i/steps,vals[i],s-i/steps)
    return evaluate


def aperture_upper(a_low, a_high, beta_low):
    """Radius in Rosen coordinates bounding all causal predecessors on either characteristic."""
    h_high = 1+(a_high-1/math.sqrt(2))/beta_low
    return (2*a_high*a_high-1)**.25/beta_low + math.sqrt(h_high)/(a_low*a_low-.5)**.75


def preparation_cap(axis_cap, focus_upper):
    """Past cone radius bound on t_R=-1 in the flat and single-wave regions."""
    return axis_cap + math.sqrt(2*focus_upper*(2+focus_upper))+1


def echo(fraction, a1, beta):
    """Exact return via a comoving transverse mirror, emitted when the pulse ends."""
    if not math.isfinite(fraction) or fraction <= 0:
        raise ValueError("the mirror radius must be strictly positive")
    z1 = (2*a1*a1-1)**.25
    mirror_x = fraction*z1/(2*beta)
    if fraction >= 1:
        return dict(mirror_fraction=fraction, mirror_x=mirror_x,
                    status="NO_RETURN_BEFORE_FOCUS",
                    same_clock_elapsed=None, proper_time_left_at_return=None)
    z = z1*(1-fraction)
    elapsed = z1**3*fraction*(3-3*fraction+fraction*fraction)/(3*beta)
    recv = 1+(a1-math.sqrt((1+z**4)/2))/beta
    return dict(mirror_fraction=fraction, mirror_x=mirror_x, status="FORWARD_RETURN",
                receive_coordinate=recv, same_clock_elapsed=elapsed,
                proper_time_left_at_return=z**3/(3*beta))


def trapped_sphere(a1,beta,kappa):
    # Physical sphere of radius 7T on A=constant; use conservative initial-data bounds.
    A, multiple = 1e-4, 7
    Dmax = 4*multiple*A/3
    amin, amax = math.sqrt((1+A-Dmax)/2),math.sqrt((1+A+Dmax)/2)
    low, high = 1-kappa/2,1/(1+kappa/2)
    blow = kappa*low
    if amax >= low:
        return None
    assert Dmax**2 < 4*A
    hmax = 1+(high-amin)/blow
    coordinate_radius_upper = multiple*A**.25/(3*blow)
    aperture = (2*high*high-1)**.25/blow + math.sqrt(hmax)/(low*low+amin*amin-1)**.75
    prep = coordinate_radius_upper+aperture+math.sqrt(hmax*(2+hmax))/amin+1
    T = A**.75/(3*beta)
    return dict(area_factor=A, remaining_time=T, physical_radius=multiple*T,
                min_both_coordinates=1+(a1-amax)/beta, max_both_coordinates=1+(a1-amin)/beta,
                expansion_upper_times_remaining_time=-1/3+2/multiple,
                spacelike_preparation_radius_upper=prep,
                example_local_preparation_core_radius=math.ceil(prep+.01))


def benchmark(kappa, steps=1024):
    if not 0 < kappa < 2-math.sqrt(2):
        raise ValueError("require 0 < kappa < 2-sqrt(2) for the certified vacuum tail")
    sol = incoming(kappa,steps)
    a1, v1 = map(float,sol(1.))
    beta = -v1
    h = 1+(a1-1/math.sqrt(2))/beta
    z1 = (2*a1*a1-1)**.25
    vacuum_tau = z1**3/(3*beta)
    pulse_tau = quad(lambda s: (a := sol(s)[0])/(2*a*a-1)**.25,0.,1.)
    a_low, a_high = 1-kappa/2, 1/(1+kappa/2)
    assert a_low <= a1 <= a_high and beta >= kappa*a_low
    numerical_bound = aperture_upper(a1, a1, beta)
    certified_bound = aperture_upper(a_low, a_high, kappa*a_low)
    core_radius = math.ceil(certified_bound+.01)
    prep_cap = preparation_cap(certified_bound,1+(a_high-1/math.sqrt(2))/(kappa*a_low))
    return dict(kappa=kappa, a_at_pulse_end=a1, beta=beta,
                focusing_coordinate=h, proper_time_from_first_contact=pulse_tau+vacuum_tau,
                vacuum_proper_time=vacuum_tau, max_round_trip_mirror_coordinate=z1/(2*beta),
                kretschmann_at_vacuum_start=192*beta**4/z1**12,
                aperture_upper_using_numerics=numerical_bound,
                aperture_upper_from_analytic_bounds=certified_bound,
                example_flat_top_radius=core_radius,
                minimum_S_over_pulse_width_for_example_core=kappa*core_radius**2,
                local_preparation_bound_at_t_minus_one=prep_cap,
                example_local_preparation_core_radius=math.ceil(prep_cap+.01),
                compact_strict_trapped_sphere=trapped_sphere(a1,beta,kappa),
                mirror_scan=[echo(f,a1,beta) for f in (.25,.75,1.,1.1)],
                regular_region_past_return=False,
                terminal_surface="LOCAL_SCALAR_CURVATURE_SINGULARITY",
                global_event_horizon="NOT_COMPUTED",
                finite_annulus_collision="NOT_COMPUTED",
                physical_independent_bit="NOT_DEMONSTRATED")


def during_pulse(kappa=.85, steps=1024):
    if not 2*(math.sqrt(2)-1) < kappa <= 1:
        raise ValueError("choose kappa in the certified within-pulse focus range")
    sol = incoming(kappa,steps)
    c = 1/math.sqrt(2)
    h = bisect(lambda s: sol(s)[0]-c,0.,1.)
    beta_h = -float(sol(h)[1])
    cutoff = .81
    # On the late square, |a'| >= (1-cutoff)/s_cut > 1-cutoff by concavity.
    cap = (2*cutoff*cutoff-1)**.25/(1-cutoff)+(cutoff*cutoff-.5)**(-.75)

    def clock(x):
        # s=h-h*x^4 removes the endpoint singularity; integrate the difference
        # a(s)-a(h) via a' to avoid subtracting almost equal scale factors.
        d = h*x**4
        a, _ = sol(h-d)
        avg_slope = quad(lambda y: -sol(h-d*y)[1],0.,1.)
        return 4*h*x*x*a/(2*h*avg_slope*(a+c))**.25

    tau = quad(clock,0.,1.)
    source = kappa*bump(h)/NORM
    return dict(kappa=kappa, focusing_coordinate=h, proper_time_from_first_contact=tau,
                both_incident_profiles_nonzero_at_focus=bool(source>0),
                kappa_times_profile_at_focus=source,
                limit_kretschmann_times_area_cubed=192*beta_h**4,
                aperture_upper_from_analytic_bounds=cap, example_flat_top_radius=math.ceil(cap+.01),
                local_preparation_bound_at_t_minus_one=preparation_cap(cap,1.),
                example_local_preparation_core_radius=math.ceil(preparation_cap(cap,1.)+.01),
                regular_region_past_return=False,
                terminal_surface="LOCAL_SCALAR_CURVATURE_SINGULARITY")


def report():
    return {"length_unit":"incoming coordinate pulse width ell; proper times in ell/c",
            "vacuum_tail_cases":[benchmark(k) for k in (.4,.45)],
            "during_pulse_case":during_pulse()}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    out = report()
    args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    for r in out["vacuum_tail_cases"]:
        print(f"kappa={r['kappa']:.2f}: tau_focus={r['proper_time_from_first_contact']:.9f}; "
              f"mirror_cutoff={r['max_round_trip_mirror_coordinate']:.9f}; "
              f"aperture_bound={r['aperture_upper_from_analytic_bounds']:.6f}; "
              f"echo_at_75pct={r['mirror_scan'][1]['same_clock_elapsed']:.9f}; "
              "past_return=False in regular core")
    r = out["during_pulse_case"]
    print(f"kappa={r['kappa']:.2f}: focus_u={r['focusing_coordinate']:.9f}; "
          f"tau_focus={r['proper_time_from_first_contact']:.9f}; "
          f"aperture_bound={r['aperture_upper_from_analytic_bounds']:.6f}; "
          "both streams still on")
