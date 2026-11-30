"""Radial front comparator: an ordinary neutral Israel dust shell in equal-charge RN."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np


def lapse(m, q, r):
    return 1 - 2*m/r + (q/r)**2


def bisect(fn, lo, hi):
    flo, fhi = fn(lo), fn(hi)
    if flo == 0:
        return lo
    if fhi == 0:
        return hi
    if flo*fhi >= 0:
        raise ValueError("front or shell leaves the prescribed radial domain")
    for _ in range(54):
        mid = (lo+hi)/2
        if fn(mid)*flo > 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def dust_echo(m, q, dm, mu, a, cross, b, direction, n=48):
    """B emits inward to an instantaneous relay at a; B is the only timed clock."""
    if not (m >= abs(q) and dm > 0 and 0 < mu <= dm
            and m+dm+math.sqrt((m+dm)**2-q*q) < a < cross < b
            and direction in (-1, 1)):
        raise ValueError("require ordered radii above both horizons and ordinary monotone dust")
    p = m + dm
    x, w = np.polynomial.legendre.leggauss(n)

    def integrate(fn, lo, hi):
        half = (hi-lo)/2
        return float(half*np.dot(w, fn((lo+hi)/2+half*x)))

    def optical(mass, lo, hi):
        return integrate(lambda r: 1/lapse(mass,q,r),lo,hi)

    def clock(mass, radius):
        def integrand(r):
            v2 = (dm/mu+mu/(2*r))**2-lapse(m,q,r)
            f = lapse(mass,q,r)
            return np.sqrt(1+f/v2)/(direction*f)
        return integrate(integrand,cross,radius)

    first_to_a = optical(m,a,cross)
    pick = (a,cross) if direction < 0 else (cross,b)
    r2 = bisect(lambda r: clock(m,r)-first_to_a-optical(m,a,r),*pick)
    emission = -optical(p,cross,b)
    reception = clock(p,r2)+optical(p,r2,b)
    domain = sorted([clock(p,a),clock(p,b)])
    if not domain[0] < emission < reception < domain[1]:
        raise ValueError("observer or relay is crossed by the shell during the echo")
    outer_max = bisect(lambda r: clock(p,r)-(emission if direction<0 else reception),a,b)
    b_light, b_heavy = math.sqrt(lapse(m,q,b)),math.sqrt(lapse(p,q,b))
    light = 2*b_light*optical(m,a,b)
    heavy = 2*b_heavy*optical(p,a,b)
    shell = b_heavy*(reception-emission)
    lower_slack = 2*(b_heavy*optical(p,outer_max,b)-b_light*optical(m,outer_max,b))
    return {
        "direction": "expanding" if direction>0 else "collapsing",
        "outgoing_cross_radius": r2, "maximum_shell_radius_during_echo": outer_max,
        "junction_front_residual": clock(m,r2)-first_to_a-optical(m,a,r2),
        "infinity_elapsed_shell": reception-emission,
        "station_proper_light_RN": light, "station_proper_shell": shell,
        "station_proper_heavy_RN": heavy, "shell_minus_light_proper": shell-light,
        "strict_lower_delay_bound": lower_slack,
    }


def weak_harmonic(m,q,dm,r,a,b,eta,omega,inner_optical):
    """First-order exterior echo kernel at the prior drive's static mass and frequency."""
    fm, fp = lapse(m,q,r),lapse(m+dm,q,r)
    alpha = math.sqrt(fp/fm)
    endpoint = -2*dm/(r*fm*fp*(1+alpha))
    kappa = dm*(1-(q/r)**2)/(r*r*fm*fp)
    half = inner_optical/alpha
    z = omega*half
    sinc = math.sin(z)/z if z else 1
    proper = math.sqrt(lapse(m+dm,q,b))
    amplitude = abs(2*eta*r*proper*(endpoint*math.cos(z)-kappa*half*sinc))
    phase = eta*r*kappa/omega if omega else None
    return {"station_proper_echo_amplitude": amplitude, "coordinate_clock_phase_amplitude": phase,
            "frequency_times_half_inner_echo": z, "amplitude_over_2r_B": amplitude/(2*b)}


def inside_clock_control(r, rs, a=.99, b=10):
    """Static two-radius comparator at fixed ADM mass, with the timing clock inside."""
    f = 1-rs/r
    ext = b-r+rs*math.log1p((b-r)/(r-rs))
    t = 2*((r-a)/math.sqrt(f)+ext)
    return {"shell_radius": r, "infinity_elapsed": t, "station_proper_elapsed": math.sqrt(f)*t}


def run():
    args=(1,1,.2,.2,50,100,160)
    echo=[dust_echo(*args,direction,n=64) for direction in (-1,1)]
    coarse=[dust_echo(*args,direction,n=24) for direction in (-1,1)]
    residual=max(abs(x["station_proper_shell"]-y["station_proper_shell"])
                 for x,y in zip(echo,coarse))
    # Extremal inner RN primitive, from r_A=100 to the moving trajectory's baseline R=1e10.
    a,r=100,1e10
    inner=r-a+2*math.log((r-1)/(a-1))+1/(a-1)-1/(r-1)
    return {
        "scope":"Einstein-Maxwell electrovac joined to an ordinary spherical dust shell; fixed instantaneous relay, not a wormhole",
        "dynamic_inputs":{"m_minus":1,"Q":1,"delta_m":.2,"rest_mass":.2,"relay_r":50,
                          "first_crossing_r":100,"station_r":160,"units":"G=c=1, mass length"},
        "dynamic":echo, "max_24_64_node_echo_disagreement":residual,
        "weak_harmonic":{"inner_clock_r":a,"R":r,"r_B":1e12,"eta":.01,"omega":1.0025e-15,
                         **weak_harmonic(1,1,.01,r,a,1e12,.01,1.0025e-15,inner)},
        "inside_clock_fixed_adm_control":{"schwarzschild_radius":.2,"clock_r":.99,"relay_r":10,
                                          "reference":inside_clock_control(2,.2),
                                          "test":inside_clock_control(1,.2)},
    }


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    out=p.parse_args().output
    report=json.dumps(run(),indent=2)+"\n"
    if out:
        out.write_text(report,encoding="utf-8",newline="\n")
    print(report,end="")
