"""Vacuum polarization and causal aperture of finite annular pp-wave hollows."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_precursor_gate import rk4
from fkz_finite_core import quad, step
from ori_ltb import quadrature
from shell_front import bisect
from smooth_null_overlap import NORM, bump


def lens(kappa, steps):
    if not 0 < kappa <= .5 or not isinstance(steps, int) or steps < 64:
        raise ValueError("require 0 < kappa <= .5 and at least 64 RK4 steps")

    def rhs(u, state):
        a, ap, b, bp = state
        h = kappa*bump(u)/NORM
        return np.array([ap, h*a, bp, -h*b])

    data = [np.array([1., 0., 1., 0.])]
    for i in range(steps):
        data.append(rk4(rhs,i/steps,data[-1],1/steps))
    a1,ap1,b1,bp1 = data[-1]
    if min(a1,b1,ap1,-bp1) <= 0:
        raise ArithmeticError("unexpected lens before the individual focus")

    def at(u):
        if u >= 1:
            return a1+ap1*(u-1),ap1,b1+bp1*(u-1),bp1
        i = int(u*steps)
        return rk4(rhs,i/steps,data[i],u-i/steps)

    return at, float(1-b1/bp1)


def spectral(s, at, u_limit):
    """Abel density in x=1-ab, integrated in incident null coordinate instead."""
    if not 0. < s < 1.:
        raise ValueError("Abel density requires 0 < s < 1")
    u = bisect(lambda w: 1-s-at(w)[0]*at(w)[2],0.,u_limit)
    a,ap,b,bp = at(u)

    def regular(t):
        r,pr,q,qr = at(u*(1-t*t))
        # Difference of products near the Abel endpoint; avoid subtracting 1-ab.
        gap = (r-a)*q+a*(q-b)
        return 2*u*t*(pr/r-qr/q)/math.sqrt(gap)

    cuts = (math.sqrt(1-1/u),) if u > 1 else ()
    return math.sqrt(1-s)*quad(regular,0.,1.,cuts)/math.pi


def kasner(k):
    d = k*k+3
    return ((k*k-1)/d,2*(1-k)/d,2*(1+k)/d)


def quadrupole_check(kappa=.4, epsilon=.6):
    """Numerically verify the 2D Poisson potential of positive annular matter."""
    s,w = quadrature(48)
    r = 2+.8*s
    w = w*np.array([bump(t) for t in s])/NORM
    theta = 2*math.pi*np.arange(384)/384
    density = 1+epsilon*np.cos(2*theta)
    mass = w@r**-2
    S = 2*kappa/(epsilon*mass)
    sources = r[:,None]*np.exp(1j*theta)
    points = (1.+.4j,-.7+1.3j,0.+1.8j)
    errors = []
    for z in points:
        potential = -2*S*(w@np.mean(density*np.log(np.abs(1-z/sources)),axis=1))
        errors.append(abs(potential-kappa*(z.real*z.real-z.imag*z.imag)))
    return dict(kappa=kappa,epsilon=epsilon,minimum_angular_density=1-abs(epsilon),
                inner_radius=2.,outer_radius=2.8,S_for_lens=S,
                max_absolute_poisson_error=max(errors),
                radii_are_normalization_test_not_nonlinear_causal_aperture=True)


def pulse_check(kappa=.4, steps=1024):
    at, end = lens(kappa,steps)
    sample = [spectral(s,at,end) for s in (.25,.5,.75)]
    rows = []
    for sign in (1,-1):
        k = sample[1]*(1+sign)
        exponents = kasner(k)
        rows.append(dict(polarity="ALIGNED" if sign==1 else "OPPOSITE",
                         k=k,kasner_exponents=exponents,
                         scaled_kretschmann=-16*math.prod(exponents),
                         optical_integrability_margin=min((k-1)**2,(k+1)**2)/4))
    u_half = bisect(lambda w: .5-at(w)[0]*at(w)[2],0.,end)
    return dict(kappa=kappa,spectral_samples=sample,incident_focus_coordinate=u_half,
                both_pulses_off_at_central_focus=u_half>1,polarity_cases=rows)


def optical_power_integral(F, F0, delta):
    """Integral of calibrated aperture power F^(-1+delta), before the smooth factor."""
    if F == 0:
        return F0**delta/delta if delta else None
    log_ratio = math.log(F/F0)
    return F0**delta*(-math.expm1(delta*log_ratio))/delta if delta else -log_ratio


def plateau_measure(steps, nodes):
    """Quadrature for the difference from the constant 1/2 Abel density."""
    at, end = lens(.4,steps)
    start, stop = .30,.42
    pts, weights = quadrature(nodes)
    s = np.concatenate([start*pts,start+(stop-start)*pts])
    w = np.concatenate([start*weights,(stop-start)*weights])
    g = np.array([(1-step((r-start)/(stop-start))[0])*(spectral(r,at,end)-.5) for r in s])
    return s,w*g


def plateau_check(steps=1024, nodes=64):
    """Splice the incoming Abel densities smoothly to 1/2; only sample away from splice."""
    stop = .42
    s,measure = plateau_measure(steps,nodes)

    def reduced(F,z):
        x,y = ((1-F+z)/2,(1-F-z)/2)
        if min(x,y) <= stop:
            raise ValueError("evaluate in the open constant-density strip only")
        return math.fsum(math.log(math.sqrt(q)+math.sqrt(q+F))
                         + float(measure@((q-s)*(q+F-s))**(-.5)) for q in (x,y))

    def normalized_tide(x):
        p = 1-x
        seed = 1/(2*math.sqrt(x)*p)
        weighted = measure/np.sqrt(1-s)
        vx = seed-.5*float(weighted@(x-s)**(-1.5))
        vxx = seed*(1/p-.5/x)+.75*float(weighted@(x-s)**(-2.5))
        ax = .5*(vx-1/p)
        return ax*ax+.5*(vxx-1/p**2)+.5*(p*vx*vx-1/p)*ax

    zero = reduced(0.,0.)
    # Divide transverse aperture by sqrt(lambda_horizon*exp(W_horizon)).
    return dict(abel_plateau_start=stop,open_focus_strip_abs_z_below=1-2*stop,
                exact_k_on_strip=1,
                normalized_incoming_tide_at_x=[dict(x=x,h_over_W_squared=normalized_tide(x))
                                               for x in (.48,.5,.6,.75,.9)],
                even_remainder_samples=[dict(F=F,W=reduced(F,0.),
                                             W_minus_W0_over_F_squared=(reduced(F,0.)-zero)/F**2)
                                        for F in (.01,.005,.0025)],
                normalized_aperture_lower_bounds=[dict(F=F,dY_lower=optical_power_integral(F,.01,0.))
                                                  for F in (1e-4,1e-6,1e-8)],
                detuned_aperture_power=[dict(detuning=d,delta=d*d/4,
                    truncated_integral=optical_power_integral(1e-8,.01,d*d/4),
                    full_integral=optical_power_integral(0.,.01,d*d/4))
                    for d in (.2,.1,.05)],
                finite_hollow_certificate_at_regular_limit=False)


def report():
    return dict(annulus_poisson_normalization=quadrupole_check(),
                fixed_sign=pulse_check(),engineered_plane=plateau_check(),
                finite_annular_source_stress_overlap="NOT_EVOLVED",
                noncompact_plane_extension_only=True,physical_earlier_bit="NOT_DEMONSTRATED")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    data=report()
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    signs=data["fixed_sign"]["polarity_cases"]
    plate=data["engineered_plane"]
    print(f"Vacuum hollow: aligned k={signs[0]['k']:.9f}; opposite k={signs[1]['k']:.9f}; "
          f"engineered k={plate['exact_k_on_strip']} on |z|<{plate['open_focus_strip_abs_z_below']:.2f}; "
          f"normalized aperture at F=1e-8 >= {plate['normalized_aperture_lower_bounds'][-1]['dY_lower']:.9f}; "
          "finite-hollow regular horizon NOT_CERTIFIED")
