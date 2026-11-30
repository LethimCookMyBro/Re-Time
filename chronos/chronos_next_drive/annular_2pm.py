"""Retarded 2PM transverse curvature of the matched positive null-dust annuli."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from edge_causal_gate import ANNULUS, annular_coefficients
from ori_ltb import quadrature
from smooth_null_overlap import NORM


WIDTH,R,ETA,KAPPA = ANNULUS


def bump_array(s):
    x = np.clip(s,1e-5,1-1e-5)
    return np.where((s>0)&(s<1),np.exp(-1/(x*(1-x))),0.)


def pulse(u):
    return bump_array(u)/NORM


def profile(n=48):
    """Radial Green moments of the shared annular density, evaluated by quadrature."""
    _,_,_,m2,m0,_ = annular_coefficients()
    p,w = quadrature(n)

    def data(r):
        s = np.clip((r-R)/WIDTH,1e-5,1-1e-5)
        sigma = bump_array((r-R)/WIDTH)
        d = 1/(s*(1-s))
        dp = (2*s-1)*d*d
        ddp = 2*d*d+2*(2*s-1)**2*d**3
        g1 = -2*dp*sigma**2/WIDTH
        g2 = (4*dp*dp-2*ddp)*sigma**2/WIDTH**2
        rc = np.maximum(r,R)
        lo = np.clip(r-R,0,WIDTH)[...,None]
        a = R+lo*p
        b = R+lo+(WIDTH-lo)*p
        left = lo*bump_array((a-R)/WIDTH)
        right = (WIDTH-lo)*bump_array((b-R)/WIDTH)
        mass1 = (left*a)@w
        mass3 = (left*a**3)@w
        outer2 = (right/b)@w
        p1 = -16*math.pi*m0*mass1/rc
        p2 = -16*math.pi*m0*sigma-p1/rc
        q = 4*math.pi*m2*(mass3/rc**2+rc**2*outer2)
        q1 = 8*math.pi*m2*(-mass3/rc**3+rc*outer2)
        q2 = -q1/rc+4*q/rc**2-16*math.pi*m2*sigma
        spin2 = q2*(q1/rc-4*q/rc**2)-4*(q1/rc-q/rc**2)**2
        spin2 = np.where(r<R,-8*KAPPA*KAPPA,spin2)
        shell = p2*g1+p1*g2
        plus = 2*(p1+ETA*g1)*(p2+ETA*g2)/rc+spin2
        minus = 2*(p1-ETA*g1)*(p2-ETA*g2)/rc+spin2
        return plus,minus,4*ETA*shell/rc,shell

    return data


def null_cone(t,n,data):
    """At z=0, r=sqrt((t-u)(t-v)); d^3x'/r_ret maps to 1/2 du dv dtheta."""
    if t <= 0:
        return np.zeros(3)
    d = min(t,1.)
    pt,w = quadrature(n)
    uv = d*pt
    weight = d*w*pulse(uv)
    rr = np.sqrt((t-uv[:,None])*(t-uv))
    return np.array([.5*(weight@values@weight) for values in data(rr)[:3]])


def cylinder(n,data):
    """Independent quadrature in physical retarded distance for the paired difference."""
    p,w = quadrature(n)
    r = R+WIDTH*p[:,None]
    z = .5*p
    distance = np.hypot(r,z)
    kernel = 4*ETA*WIDTH*(w[:,None]*w)*data(r)[3]/distance

    def signal(t):
        return float(np.sum(kernel*pulse(t-distance-z)*pulse(t-distance+z)))

    span = 1-2*z
    q = z[:,None]+span[:,None]*p
    integral = span*((pulse(q-z[:,None])*pulse(q+z[:,None]))@w)
    impulse = float(np.sum(kernel*integral))
    first_moment = float(np.sum(kernel*integral*(distance+.5)))
    return signal,impulse,first_moment


def report(n=96):
    data = profile()
    signal,impulse,moment = cylinder(n,data)
    cases = []
    for t in (0.,.5,1.,1.5,2.,2.30,2.55,2.80,3.05,3.30,3.55,3.8,4.,6.):
        a,b,delta = map(float,null_cone(t,n,data))
        direct = signal(t)
        cases.append(dict(proper_clock_at_leading_order=t,
                          Rxyxy_plus_2pm=a,Rxyxy_minus_2pm=b,
                          delta_Rxyxy_2pm=delta,delta_Rxyxy_cylinder=direct,
                          delta_Ezz_2pm=-delta,
                          absolute_pair_subtraction_error=abs(a-b-delta)))
    return dict(approximation="SECOND_ORDER_POST_MINKOWSKIAN_ONLY",
                incoming_pulses="unit normalized C-infinity bump, matched annuli from edge causal gate",
                curvature_coefficient_multiplies_epsilon_squared=True,
                paired_causal_support_open_interval=[R,R+WIDTH+1],
                quadrature_nodes=n,rows=cases,
                longitudinal_jacobi_memory=dict(relative_velocity_plus_minus_2pm=impulse,
                     first_moment=moment,first_moment_minus_half_impulse=moment-.5*impulse,
                     relative_displacement_plus_minus_at_time_4_2pm=4*impulse-moment),
                fully_nonlinear_annular_evolution="NOT_COMPUTED",
                physical_earlier_bit="NOT_DEMONSTRATED")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    res = report()
    args.output.write_text(json.dumps(res,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    row = next(r for r in res["rows"] if r["proper_clock_at_leading_order"]==2.8)
    j = res["longitudinal_jacobi_memory"]["relative_velocity_plus_minus_2pm"]
    print(f"Annular 2PM: delta Ezz at t=2.8: {row['delta_Ezz_2pm']:+.9e}; "
          f"relative velocity memory={j:+.9e}; "
          "paired response zero outside (2,3.8); nonlinear horizon NOT_COMPUTED")
