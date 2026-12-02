"""Static conformal-vacuum tail test on an Ellis optical throat (units a=1)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from compensated_smooth_source import invariants, required_stress

K = 1 / np.sqrt(3.)
END = np.pi / 2
CRITICAL_END = END / K


def time_lapse(theta, end=END):
    if not 0 < end < CRITICAL_END:
        raise ValueError("equal-end lapse must be positive on the whole optical interval")
    return np.cos(K*theta)/np.cos(K*end)


def threshold(theta, end=END):
    """Unscaled angular part of the left Jost solution with a=1."""
    return np.sin(K*(theta+end))/K


def optical_family(end):
    """For F_opt=1-2m/r-a²/r², θ_∞ encodes m/a=cot(θ_∞)."""
    time_lapse(0.,end)
    m = 0. if end == END else 1 / np.tan(end)
    b = K*np.tan(K*end)
    return dict(theta_inf=end, optical_mass_over_a=m, lapse_tail_over_a=b,
                ADM_over_a=m+b, Komar_over_a=-b, mass_gap_over_a=m+2*b,
                left_zero_solution_slope=np.sin(2*K*end)/K)


def ellis(theta, fast_tail=False):
    s1 = np.sin(theta)
    inv = np.cos(theta)
    s = 1/inv
    if fast_tail:
        # Cancels the leading trace at x^-4, not the tensor.
        n = np.exp(-inv**2/6)
        w = s1*inv**3/3
        wx = (inv**6-3*s1*s1*inv**4)/3
    else:
        n = time_lapse(theta)
        t = np.tan(K*theta)
        w = -K*t*inv**2
        wx = -K*K*(1+t*t)*inv**4+2*K*t*s1*inv**3
    r = n*s
    ry = s1+s*w
    a = wx/n**2
    b = w*ry/(n*r)
    c = -(inv**3+s1*w+s*wx)/(n*r)
    d = (1-ry*ry)/r**2
    return n,r,(a,b,c,d)


def first_order(n=96):
    z,w = np.polynomial.legendre.leggauss(n)
    theta, weight = END*(z+1)/2, END*w/2
    n0,_,q=ellis(theta)
    _,wc,ec=invariants(q)
    force=n0**3*(1.5*wc-.5*ec)/(2160*np.pi*np.cos(theta)**4)
    n1_end=float(weight @ (n0*force))
    n1_center=-float(weight @ (np.sin(K*(END-theta))*force))/(K*np.cos(K*END))
    b=float(K*np.tan(K*END))
    return dict(nodes=n,lapse_center_derivative_per_chi=n1_center,
                lapse_tail_derivative_per_chi=-n1_end,formal_linear_zero_chi=b/n1_end)


def optical_tail(m, species_length2):
    """Coefficients of s^-1, s^-2, s^-3 for an order-reduced vacuum end."""
    if species_length2 < 0:
        raise ValueError("species length squared must be nonnegative")
    return -4*m, -3*m*m, -6*m**3-species_length2*m/(5*np.pi)

def run():
    radii=(10.,30.,100.,1000.,10000.)
    rows=[]
    fast=[]
    for x in radii:
        n,r,q=ellis(np.arctan(x))
        rho,pr,pt=required_stress(q)
        rows.append(dict(x_over_a=x,areal_over_a=float(r),
                         r3_rho=float(r**3*rho),r3_radial=float(r**3*pr),
                         r3_tangential=float(r**3*pt)))
        n,r,q=ellis(np.arctan(x),fast_tail=True)
        rho,pr,pt=required_stress(q)
        fast.append(dict(x_over_a=x,r4_trace=float(r**4*(-rho+pr+2*pt)),
                         r4_rho=float(r**4*rho),r4_radial=float(r**4*pr),
                         r4_tangential=float(r**4*pt)))
    return dict(exact_Ellis=optical_family(END),
                mass_deformed_optics=[optical_family(z) for z in (.2,1.,END,2.,2.4,2.7)],
                scalar_flat_curvature_tail=rows,fast_tail_control=fast,
                trace_order_reduction=[first_order(n) for n in (32,64,128)],
                optical_end_control=dict(M=1., species_length2=.25,
                                         coefficients=optical_tail(1.,.25)))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_bytes(data.encode("utf-8"))
    else:
        print(data,end="")
