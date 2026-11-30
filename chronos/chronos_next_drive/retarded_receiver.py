"""Finite proper-time echo for the spherical fixed-charge RN–Vaidya comparator."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fermion_forcing import quadrature
from shell_front import bisect, lapse


def interval(lo, hi, n):
    x, w = quadrature(n)
    half = (np.asarray(hi)-np.asarray(lo))/2
    return np.asarray(lo)[...,None]+half[...,None]*(1+x), half[...,None]*w


def echo_kernel(m, q, a, b, n):
    if not (m >= abs(q) and m > 0 and m+math.sqrt(m*m-q*q) < a < b):
        raise ValueError("relay and station must lie in the same exterior RN annulus")
    c = math.sqrt(lapse(m,q,b))
    r, dr = interval(a,b,n)
    f = lapse(m,q,r)
    def K(x):
        return 2*c/(x*lapse(m,q,x))-1/(b*c)
    lower, dl = interval(a,r,n)
    upper, du = interval(r,b,n)
    v = np.sum(2*dl/lapse(m,q,lower), axis=-1)
    W = np.sum(2*du*K(upper)/lapse(m,q,upper), axis=-1)
    dv = 2*dr/f
    p = 1-(q/r)**2
    K2 = c*(1-3*(q/r)**2+p*p/f)/(2*r**3)
    return v, K(r), W, K2, dv, float(np.sum(dv)), c


def bump(v, a, b):
    x = np.clip((np.asarray(v)-a)/(b-a),0.,1.)
    # shortcut: clip only where the exact exponential and its derivatives already underflow.
    w = np.maximum(x*(1-x),1e-3)
    s = 1-2*x
    h = np.exp(4-1/w)
    d = s/w**2
    return (b-a)*h, h*d, h*(d*d-2/w**2-2*s*s/w**3)/(b-a)


def budget_bound(K,W,dv,norm):
    """Minimum of the relaxed linear functional with integral z_prime^2 <= norm."""
    if norm == 0:
        return 0., None
    high = float(np.sqrt(np.dot(dv,K*K)/norm))
    def gap(lam):
        return float(np.dot(dv,(K/(W+lam))**2)-norm)
    lam = bisect(gap,0.,high*2) if gap(0.)>0 and gap(high*2)<0 else high
    return -.5*float(np.dot(dv,K*K/(W+lam))+lam*norm), lam


def exact_echo(m,q,a,b,scale,state_rate,n):
    """Solve in areal radius; (advanced label, cumulative square, station proper time)."""
    y = np.zeros(3)
    step = (b-a)/n
    def rhs(r, x):
        v, J, _ = x
        j = float(state_rate(v))
        dm = scale*(-j+.5*J)
        f, fb = lapse(m+dm,q,r), lapse(m+dm,q,b)
        if not (f>0 and fb>0):
            raise ValueError("ray or station left the untrapped Vaidya annulus")
        return (2/f)*np.array((1.,j*j,math.sqrt(fb)))
    for i in range(n):
        r = a+i*step
        k1 = rhs(r,y)
        k2 = rhs(r+step/2,y+step*k1/2)
        k3 = rhs(r+step/2,y+step*k2/2)
        k4 = rhs(r+step,y+step*k3)
        y += step/6*(k1+2*k2+2*k3+k4)
    return y


def smeared_probe(m,q,a,b,eps,spacing,n=512):
    """Explicit smooth launch ensemble, normalized 2D stress observable only."""
    v,K,W,_,weights,T,_ = echo_kernel(m,q,a,b,n)
    lo,hi = -2.,-.5
    e = lo+np.arange(round((hi-lo)/spacing)+1)*spacing
    rho,_,_ = bump(e,lo,hi)
    support = np.arange(math.ceil(T/spacing)+1)*spacing
    sharp = np.interp(support,np.r_[0.,v,T],np.r_[np.dot(weights,K),W,0.],right=0.)
    G = np.convolve(sharp,rho/np.sum(rho))
    s = lo+np.arange(len(G))*spacing
    h,h1,h2 = bump(s,.175*T,.75*T)
    p,pp = s+eps*h,1+eps*h1
    j = eps*h2/pp
    mean = (np.dot(np.diff(G),(j[:-1]+j[1:])/2)
            +.5*spacing*np.dot(G,j*j))/(24*math.pi)
    lower = -float(np.dot(np.diff(np.sqrt(G)),np.diff(np.sqrt(G))))/(12*math.pi*spacing)
    state_weight = np.interp(s,p,G*pp)

    def sigma(weight):
        pad = 1 << (4*len(weight)-1).bit_length()
        omega = 2*math.pi*np.fft.rfftfreq(pad,spacing)
        spectrum = spacing*np.fft.rfft(weight,n=pad)
        integral = np.trapezoid(omega**3*abs(spectrum)**2,omega)
        return math.sqrt(integral/(48*math.pi**2))
    noise = sigma(state_weight)
    return {"step":spacing,"launch_window":[lo,hi],"mean_over_G_c":float(mean),
            "line_QEI_lower_over_G_c":lower,"vacuum_induced_sd_over_G_sqrt_c":sigma(G),
            "prepared_induced_sd_over_G_sqrt_c":noise,
            "absolute_mean_over_induced_sd_divided_by_sqrt_c":float(abs(mean)/noise)}


def run(m=1.,q=.8,a=2.,b=8.,eps=.01,gc=.1,n=192,steps=1800):
    if not (math.isfinite(gc) and 0<=gc and abs(eps)<1/16):
        raise ValueError("require nonnegative Gc and positive conformal derivative bound")
    v,K,W,K2,dv,T,c = echo_kernel(m,q,a,b,n)
    t1,t2 = T*.175,T*.75
    scale = gc/(24*math.pi)
    def j(v):
        _,h1,h2 = bump(v,t1,t2)
        return eps*h2/(1+eps*h1)
    h,h1,h2 = bump(v,t1,t2)
    times,dt = interval(t1,t2,n)
    norm = float(np.dot(dt,j(times)**2))
    relaxed,lagrange = budget_bound(K,W,dv,norm)
    def line(amplitude):
        z = amplitude*h2/(1+amplitude*h1)
        return float(np.dot(dv,-K*z+.5*W*z*z))
    sign_change = bisect(line,.005,.04) if line(.005)*line(.04)<0 else None
    dlinear = scale*line(eps)
    tau0 = c*T
    _,_,tau1 = exact_echo(m,q,a,b,scale,j,steps)
    tv,J,tau2 = exact_echo(m,q,a,b,scale,j,steps*2)
    Z = 416*abs(eps)/((t2-t1)*(1-16*abs(eps)))
    eta = 2*scale*(Z+.5*(t2-t1)*Z*Z)/(a*lapse(m,q,a))
    return {
        "scope":"conserved spherical conformal state difference, sourced RN–Vaidya and ideal relay; not a full 4D quantum state or a wormhole",
        "inputs":{"M":m,"Q":q,"relay_r":a,"station_r":b,"epsilon":eps,"G_times_c_CFT":gc,
                  "pulse_advanced_window":[t1,t2],"gauss_nodes":n,"rk4_steps_runs":[steps,2*steps]},
        "baseline":{"advanced_arrival":T,"station_proper_echo":tau0},
        "finite_receiver":{"advanced_arrival":float(tv),"station_proper_echo":float(tau2),
                           "exact_source_comparator_change":float(tau2-tau0),
                           "linear_metric_change":dlinear,
                           "first_order_epsilon_slope":-scale*float(np.dot(dv,K2*h)),
                           "rk4_refinement_abs_difference":float(abs(tau2-tau1))},
        "source":{"total_G_times_chiral_energy":scale*norm/2,
                  "independent_rk4_total_mass_change":float(scale*J/2),
                  "minimum_sampled_K":float(min(K)),"minimum_sampled_K_second_derivative":float(min(K2)),
                  "eta_upper_bound":eta,
                  "certified_proper_echo_lower_bound_if_eta_under_one":tau0/(1+eta) if eta<1 else None,
                  "observed_fraction_of_baseline_advanced":float((tau0-tau2)/tau0)},
        "finite_resource":{"linear_change_lower_bound":scale*relaxed,"lagrange_multiplier":lagrange,
                           "budget_norm_integral_z_prime_squared":norm,
                           "linear_response_nonzero_root_if_bracketed":sign_change},
        "predeclared_smoothed_chiral_observable":[smeared_probe(m,q,a,b,eps,dx) for dx in (.02,.01,.005)],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args = p.parse_args()
    data = json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(data,encoding="utf-8",newline="\n")
    print(data,end="")

