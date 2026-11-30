"""Finite parity-even source and gauge-invariant weak-field radial radar."""
from __future__ import annotations

import argparse
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np

from fgm_budget import Dihole

A, B, T = 10., 14., 4.  # source radius is one
EPS, RHO0, COMMAND = 2e-5, .003, -1.25
CLOCK_START, CLOCK_END = -3.,27.
POLY = [(-1)**j*math.comb(4,j) for j in range(5)]
W0 = 1/(4*math.pi*sum(c/(3+2*j) for j,c in enumerate(POLY)))


@lru_cache
def nodes(n):
    return np.polynomial.legendre.leggauss(n)


def integrate(fn, a, b, breaks=(), n=32):
    pts,w=nodes(n)
    edges=[a,*sorted(x for x in breaks if a<x<b),b]
    return sum((hi-lo)/2*np.tensordot(w,fn((hi+lo)/2+(hi-lo)/2*pts),axes=1)
               for lo,hi in zip(edges,edges[1:]))


def pulse(u):
    """Return F_2, F_1, F, F', F'', F''' (past-zero antiderivatives)."""
    x=np.clip(u/T,0.,1.)
    g=x*(1-x)
    d=1-2*x
    p1=256*T*sum(c*x**(5+j)/(5+j) for j,c in enumerate(POLY))
    p2=256*T*T*sum(c*x**(6+j)/((5+j)*(6+j)) for j,c in enumerate(POLY))
    p2+=np.maximum(0.,u-T)*p1
    return np.stack((p2,p1,256*g**4,1024*g**3*d/T,
                     1024*(3*g*g*d*d-2*g**3)/T**2,
                     1024*(6*g*d**3-18*g*g*d)/T**3),axis=-1)


def kernel(u, n=16):
    """Exact 1/r exterior reduction, with converged polynomial quadrature."""
    if u<=-1:
        return np.zeros(6)
    return integrate(lambda s:(math.pi*W0/5)*(1-s*s)[:,None]**5*pulse(u-s),
                     -1.,1.,(u,u-T),n)


def dec_bound(eps=EPS):
    # STF Q=diag(-1/2,-1/2,1); rho0 is constant on the active support.
    grad=8/math.sqrt(7)*(6/7)**3
    bound=abs(eps)*W0*(48*4/27+2*grad*16/T+224/T**2)
    return {"common_density":RHO0,"required_density_upper_bound":bound,
            "strict_flat_dec_margin":RHO0-bound,
            "common_mass_upper_bound":4*math.pi/3*1.25**3*RHO0}


def common_mass():
    """Plateau density through radius one, then a quintic taper to 1.25."""
    def shell(r):
        x=4*(r-1)
        return r*r*(1-x**3*(10+x*(-15+6*x)))
    return 4*math.pi*RHO0*(1/3+integrate(shell,1.,1.25))


def fgm_transplant_defect(h=.005):
    """Coordinate diagnostic Gamma^i_jk Q^jk at an off-axis FGM source center."""
    d=Dihole(1.,6.,.6,.998)
    rho,z=10.,6.
    def spatial(r,z):
        f,n=d.field(r,z)
        return np.array([f*n*n,1/f])
    H,K=spatial(rho,z)
    Hr,Kr=(spatial(rho+h,z)-spatial(rho-h,z))/(2*h)
    Hz,Kz=(spatial(rho,z+h)-spatial(rho,z-h))/(2*h)
    # x=rho,y=0 in Cartesianized Weyl coordinates (rho cos phi,rho sin phi,z).
    # d_y g_xy=(H-K)/rho is essential; a planar diagonal shortcut drops it.
    return [float((-3*Hr/4-(H-K)/(2*rho)+Kr/4)/H),0.,
            float((3*Hz+Kz)/(4*H))]


def echo(te, q=-.5, eps=EPS, n=32):
    """First variation of elapsed proper time between two events at A."""
    if not (math.isfinite(te) and CLOCK_START<=te<=CLOCK_END-2*(B-A) and -.5<=q<=1 and
            math.isfinite(eps) and dec_bound(eps)["strict_flat_dec_margin"]>0):
        raise ValueError("invalid timing, direction or DEC margin")
    L=B-A
    tm,tr=te+L,te+2*L
    u0=te-A
    coef=eps*q
    changes=tuple((x-u0)/2 for x in (-1.,1.,T-1,T+1))

    def leg(ls, sign):
        r=(A+ls) if sign==1 else (B-ls)
        u=np.full_like(ls,u0) if sign==1 else u0+2*ls
        j2,j1,j,jp,jpp,_=np.array([kernel(float(t)) for t in u]).T
        light=2*coef*(2*(1-sign)*jpp/r+(3-2*sign)*jp/r**2+3*j/r**3)
        tidal=12*coef*(j/r**3+3*j1/r**4+3*j2/r**5)
        return np.stack((light,tidal),axis=-1)

    light,tidal=integrate(lambda x:leg(x,1),0.,L,n=n)+integrate(
        lambda x:leg(x,-1),0.,L,changes,n)

    def shift(t,r):
        j2,j1,_,jp,_,_=kernel(t-r)
        return coef*(3*jp/r-9*j1/r**3-9*j2/r**4)

    def clock(t):
        _,j1,j,jp,_,_=kernel(t-A)
        return -coef*(jp/A+3*j/A**2+3*j1/A**3)

    motion=2*shift(tm,B)-shift(te,A)-shift(tr,A)
    clock_delta=clock(tr)-clock(te)
    measured=light+motion+clock_delta
    # Closed endpoint primitive of the inward light-only integral.
    def primitive(t,r):
        _,_,j,jp,_,_=kernel(t-r)
        return coef*(4*jp/r+3*j/r**2)
    outlight=integrate(lambda x:leg(x,1)[:,0],0.,L,n=n)
    endpoint=outlight+primitive(tr,A)-primitive(tm,B)
    # The exterior of the common static reservoir at this order is Schwarzschild.
    m=common_mass()
    def common_shift(t,r):
        return -m*(t-CLOCK_START)**2/(2*r*r)
    common_time=2*L+4*m*math.log(B/A)-2*L*m/A+(
        2*common_shift(tm,B)-common_shift(te,A)-common_shift(tr,A))
    return {"emit":te,"flat_reference_receive":tr,"light_only":float(light),
            "light_only_endpoint_check":float(endpoint),
            "free_endpoint_motion":float(motion),"emitter_clock_rate":float(clock_delta),
            "delta_elapsed":float(measured),"curvature_delta_elapsed":float(tidal),
            "undriven_weak_field_elapsed":float(common_time),
            "driven_weak_field_elapsed":float(common_time+measured)}


def results():
    schedule=(-2.,0.,1.,2.,4.,6.,7.25,9.,10.,12.,18.)
    rows=[echo(t) for t in schedule]
    reflect=[echo(t,eps=-EPS) for t in schedule]
    # Far-null-infinity flux of the finite-source TT waveform, leading order.
    rad=integrate(lambda x:np.array([kernel(float(t))[-1]**2 for t in x]),
                  -1.,T+1,(1.,T-1),n=40)
    long=integrate(lambda x:pulse(x)[:,-1]**2,0.,T,n=40)
    return {"status":"linear GR about flat common precursor; not FGM collars or backward bit",
            "parameters":{"emitter_radius":A,"mirror_radius":B,"pulse_duration":T,
                          "command_epoch":COMMAND,"clock_start":CLOCK_START,"clock_end":CLOCK_END,
                          "eps":EPS,"source_radius":1.,"common_mass":float(common_mass())},
            "flat_reference_quadrupole_front_at_emitter":A-1,
            "flat_dec":dec_bound(),
            "equatorial_drive":rows,"reflected_drive":reflect,
            "leading_radiated_energy":float(.8*EPS**2*1.5*rad),
            "finite_size_energy_factor":float(rad/long),
            "naive_densitized_fgm_transplant_defect":fgm_transplant_defect(),
            "max_gauge_form_difference":max(abs(row["curvature_delta_elapsed"]-row["delta_elapsed"]) for row in rows)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    a=parser.parse_args()
    data=results()
    a.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    v=next(r for r in data["equatorial_drive"] if r["emit"]==10.)
    print(f"Polar radar: light {v['light_only']:+.9g}; same-clock shift {v['delta_elapsed']:+.9g}; elapsed {v['driven_weak_field_elapsed']:.9f}")
