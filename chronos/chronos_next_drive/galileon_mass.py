"""Two-sector Galileon ring: finite-mass null monodromy and first conversion."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from shell_front import bisect


L = 2*math.pi


def _flow(beta, mix, step):
    """Positive transfer of [[beta,mix],[mix,-beta]], with its scalar factored out."""
    z=math.hypot(beta,mix)
    if z==0:
        return 1.,1.,0.,0.
    gain=-math.expm1(-2*z*step)
    low=mix**2/(2*z*(z+abs(beta)))
    p,r=(1-low,low) if beta>=0 else (low,1-low)
    decay=1-gain
    return decay+gain*p,decay+gain*r,gain*mix/(2*z),z*step


def log_multiplier(gamma, amplitude, eta, mass, p, n=2048):
    """log Perron multiplier of exp(-gamma L) U(i gamma), midpoint exponential."""
    if not (gamma>0 and amplitude>=0 and mass>=0 and p>=0 and isinstance(n,int) and n>=4):
        raise ValueError("requires gamma>0, nonnegative amplitude/mass/momentum, integer n>=4")
    if not eta or not mass:
        return -L*(gamma+p*p/(4*gamma))
    s=math.hypot(1.,2*eta)
    h=L/n
    a,d,b,c=1.,1.,0.,0.
    shift=0.
    ex=mass*mass/(8*s*gamma)
    off=2*ex*abs(eta)
    for i in range(n):
        beta=-gamma*s*amplitude*math.cos((i+.5)*h)/2+ex
        aa,dd,bb,scalar=_flow(beta,off,h)
        a,b,c,d=aa*a+bb*c,aa*b+bb*d,bb*a+dd*c,bb*b+dd*d
        scale=max(a,b,c,d)
        a,b,c,d=a/scale,b/scale,c/scale,d/scale
        shift+=scalar+math.log(scale)
    top=(a+d+math.hypot(a-d,2*math.sqrt(b*c)))/2
    return shift+math.log(top)-L*(gamma+(p*p+mass*mass/2)/(4*gamma))


def root(amplitude,eta,mass,p,n=2048):
    """Find a sign-changing imaginary-axis root, not a census of modes."""
    if not eta or not mass or amplitude*math.hypot(1.,2*eta)<=math.pi:
        raise ValueError("no positive imaginary root under these hypotheses")
    f=lambda x:log_multiplier(x,amplitude,eta,mass,p,n)
    lo,hi=.0625,1.
    for _ in range(50):
        if f(lo)<0:
            break
        lo/=2
    else:
        raise ArithmeticError("negative bracket not located")
    for _ in range(40):
        if f(hi)>0:
            return bisect(f,lo,hi)
        hi*=2
    raise ArithmeticError("positive bracket not located")


def large_gamma(gamma,amplitude,eta,mass,p):
    s=math.hypot(1.,2*eta)
    weight=math.pi*mass**4*eta**2/(8*amplitude*s**3)
    return 2*(amplitude*s-math.pi)*gamma-3*math.log(gamma)+math.log(weight)-L*(p*p+mass*mass/2)/(4*gamma)


def _positive_sine(a,b,end):
    """Integral of max(a+b sin(u),0) over [0,end] for b>0."""
    if a>=b:
        return a*end+b*(1-math.cos(end))
    if a<=-b:
        return 0.
    theta=math.asin(-a/b)
    out=0.
    for n in range(-1,math.ceil(end/L)+1):
        lo,hi=max(0.,theta+n*L),min(end,math.pi-theta+n*L)
        if hi>lo:
            out+=a*(hi-lo)+b*(math.cos(lo)-math.cos(hi))
    return out


def first_conversion(t,amplitude,eta,mass):
    """One Born term from minus to plus, before any full loop prescription."""
    s=math.hypot(1.,2*eta)
    lp=(1+s)/2
    if amplitude<=0:
        raise ValueError("requires positive background amplitude")
    if not eta or not mass:
        return {}
    # The f' differences are bounded; only finitely many endpoint lifts contribute.
    terms={}
    for n in range(math.ceil(-t/L), math.floor((t+amplitude*(lp+s))/L)+1):
        u=t+n*L
        v=t-n*L
        volume=_positive_sine(v-lp*amplitude*math.sin(u),s*amplitude,u)
        if volume>1e-13:
            terms[n]=mass**2*abs(eta)*volume/(16*s)
    return terms


def ramp_bounds(final_amplitude,eta,duration):
    """Uniform local principal bounds for a quintic smoothstep source."""
    s=math.hypot(1.,2*eta)
    lam=(1+s)/2
    d1=15*final_amplitude/(8*duration)
    d2=10*math.sqrt(3)*final_amplitude/(3*duration**2)
    beta=.75
    # Sign with local covector dt+beta dx (not an exact time on the ring).
    upper=-1+beta**2+lam*(final_amplitude*(1-beta)**2+beta**2*d2+2*beta*(1-beta)*d1)
    transverse=1-lam*(d2+2*d1)
    det_upper=-transverse+lam**2*(final_amplitude*d2+d1*d1)
    return dict(n_contraction_upper=upper,transverse_lower=transverse,det_upper=det_upper)


def run():
    eta,p=.3,.9
    s=math.hypot(1.,2*eta)
    rows=[]
    for q,m in ((1.3,.4),(1.3,.1),(1.3,.025),(1.1,.4),(1.025,.4)):
        a=q*math.pi/s
        g=root(a,eta,m,p,2048)
        fine=root(a,eta,m,p,8192)
        rows.append(dict(B=q,mass=m,gamma=fine,coarse=g,asymptote_at_root=large_gamma(fine,a,eta,m,p)))
        print(f"B={q:g} m={m:g}: gamma={fine:.10g}, refinement={fine-g:+.4g}, growth=2*gamma",flush=True)
    driven=dict(precritical_early=first_conversion(-1.3,2.25,eta,.4),
                precritical_later=first_conversion(.5,2.25,eta,.4),
                supercritical_early_term=first_conversion(-1.3,3.5,eta,.4),
                ramp=ramp_bounds(3.5,eta,80.))
    print(f"first conversion, subcritical early/later: {driven['precritical_early']} / {driven['precritical_later']}")
    print(f"supercritical one-conversion term (not a retarded solution): {driven['supercritical_early_term']}")
    print(f"ramp uniform bounds: {driven['ramp']}")
    return dict(rows=rows,eta=eta,k_perp=p,driven=driven,
                scope="eternal linear spectrum; manufactured precursor requires external sources; no supercritical retarded selection")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
