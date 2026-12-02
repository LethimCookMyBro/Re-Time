"""Exact local Israel shell clock cycle and same-station radial radar (r_e=1)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def shape(s,pre=200.,ramp=160.,hold=600.):
    s=np.asarray(s)
    a=np.clip((s-pre)/ramp,0,1)
    b=np.clip((s-pre-ramp-hold)/ramp,0,1)
    def f(x):
        return x**3*(10+x*(-15+6*x))
    def d(x):
        return 30*x*x*(1-x)**2/ramp
    def dd(x):
        return 60*x*(1-x)*(1-2*x)/ramp**2
    return 30-18*(f(a)-f(b)),-18*(d(a)-d(b)),-18*(dd(a)-dd(b))


def geometry(r,v,acc,m,added):
    if not (0<m<=1 and added>0 and np.all(r>max(1,m+added))):
        raise ValueError("shell must stay on the outer static branch")
    f=1-2*m/r+1/r**2
    dp=2*added/r
    fp=f-dp
    if not np.all(fp>0):
        raise ValueError("shell reaches the outer horizon")
    beta,bp=np.sqrt(f+v*v),np.sqrt(fp+v*v)
    diff=dp/(beta+bp)
    sigma=diff/(4*np.pi*r)
    p_over_sigma=(r/2)*((acc+m/r**2-1/r**3)/(beta*bp)+diff/(2*bp*r))
    rate=beta/f
    rp=bp/fp
    lag=dp*(beta-f/(beta+bp))/(f*fp)
    return rate,rp,lag,sigma,p_over_sigma


def integral(y,h):
    return np.r_[0.,np.cumsum((y[1:]+y[:-1])*h/2)]


def cycle(dt=.5,m=.98,added=.15):
    if not (0<dt<=1 and float(20/dt).is_integer()):
        raise ValueError("step must resolve the fixed cycle landmarks")
    s=np.arange(0,1350+dt/2,dt)
    r,v,acc=shape(s)
    a,b,lag,sig,p=geometry(r,v,acc,m,added)
    r0,inner,outer=30.,5.,45.
    y0=2*added/(r0*(1-2*m/r0+1/r0**2))
    gamma=np.sqrt(1-y0)
    t,T=integral(a,dt),integral(b,dt)
    phase=integral(a*y0/(gamma*(1+gamma))-lag,dt)
    x,w=np.polynomial.legendre.leggauss(40)
    def star(radius,mass,origin):
        rr=np.atleast_1d(radius)[:,None]
        z=origin+(rr-origin)*(1+x)/2
        return ((rr[:,0]-origin)/2)*((1/(1-2*mass/z+1/z**2))@w)
    plus=star(r,m+added,r0)
    minus=star(r,m,inner)
    axis=T+plus
    back=t-minus
    out=star(outer,m+added,r0)[0]
    if not (np.all(np.diff(axis)>0) and np.all(np.diff(back)>0)):
        raise ArithmeticError("nonmonotone null coordinates")
    def echo(emissions):
        u=emissions+out
        if min(u)<axis[0] or max(u)>axis[-1]:
            raise ValueError("ingoing ray outside sampled window")
        target=np.interp(u,axis,t+minus)
        if min(target)<back[0] or max(target)>back[-1]:
            raise ValueError("outgoing ray outside sampled window")
        return np.interp(target,back,T-plus)+out-emissions
    end=int(1120/dt)
    late=T[end]+10.
    early,returned=echo(np.array([10.,late]))
    send=np.linspace(10.,late,81)
    swept=echo(send)
    station_lapse=np.sqrt(1-2*(m+added)/outer+1/outer**2)
    j=int(1140/dt)
    # For a one-way pulse, subtract the two known static optical delays.
    one_way=(t[j]-minus[j])/gamma-(T[j]-plus[j]+out)+minus[j]/gamma+out
    energy=sig*r*r
    residual=np.gradient(energy,dt)+p*sig*2*r*v
    return dict(step=dt,inner_mass=m,shell_mass=added,phase_after=phase[end],phase_measured=one_way,
                early_echo=early,after_echo=returned,minimum_echo=float(np.min(swept)),
                maximum_echo=float(np.max(swept)),station_lapse=station_lapse,
                proper_echo_early=station_lapse*early,proper_echo_after=station_lapse*returned,
                minimum_arrival_slope=float(np.min(np.diff(send+swept)/np.diff(send))),
                min_radius=float(min(r)),max_speed=float(max(abs(v))),
                min_sigma_G=float(min(sig)),max_abs_pressure_over_sigma=float(max(abs(p))),
                conservation_relative=float(max(abs(residual))/max(abs(p*sig*2*r*v))))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    out={"coarse":cycle(),"fine":cycle(.25),"tiny":cycle(.25,added=8.e-10),
         "scope":"exact one-mouth spherical interval, not a second-mouth dynamical junction"}
    s=json.dumps(out,indent=2,allow_nan=False)+"\n"
    print(s,flush=True)
    a.output.write_text(s,encoding="utf-8")
