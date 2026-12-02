"""Finite-separation leading MMP orbital clock budget and local shell control."""
from __future__ import annotations

import argparse
from functools import lru_cache
import json
import math
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mmp_static_gate import line_lengths,stationary_root


@lru_cache
def fieldlines(n):
    u,w=leggauss(n)
    return line_lengths(u+1,n),w


def stationary(q,g,d,n=128):
    """Eq. (5.47), lengths / r_e and masses or energies * G / r_e."""
    if not(q>1 and g>0 and d>1):
        raise ValueError("invalid dimensionless branch parameters")
    c=g*g/(math.pi*q)
    ell0=16/c
    f,w=fieldlines(n)
    y,res=stationary_root(f,w,math.pi*ell0/d)
    ell=d*y/math.pi
    L=math.pi*ell+d*f
    B=c*math.pi/12*np.dot(w,1/L)-c/(24*ell)-1/ell**2
    force_ratio=c*math.pi/12*np.dot(w,f/(y+f)**2)
    if not (B>0 and y>1 and ell>=ell0 and force_ratio<=g*g/(24*q)):
        raise ArithmeticError("stationary solution violates leading binding/force bounds")
    return dict(ell=float(ell),d=d,ell0=ell0,binding=float(B),orbital_force_correction=float(force_ratio),
                y=float(y),station_residual=res,Omega_ell=float(2*ell/d**1.5),chi=float(ell*c/q),
                relative_fluctuation_scale=d*math.sqrt(math.pi)/(g*q**1.5))


def pn_rates(m1,m2,d):
    """Leading point-port clock rates with fixed opposite unit extremal charges."""
    if min(m1,m2)<=0 or d<=1:
        raise ValueError("invalid orbit")
    mt=m1+m2
    mu=m1*m2/mt
    omega2=(m1*m2+1)/(mu*d**3)
    v1=d*m2/mt*math.sqrt(omega2)
    v2=d*m1/mt*math.sqrt(omega2)
    return np.array([1-m2/d-v1*v1/2,1-m1/d-v2*v2/2])


def shell_local(R,deficit,delta):
    """Neutral static Israel shell at one RN mouth; delta=1-N_inside/N_reference."""
    if not (R>2 and 0<=deficit<.5 and 0<=delta<1):
        raise ValueError("invalid shell")
    f=(1-1/R)**2+2*deficit/R
    df=2*(1-1/R-deficit)/R**2
    a=math.sqrt(f)
    b=a*(1-delta)
    added=R*f*delta*(1-delta/2)
    sigma_g=a*delta/(4*math.pi*R)
    ratio=R*df/(4*a*b)+a*delta/(4*b)
    return dict(R=R,delta=delta,shell_mass=added,local_lapse_inside=f,
                exterior_lapse=b*b,sigma_G=sigma_g,pressure_sigma=ratio,
                no_exterior_horizon=bool(b>0 and R>max(1.,1-deficit+added)),
                dec_on_shell=bool(sigma_g>=0 and abs(ratio)<=1.))


def inspiral(q,g,di,df,fraction=.1,n=32,field_n=128):
    """Leading EM loss plus conservative derivative from stationary binding."""
    if not (di>df>1 and 0<=fraction<=1):
        raise ValueError("need an ordered resolved interval and budget fraction")
    initial,final=(stationary(q,g,d,field_n) for d in (di,df))
    x,w=leggauss(n)
    dz=math.log(di/df)/2
    d=df*np.exp((1+x)*dz)
    vals=[stationary(q,g,float(r),field_n) for r in d]
    sweep=np.array([v["orbital_force_correction"] for v in vals])
    b=np.array([v["binding"] for v in vals])
    over=initial["binding"]*fraction
    tw=3/32*dz*w*d**3*(1+sweep)
    t=float(sum(tw))
    fixed=float(np.dot(tw,2*over/d))
    adaptive=float(np.dot(tw,2*fraction*b/d))
    threshold=math.pi*final["ell"]+df
    floor=math.pi*initial["ell0"]
    pref=fraction*g*g*initial["chi"]*(1+g*g/(24*q))
    radiated=(di-df)/(di*df)+final["binding"]-initial["binding"]
    shell=shell_local(30.,1/(2*initial["ell"]**2),threshold/t)
    shell["relative_to_initial_binding"]=shell["shell_mass"]/initial["binding"]
    return dict(q=q,g=g,fraction=fraction,initial=initial,final=final,
                proper_clock_budget_fixed=fixed,proper_clock_budget_adaptive=adaptive,
                fixed_ratio_to_loop=fixed/threshold,adaptive_ratio_to_loop=adaptive/threshold,
                fixed_ratio_to_floor=fixed/floor,adaptive_ratio_to_floor=adaptive/floor,
                analytic_fixed_bound=pref/2048,analytic_adaptive_bound=pref/1024,
                T_inspiral=t,T_orbit_only=(di**3-df**3)/32,optimistic_loop_threshold=threshold,
                shortcut_threshold=math.pi*final["ell"]-df,
                max_orbital_parameter=max(v["Omega_ell"] for v in [initial,final,*vals]),
                radiated_energy=radiated,initial_binding_over_radiated=initial["binding"]/radiated,
                conditional_shell_comparator=shell)


def run(n=32,field_n=128):
    result={}
    for label,q in (("short",2**19),("wide_to_short",2**48)):
        g=.3
        ell0=16*math.pi*q/g**2
        a,b=(ell0**(5/6),.6*ell0**(5/6)) if label=="short" else (20*math.pi*ell0,.5*math.pi*ell0)
        result[label]=inspiral(q,g,a,b,n=n,field_n=field_n)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    v=run()
    v["refined"]=run(64,192)
    v["scope"]="Leading stationary MMP + adiabatic EM balance; local shell not a dynamical identification."
    s=json.dumps(v,indent=2,allow_nan=False)+"\n"
    print(s,flush=True)
    a.output.write_text(s,encoding="utf-8")
