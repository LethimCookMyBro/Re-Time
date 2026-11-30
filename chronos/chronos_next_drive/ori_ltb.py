"""Null separators for the regular spherical exterior of Ori's 2007 initial data.

All lengths and dust-clock times are in units of mu. The spherical reference
interior is not a continuation of the toroidal chronology horizon.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np


H2=1/27
RT=64.3   # L0=40, theta3=8.1, r0=3 in a smooth Ori matching.
QCUT=64.4


def quadrature(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return (x+1)/2,w/2


def taper(x):
    """C-infinity decreasing step, exactly 1 for x<=0 and 0 for x>=1."""
    s=np.clip(x,np.finfo(float).eps,1-np.finfo(float).eps)
    p=np.exp(-1/s)
    t=np.exp(-1/(1-s))
    return np.where(x<=0,1.,np.where(x>=1,0.,t/(p+t)))


@dataclass
class Exterior:
    r1: float
    width: float
    r2: float=100_000.
    tail: float=1e-13
    order: int=48

    def __post_init__(self):
        if not (0<self.width<self.r2-self.r1 and 0<self.tail<1 and self.r1>QCUT):
            raise ValueError("need positive regular collar and two nested density taper scales")
        self.x,self.w=quadrature(self.order)
        self.m2=self.mass(self.r2)[0]
        if self.r2<=2*self.m2:
            raise ValueError("vacuum matching sphere must start outside its Schwarzschild radius")

    def mass(self,q):
        if q<=self.r1:
            return q**3/54,q*q/18
        def increment(width):
            v=min(width,q-self.r1)
            u=v*self.x
            return float(v*(self.w@((self.r1+u)**2*taper(u/width)))/18)
        weights=((1-self.tail,self.width),(self.tail,self.r2-self.r1))
        return (self.r1**3/54+sum(k*increment(w) for k,w in weights),
                q*q*sum(k*float(taper((q-self.r1)/w)) for k,w in weights)/18)

    def shell(self,q):
        M,Mq=self.mass(q)
        alpha=H2 if q<=self.r1 else 2*M/q**3
        alphaq=0. if q<=self.r1 else (2*Mq/q**3-3*alpha/q)
        return M,alpha,alphaq,q*q*(H2-alpha)

    def integral(self,a,alpha,derivative=False):
        t=math.sqrt(a)
        u=t+(1-t)*self.x
        d=alpha+(H2-alpha)*u*u
        y=-u*u*(1-u*u)/d**1.5 if derivative else 2*u*u/np.sqrt(d)
        return float((1-t)*(self.w@y))

    def scale_gradient_factor(self,q,a,alpha,alphaq):
        if alphaq==0:
            return 0.
        return q*alphaq*self.integral(a,alpha,True)*math.sqrt(alpha+(H2-alpha)*a)

    def horizon_eq(self,x,R):
        q=math.exp(x)
        M,alpha,alphaq,e2=self.shell(q)
        a=R/q
        rq=a+self.scale_gradient_factor(q,a,alpha,alphaq)/math.sqrt(a)
        k=math.sqrt(1+e2)
        V=math.sqrt(2*M/R+e2)
        return q*rq*(1-2*M/R)/(k*(k+V))

    def front_eq(self,z,q):
        M,alpha,alphaq,e2=self.shell(q)
        a=z*z/q
        k=math.sqrt(1+e2)
        w=math.sqrt(2*M+e2*z*z)
        c=self.scale_gradient_factor(q,a,alpha,alphaq)
        z3=z**3
        return -2*q*k/(w-k*z)*(z3/(z3+q**1.5*c) if c else 1.)


def rk4(f,x,y,h):
    a=f(x,y)
    b=f(x+h/2,y+h*a/2)
    c=f(x+h/2,y+h*b/2)
    d=f(x+h,y+h*c)
    return y+h*(a+2*b+2*c+d)/6


def trace(f,x0,y0,x1,n,event=None):
    """Fixed refinable RK4 with a bracketed first observed event."""
    x,y=x0,y0
    h=(x1-x0)/n
    for i in range(n):
        dest=x1 if i==n-1 else x0+(i+1)*h
        nxt=rk4(f,x,y,dest-x)
        if event is not None and event(dest,nxt)>=0:
            lo,hi=0.,1.
            for _ in range(42):
                mid=(lo+hi)/2
                dz=(dest-x)*mid
                if event(x+dz,rk4(f,x,y,dz))>=0:
                    hi=mid
                else:
                    lo=mid
            dz=(dest-x)*(lo+hi)/2
            return x+dz,rk4(f,x,y,dz),True
        x,y=dest,nxt
    return x,y,False


def core_torus_expansions(theta):
    # Future normal is -sqrt(1-2/r) partial_r on the r=3 initial core.
    rate=1/(3*math.tanh(theta))
    return -2/(3*math.sqrt(3))+rate,-2/(3*math.sqrt(3))-rate


def evaluate(ext,n):
    _,alpha,_,_=ext.shell(ext.r2)
    age=ext.integral(2*ext.m2/ext.r2,alpha)
    x,_,hit=trace(ext.horizon_eq,math.log(ext.r2),2*ext.m2,math.log(ext.r1),n,
                  lambda x,R:R-math.exp(x))
    h=math.exp(x)
    if not hit or not 2*ext.mass(ext.r1)[0]<h<2*ext.m2:
        raise ArithmeticError("expected initial separator cut between the collar mass and 2m")
    # The proven horizon bound keeps the trapped front below R2; only focusing remains, not a q2 step event.
    z,q,_=trace(ext.front_eq,math.sqrt(QCUT),QCUT,0.,n)
    if z or not QCUT<q<h or ext.shell(q)[2]>1e-10:
        raise ArithmeticError("escaped reference domain, invalid endpoint or shell gradient")
    met=ext.mass(q)[0]
    return {"initial_schwarzschild_separator_label_over_mu":h,
            "initial_separator_R_minus_2M_over_mu":h-2*ext.mass(h)[0],
            "outer_dust_time_at_horizon_over_mu":age,
            "outgoing_inner_front":"SHELL_FOCUSING_IN_SPHERICAL_REFERENCE",
            "front_end_label_over_mu":q,"front_end_dust_time_over_mu":ext.integral(0.,ext.shell(q)[1]),
            "front_end_mass_over_mu":met,"gap_initial_separator_minus_qcut_over_mu":h-QCUT}


def run():
    rows=[]
    for r1,width in ((65.,2.),(65.,10.),(70.,40.),(76.,10.)):
        ext=Exterior(r1,width)
        grid=(128,256,512,1024)
        levels=[evaluate(ext,n) for n in grid]
        fine=levels[-1]
        rows.append({"q1_over_mu":r1,"density_shoulder_width_over_mu":width,"q2_over_mu":ext.r2,
                     "outer_density_tail_fraction":ext.tail,"outer_mass_over_mu":ext.m2,
                     "initial_qcut_compactness":QCUT**2/27,
                     "grid_steps":grid,
                     "convergence":[[e["initial_schwarzschild_separator_label_over_mu"],
                                     e["front_end_label_over_mu"]] for e in levels],
                     "results":fine})
    return {"scope":"classical matched spherical reference, shared predictable exterior; no torus evolution",
            "circumscribed_matching_radius_over_mu":RT,"initial_data_cut_over_mu":QCUT,
            "regular_exterior_barrier_R_over_mu":2*QCUT,
            "core_torus_theta_control":1.35,
            "core_torus_null_expansions_times_mu":core_torus_expansions(1.35),
            "homogeneous_control_front_label_over_mu":QCUT+6*math.sqrt(3),
            "exact_branch_cases":rows}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(data,encoding="utf-8",newline="\n")
    print(data,end="")

