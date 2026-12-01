"""Retarded, finite-pulse Galileon propagation on the nonperiodic cover."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from galileon_ramp_domain import A, BETA, DURATION, L, MODES, S

SOURCE_T, T_WIDTH, X_WIDTH = 50., .045, .06
CA = np.sqrt((S+1)/(2*S))
SA = np.sqrt((S-1)/(2*S))
WRITE = np.array([[CA],[-SA]])
READ = np.array([[SA],[CA]])
LAM = np.asarray(MODES)[:,None]
V_MAX, V_LEFT = 7.1, 5.
CLOCK = np.linspace(49.90,50.55,651)


def bump(u):
    return np.maximum(0,1-u*u)**6


def profile_at(t):
    z = np.clip(t/DURATION,0,1)
    return (A*z**3*(10-15*z+6*z*z),
            30*A*z*z*(1-z)**2/DURATION,
            60*A*z*(1-z)*(1-2*z)/DURATION**2,
            np.where((t>0)&(t<DURATION),60*A*(1-6*z+6*z*z)/DURATION**3,0.))


def coefficients(sigma,x):
    """A=-Z^σσ, B=Z^σx, C=Z^xx and their sigma derivatives."""
    a,d,dd,ddd = profile_at(sigma-BETA*x)
    c,s = np.cos(sigma+(1-BETA)*x),np.sin(sigma+(1-BETA)*x)
    tt, tx, xx = -1-LAM*a*c, LAM*(a*c+d*s), 1+LAM*((dd-a)*c-2*d*s)
    ttd = -LAM*(d*c-a*s)
    txd = LAM*(2*d*c+(dd-a)*s)
    xxd = LAM*((ddd-3*d)*c+(a-3*dd)*s)
    return (-(tt+2*BETA*tx+BETA**2*xx),tx+BETA*xx,xx,
            -(ttd+2*BETA*txd+BETA**2*xxd),txd+BETA*xxd,xxd)


def readout(clock, y, cutoff):
    """Exact causal one-pole response to piecewise-linear input; cutoff in rad/time."""
    out = np.zeros_like(y)
    for i,dt in enumerate(np.diff(clock)):
        w = cutoff*dt
        k = -math.expm1(-w)
        out[i+1] = (1-k)*out[i]+k*y[i]+(1-k/w)*(y[i+1]-y[i])
    return out


def cover(n, mass, end=CLOCK[-1], windings=1, *, sign=1., flat=False, probe=READ, order=4, pad=1.):
    """One compact source at x=0, no wrap: sample observers x=nL on the cover."""
    dx = L/n
    sigma0 = SOURCE_T-T_WIDTH-BETA*X_WIDTH-.04
    sigma1 = end+BETA*windings*L
    duration = sigma1-sigma0
    # Any physical front stays strictly inside the box up to sigma1.
    i0 = -math.ceil((V_LEFT*duration+X_WIDTH+pad)/dx)
    i1 = math.ceil((V_MAX*duration+X_WIDTH+pad)/dx)
    x = dx*np.arange(i0,i1+1)
    nt = math.ceil(duration/(.65*dx/V_MAX))
    dt = duration/nt
    xi = slice(-i0,-i0+(windings+1)*n,n)
    sx = sign*bump(x/X_WIDTH)
    mass_sq = mass**2
    zero = np.zeros((2,len(x)))
    offsets = {4:(2/3,-1/12),8:(4/5,-1/5,4/105,-1/280)}[order]
    ghost = len(offsets)
    energy = np.zeros(2)
    phi,p = zero.copy(),zero.copy()
    detector = np.zeros((windings+1,nt+1))
    edge = 0.

    def derivative(y):
        # Restriction of a skew stencil to interior DOFs with zero ghost cells.
        out = np.zeros_like(y)
        for i,c in enumerate(offsets,1):
            out[:,ghost:-ghost] += c*(y[:,ghost+i:len(x)-ghost+i]-y[:,ghost-i:len(x)-ghost-i])
        return out/dx

    def sample(sigma):
        if not flat:
            return coefficients(sigma,x)
        return ((1-BETA**2),BETA,1.,0.,0.,0.)

    def rhs(ph,p,c,sigma):
        a,b,g,ad,bd,gd = c
        q = derivative(ph)
        u = (p+b*q)/a
        chi = (READ*ph).sum(axis=0)
        j = WRITE*(sx*bump((sigma-BETA*x-SOURCE_T)/T_WIDTH))
        dp = derivative(b*u+g*q)-mass_sq*READ*chi+j
        work = dx*np.array([(u*j).sum(),(-.5*ad*u*u+bd*u*q+.5*gd*q*q).sum()])
        return u,dp,work

    t0 = sigma0
    c0 = sample(t0)
    for i in range(nt):
        mid, t1 = sigma0+(i+.5)*dt,sigma0+(i+1)*dt
        cm,c1 = sample(mid),sample(t1)
        # RK4 shares the coefficient samples between the two middle stages.
        a,b,w0 = rhs(phi,p,c0,t0)
        c,d,w1 = rhs(phi+dt*a/2,p+dt*b/2,cm,mid)
        e,f,w2 = rhs(phi+dt*c/2,p+dt*d/2,cm,mid)
        g,h,w3 = rhs(phi+dt*e,p+dt*f,c1,t1)
        phi += dt*(a+2*c+2*e+g)/6
        p += dt*(b+2*d+2*f+h)/6
        energy += dt*(w0+2*w1+2*w2+w3)/6
        detector[:,i+1] = (probe*phi[:,xi]).sum(axis=0)
        edge = max(edge,np.max(np.abs(phi[:,[ghost,ghost+1,-ghost-2,-ghost-1]])))
        t0,c0 = t1,c1
    a,b,c,*_ = c0
    q = derivative(phi)
    u = (p+b*q)/a
    hamiltonian = dx*(np.sum(.5*a*u*u+.5*c*q*q)
                    +.5*mass_sq*np.sum((READ*phi).sum(axis=0)**2))
    sigma = sigma0+dt*np.arange(nt+1)
    clock = CLOCK[CLOCK<=end]
    y = np.asarray([np.interp(clock,sigma-BETA*k*L,row) for k,row in enumerate(detector)])
    return clock,y,dict(n=n,order=order,mass=mass,dt=dt,grid=len(x),steps=nt,edge_max=edge,
                        source_work=energy[0],background_work=energy[1],
                        hamiltonian=hamiltonian,balance_error=hamiltonian-energy.sum(),**({"pad":pad} if pad!=1. else {}))


def run():
    runs = {}
    for n,m,order in ((280,.4,4),(560,.4,4),(1120,.4,4),(560,0.,4),
                      (420,.4,8),(840,.4,8),(840,0.,8)):
        clock,y,meta = cover(n,m,order=order)
        key = f"{n}/{m}/o{order}"
        runs[key] = dict(meta=meta,raw=y.tolist())
        print(f'{key}: winding peak={np.max(np.abs(y[1])):.9g}; direct peak={np.max(np.abs(y[0])):.9g}; '
              f'edge={meta["edge_max"]:.4g}; balance={meta["balance_error"]:.4g}',flush=True)
    fine = np.asarray(runs["840/0.4/o8"]["raw"])
    filt = {str(f):[readout(clock,y,f).tolist() for y in fine] for f in (5.,20.,80.)}
    return dict(clock=clock.tolist(),runs=runs,filter=filt,
                source=dict(t=SOURCE_T,t_half_width=T_WIDTH,x_half_width=X_WIDTH),
                scope="linear on prescribed background; compact source on one lift and tagged winding; causal receiver only, not a UV regulator")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
