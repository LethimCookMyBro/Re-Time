"""Reproduce the static MMP transit bracket from Eqs. 5.47, D.20–D.21.

Natural units in the source; all outputs are dimensionless. Not a driven
solution, not a construction method, and not a chronology proof.
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

REFERENCE = "https://arxiv.org/html/1807.04726v3#S5.SS5"

def line_lengths(nu, grid):
    nu=np.atleast_1d(np.asarray(nu,dtype=float))
    if not np.all((0<nu)&(nu<2)):
        raise ValueError("quadrature requires 0 < nu < 2")
    nodes,w=leggauss(grid)
    lower=np.arcsin(np.sqrt(nu/2))[:,None]
    stretch=(math.pi/2-lower)/2
    m=lower+stretch*(nodes+1)
    sh=nu[:,None]/(2*np.sin(m))
    ch=np.sqrt(1-sh**2)
    dh=-sh*np.cos(m)/(np.sin(m)*ch)
    d=2*sh*ch
    dd=2*(1-2*sh**2)*dh
    z=np.sin(2*m)/(2*d)
    rho=(np.sin(m)**2-sh**2)/d
    dz=np.cos(2*m)/d-z*dd/d
    drho=(np.sin(2*m)-d*dh)/d-rho*dd/d
    return (2*stretch[:,0])*np.sum(w*np.hypot(dz,drho),axis=1)

def polyline_reference(nu,n=2**15):
    if not 0<nu<2:
        raise ValueError("require 0 < nu < 2")
    # Direct D.19–D.20 coordinates (d = 1), chord-sum rather than derivatives.
    t1=np.linspace(0,math.acos(nu-1),n+1)
    t2=np.arccos(np.clip(np.cos(t1)-nu,-1,1))
    denom=np.sin(t2-t1)
    z=np.sin(t1+t2)/(2*denom)
    rho=np.sin(t1)*np.sin(t2)/denom
    return float(np.sum(np.hypot(np.diff(z),np.diff(rho))))

def stationary_root(lengths,weights,ratio):
    """Solve <(y/(y+f))²> − 1/4 − 3(d0/d)/(4y) = 0."""
    if ratio<0 or not math.isfinite(ratio):
        raise ValueError("require finite d0/d >= 0")
    def func(y):
        return float(np.dot(weights,(y/(y+lengths))**2)/2 - .25 - (.75*ratio)/y)
    lo,hi=1.0,max(4.0,4.0*ratio)
    if func(lo)>0:
        raise ArithmeticError("unexpected shortcut: check field-length/quadrature assumptions")
    while func(hi)<=0:
        hi*=2
    for _ in range(70):
        mid=(lo+hi)/2
        if func(mid)>0:
            hi=mid
        else:
            lo=mid
    new=(lo+hi)/2
    return new,func(new)

def evaluate(grid):
    x,w=leggauss(grid)
    lengths=line_lengths(x+1,grid)
    if not np.all(lengths>=1):
        raise ArithmeticError("path shorter than endpoint chord")
    return [{"d0_over_d":r,"throat_over_d":y,"fixed_flight_shift_floor_over_d":1+y,
             "stationary_residual":res}
            for r in (0, .001, .01, .1, 1, 10, 100)
            for y,res in [stationary_root(lengths,w,r)]]

def reproduce(output):
    series={str(n):evaluate(n) for n in (24,48,96,192)}
    nu_checks=(.1,.5,1,1.5,1.9)
    field=[{"nu":nu,"gauss":float(value),"polyline":polyline_reference(nu)}
           for nu,value in zip(nu_checks,line_lengths(nu_checks,192))]
    limit=series["192"][0]["throat_over_d"]
    if not 2.33<limit<2.37:
        raise ArithmeticError(f"published approximate slope not reproduced: {limit}")
    discrepancy=max(abs(x["gauss"]-x["polyline"]) for x in field)
    data={"source":REFERENCE,"scope":"static MMP variational approximation, not a driven or formed wormhole",
          "asymptotic_throat_over_exterior_chord":limit,
          "asymptotic_fixed_flight_shift_floor":1+limit,
          "full_grid":series,"field_length_cross_checks":field,
          "max_polyline_absolute_difference":discrepancy}
    output.mkdir(exist_ok=True,parents=True)
    (output/"mmp_static_gate.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print(f"MMP formal static long-distance ratio: {limit:.9f}; additive-shift screen: {1+limit:.9f} d/c.")
    print(f"Independent polyline length max difference: {discrepancy:.3e}.")
    return data

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=Path(__file__).parent/"results")
    reproduce(p.parse_args().output)

