"""MMP field-line endpoint and a *diagnostic* affine frozen-advance sum.

Requires NumPy. No driven stress response, no solution of field equations.
"""
from __future__ import annotations
import argparse
from functools import lru_cache
import json
import math
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mmp_static_gate import line_lengths

C = 3*math.pi/16
SOURCE = "https://arxiv.org/html/1807.04726v3#A4"
SPLIT = .125

@lru_cache(maxsize=10)
def nodes(n):
    return np.polynomial.legendre.leggauss(n)


def excess_axial(h,n=96):
    """Exact f(2-h)-1 of the source's monopole field lines (near axis)."""
    h=np.atleast_1d(np.asarray(h,dtype=float))[:,None]
    if not np.all((h>=0)&(h<=SPLIT)):
        raise ValueError("axial graph branch limited to 0 <= 2-nu <= 1/8")
    x,w=nodes(n)
    x=(x+1)*.5; w=w*.5; a=x*x; b=(1-x)**2
    low=2*h; high=8*h
    def omission(z):
        r=np.sqrt(1+z)
        return z/(r*(r+1))
    if np.any(omission(high*a)+omission(high*b)<h):
        raise ArithmeticError("lost bisection bracket")
    for _ in range(55):
        m=(high+low)*.5
        err=omission(m*a)+omission(m*b) < h
        low=np.where(err,m,low); high=np.where(err,high,m)
    q=(high+low)*.5
    dena=(1+q*a)**-1.5; denb=(1+q*b)**-1.5
    rx_over_sqrt_q=(1-2*x)-x*(1-x)*(x*dena-(1-x)*denb)/(a*dena+b*denb)
    y=q*rx_over_sqrt_q**2
    return np.sum(w*(y/(1+np.sqrt(1+y))),axis=1)


def diagnostic(gap,d=1,n=128):
    """Effective chirality sum at one common affine slice; static toy only.

    The transformation resolves the near-axis layer without replacing the local
    geometry by its claimed asymptotic. Tail h >= 1/8 uses an unclustered rule.
    """
    if not (0<gap<math.inf and 0<d<math.inf):
        raise ValueError("positive finite gap and exterior leg required")
    z,w=nodes(n)
    k=C*d
    zmax=k*SPLIT/(gap+k*SPLIT)
    y=.5*(z+1)*zmax
    h=gap*y/(k*(1-y))
    f=excess_axial(h)
    near=float(np.dot(w, (gap/((1-y)*(gap+d*f)))**2)*zmax*.5)
    h=.5*(z+1)*(2-SPLIT)+SPLIT
    f=line_lengths(2-h,96)-1
    if np.any(f < h/2):
        raise ArithmeticError("arc shorter than its chord lower bound")
    tail=float(np.dot(w,1/(gap+d*f)**2)*.5*(2-SPLIT)*k*gap)
    return {"shortest_positive_gap":gap,"normalized_near":near,"normalized_tail":tail,
            "normalized_total":near+tail,"integral_measured_in_inverse_time_squared":(near+tail)/(2*k*gap)}


def run():
    hs=(.1,.03,.01,.001,1e-4,1e-5,1e-6)
    slopes=[{"h":h,"slope":float(excess/h)} for h,excess in zip(hs,excess_axial(hs))]
    independent=line_lengths(2-np.asarray(hs[:4]),128)-1
    exact=excess_axial(hs[:4])
    discrepancy=float(np.max(np.abs(independent-exact)))
    cases=[diagnostic(gap,n=128) for gap in (.3,.1,.03,.01,.001,1e-4,1e-5,1e-6)]
    refining=[diagnostic(z["shortest_positive_gap"],n=256)["normalized_total"]-z["normalized_total"] for z in cases]
    return {"source":SOURCE,"scope":"static frozen affine common advance; no dynamical 4D or stress-backreaction solution",
            "endpoint_derivative":C,"slope_checks":slopes,"f_alternate_coordinates_max_abs_diff":discrepancy,
            "integrals_d_unit":cases,"max_128_256_difference_normalized_total":max(map(abs,refining))}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    output=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if a.output:
        a.output.write_text(output,encoding="utf-8")
    print(output,end="")

