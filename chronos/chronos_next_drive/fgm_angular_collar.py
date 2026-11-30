"""Finite-cut angular source and charged aligned Robinson–Trautman collar checks."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_precursor_gate import rk4
from ori_ltb import quadrature

Q, RP, RM, K = .8, 1.6, .4, .234375
L, ALPHA, WIDTH, CENTER0, GAP, CUT = 6., .6, .22, 2.4, .8, 6.
D = L/(8*Q**2)
RT = np.array([[0.,-D],[-L*(L-2)/2,-6*D]])  # ingoing, M=1
EV, V = np.linalg.eig(RT)
VINV = np.linalg.inv(V)
A = 2.


def flux(v,c):
    z=(v-c)/WIDTH
    return (315/256/WIDTH)*(max(0.,1-z*z)**4)


def taps(exponents):
    if not all(math.isfinite(x) for x in exponents):
        raise ValueError("finite real moment rates required")
    coeff = np.polynomial.polynomial.polyfromroots(np.exp(-GAP*np.asarray(exponents,dtype=float)))
    return coeff/np.sum(abs(coeff))


def optical_affine(v):
    return math.exp(K*v)/K


def profile(v,coeff):
    return float(np.dot(coeff,[flux(v,CENTER0+GAP*i) for i in range(len(coeff))]))


def moments(v,coeff,rates,order=32):
    """Truncated Laplace moments in native advanced time, no division by pulse amplitude."""
    x,w = quadrature(order)
    rates = np.asarray(rates,dtype=float)
    out = np.zeros(len(rates))
    for i,a in enumerate(coeff):
        c = CENTER0+GAP*i
        lo,hi=c-WIDTH,min(c+WIDTH,v)
        if hi>lo:
            sl = lo+(hi-lo)*x
            density = (315/256/WIDTH)*np.maximum(0,1-((sl-c)/WIDTH)**2)**4
            out += a*(hi-lo)*(np.exp(-rates[:,None]*sl)@(w*density))
    return out


def optical(v,coeff):
    m0,m1 = moments(v,coeff,[K,0.])
    slope = -4*m0
    tr = -4*(optical_affine(v)*m0-m1/K)
    return dict(mass=float(m1),affine_flux=float(m0),theta=float(slope/(2*RP**2)),
                log_area=float(tr/(2*RP**2)))


def nonlinear_monopole(eps,steps):
    def deriv(v,r):
        m = 1+eps*moments(v,[1.],[0.],14)[0]
        return .5*((r-RP)*(r-RM)-2*(m-1)*r)/r**2
    r,v = RP,A
    h = (CUT-A)/steps
    for i in range(steps):
        r = rk4(deriv,v,r,h)
        v = A+(i+1)*h
    return float(r)


def rt(v,coeff,order=32):
    eps = ALPHA  # coefficient per epsilon of total Killing mass scale
    forcing = 2*eps*profile(v,coeff)
    weights = np.exp(EV*v)*moments(v,coeff,EV,order)
    y = V@(weights*(VINV@np.array([0.,2*eps])))
    dy = RT@y+[0.,forcing]
    return y,dy


def metric_horizon(v,coeff):
    (p,m),(dp,dm) = rt(v,coeff)
    ddp = -D*dm
    F = (L-2)*p-2*RP*dp+m/RP
    dF = (L-2)*dp-2*RP*ddp+dm/RP
    exp = math.exp(-K*v)
    U = optical_affine(v)
    H = F*exp**2
    B = K/RP*U*H+2*dp*exp  # j=0, angular trace=-4r_+² p
    residual = RP*dF+2*RP**2*(ddp-K*dp)+L/2*F-2*ALPHA*profile(v,coeff)
    return H,B,residual,p,m


def integrate(fun,lo,hi,coeff,order=32):
    x,w = quadrature(order)
    cuts=[CENTER0+i*GAP+sgn*WIDTH for i in range(len(coeff)) for sgn in (-1,1)]
    edges=[lo]+sorted(c for c in cuts if lo<c<hi)+[hi]
    return math.fsum((r-l)*math.fsum(wi*fun(l+(r-l)*xi) for xi,wi in zip(x,w))
                     for l,r in zip(edges[:-1],edges[1:]))


def finite_cut(v,coeff):
    a_l = K/RP+L/(2*RP**2)
    H = integrate(lambda x:metric_horizon(x,coeff)[0]*math.exp(K*x),A,v,coeff)
    source = 2*ALPHA/RP**2*moments(v,coeff,[K])[0]
    _,boundary,_,p,m = metric_horizon(v,coeff)
    value = a_l*H+boundary
    return dict(bulk=float(a_l*H),boundary=float(boundary),source=float(source),
                residual=float(value-source),p=float(p),m=float(m),incoming_maxwell_coeff=float(-m/(4*Q)))


def gauge_control(a,b):
    # The fields follow directly from the Lie derivative for ξ^V=(1+.2U+.07U²)Y.
    g0 = -(RP-RM)/(2*RP)*math.exp(-2*K*RP)*((RP-RM)/RM)**((RM/RP)**2)
    z = lambda u:1+.2*u+.07*u*u
    dz = lambda u:.2+.14*u
    integral=2*g0*(z(b)-z(a))
    def B(u):
        h = 2*g0*dz(u)
        trace_prime=4*RP*K*g0*(z(u)+u*dz(u))
        j=g0*z(u)
        return K/RP*u*h-trace_prime/(2*RP**2)-L*j/RP**2
    bulk=(K/RP+L/(2*RP**2))*integral
    return dict(bulk=bulk,boundary=B(b)-B(a),sum=bulk+B(b)-B(a))


def run():
    cases=[]
    for name,coeff in (("positive_unbalanced",np.array([1.])),
                       ("optical_two_moments",taps([0.,K])),
                       ("optical_and_rt_four_moments",taps([0.,K,*EV]))):
        times = np.linspace(A,CUT,161)
        collar = [metric_horizon(t,coeff) for t in times]
        full = finite_cut(CUT,coeff)
        early = finite_cut(3.55,coeff)
        assert max(abs(row[2]) for row in collar) < 1e-11
        assert abs(full["residual"]) < 1e-11
        o = optical(CUT,coeff)
        c = optical(CUT,abs(coeff))
        trans = [optical(t,coeff)["theta"]*ALPHA for t in times]
        print(f"{name}: Y2 end expansion={ALPHA*o['theta']:+.9g}; "
              f"peak Y2 expansion={max(map(abs,trans)):.9g}; p_end={full['p']:+.9g}, m_end={full['m']:+.9g}; "
              f"finite-cut residual={full['residual']:+.3g}",flush=True)
        rates=[0,K,*EV]
        relative=moments(CUT,coeff,rates)/moments(CUT,abs(coeff),rates)
        cases.append(dict(name=name,coeff=coeff.tolist(),same_angle_mean=True,
                          minimum_angular_power_fraction=1-ALPHA,physical_each_pulse_mass=c["mass"],
                          relative_moment_residuals=relative.tolist(),
                          common_optical=c,half_difference_optical=o,peak_quadrupole_expansion=float(max(map(abs,trans))),
                          full=full,interior=early,peak_incoming_maxwell_coeff=float(max(abs(row[4])/(4*Q) for row in collar))))
    h=optical(CUT,[1])
    fd=[]
    for eps in (1e-4,1e-5,1e-6):
        r = [nonlinear_monopole(a,800) for a in (eps,-eps)]
        derivative=(r[0]-r[1])/(2*eps)
        fd.append(dict(epsilon=eps,radius=r,d_r=derivative,error=derivative-RP*h["log_area"]/2))
    g=gauge_control(optical_affine(A),optical_affine(CUT))
    center=1/(K*h["affine_flux"])
    ua,ub=map(optical_affine,[CUT,8.])
    neg_ratio=(ub-center)/(ub-ua)
    print(f"Vaidya FD={fd[-1]['d_r']:+.10g}; gauge={g['sum']:+.3g}; "
          f"negative compensation ratio >= {neg_ratio:.10g}",flush=True)
    return dict(scope="first-order local round collars only, no selected physical launcher or common exterior",
                eigenvalues=EV.tolist(),cuts_v=[A,CUT],cases=cases,
                monopole_nonlinear_fd=fd,gauge=g,optional_late_negative_flux_ratio=neg_ratio)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
