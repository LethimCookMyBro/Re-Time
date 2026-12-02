"""Exact outgoing Kerr re-cuts and finite affine regular-vertex tests (M=1)."""
from math import atan, cosh, exp, isfinite, pi, sinh, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss

from incoming_kerr_gate import _advance, _seed
from inner_cap_gate import hawking_mass


def _gauss(n, end=1.):
    x,w=leggauss(n)
    return (x+1)*end/2,w*end/2


def _radial(k, r):
    s=r*r+k.a*k.a
    return s,(k.rp-r)*(k.rm-r),r**4+k.a*k.a*r*(r+2)


def _domain(k,rf,r):
    if not (0<r<=rf<k.rm):
        raise ValueError("require 0 < r <= r_f < r_- on the outgoing sheet")


def outgoing_recut(k,rf,r,n=96,steps=48):
    """Actual r-section of outgoing normals from the fixed (t_f,r_f) sphere."""
    _domain(k,rf,r)
    x,w=_gauss(n)
    b=np.arccos(x)
    z=_seed(b)
    if r!=rf:
        z=_advance(k,b,z,rf,r,steps)  # outgoing H_theta is minus the shared polar momentum
    th,p,j,pb,*_=z
    if np.any(j<=0):
        raise ValueError("radial section failed the angular Jacobi check")
    c,si=np.cos(th),np.sin(th)
    a=k.a
    S,d,A0=_radial(k,r)
    h,hth=-a*p,-a*pb/j
    D=A0+a*a*d*c*c-d*h*h
    sig=r*r+a*a*c*c
    Dr=4*r*S+2*a*a*(1-r)*si*si-2*(r-1)*h*h
    Dt=-2*d*(a*a*si*c+h*hth)
    E=(hth+h*c/si-h*Dt/(2*D))/np.sqrt(D)
    P=Dr/(2*D)
    fac=np.sqrt(d/sig)
    area=np.sqrt(D)*si/np.sin(b)*j
    R=sqrt(float(w@area))
    alpha=float(w@(area*fac**2*(P**2-E**2)))/4
    return dict(radius=r,area_radius=R,alpha=alpha,mass=.5*R*(1-alpha),
                min_outgoing=float(np.min(fac*(E+P))),max_ingoing=float(np.max(fac*(E-P))),
                max_abs_h=float(np.max(abs(h))),max_abs_h_theta=float(np.max(abs(hth))),
                min_angular_jacobi=float(np.min(j)))


def analytic_recut(k,rf,r):
    """Analytic sufficient (not necessary) rejection of a whole exact re-cut."""
    _domain(k,rf,r)
    a=k.a
    S,d,A0=_radial(k,r)
    width=rf-r
    floor=sqrt(A0)
    y=a*width/floor
    if y>=.5:
        raise ValueError("analytic short-phase bound requires a polar phase < 1/2")
    yb=a**3*width*d/(2*floor**3)
    j=2-cosh(y)-y*yb/2
    if j<=0:
        raise ValueError("analytic angular Jacobian lower bound is not positive")
    h=a*y/2
    dh=a*(sinh(y)+yb/2)/j
    E=(dh+a*y/(1-y*y/2)+h*d*(a*a/2+h*dh)/A0)/floor
    P=2*r/S
    i0=2*atan(a/r)/(a*r)
    i2=(2-r*r*i0)/(a*a)
    i4=(2/3-r*r*i2)/(a*a)
    p,c=4*r*S,2*a*a*(1-r)
    dA2=(p+c)**2*i0-2*c*(p+c)*i2+c*c*i4
    al=d*dA2/(32*S**3)-d*S*i0*E**2/8
    return dict(radius=r,lower_angular_jacobi=j,upper_abs_h=h,upper_abs_h_theta=dh,
                upper_abs_E=E,lower_P=P,lower_alpha=al,excluded=bool(al>1 and P>E))


def _normalization(cut,n):
    x,w=_gauss(n,atan(cut.spin/cut.r))
    return cut.r/cut.spin*np.tan(x),w/(cut.spin*cut.r)


def curvature_gate(cut,n=128):
    """Weighted affine cross-focusing witness g=x^2 (terminal Kerr labels)."""
    x,w=_normalization(cut,n)  # dx / Sigma
    W=np.sqrt(cut.A(x))
    moment=2/3+(cut.r/cut.spin)**2
    b=cut.r/cut.spin
    moment-=b*(1+b*b)*atan(1/b)
    q=2*pi*(2-4*cut.A0*float(w@(x*x*(1-x*x)/W)))
    upper=2*pi*(2-4*cut.A0*moment/(cut.S*cut.a2))
    rhs=pi*cut.delta*float(w@(x**4*cut.Ar(x)**2/W**3))/4
    return dict(kerr_functional=q,analytic_upper=upper,minimum_average=rhs,
                minimum_reshaping=rhs-q,round_control=44*pi/15)


def torsion_gate(cut,n=128):
    """Endpoint coexact L² action and slope needed by any regular cone."""
    x,w=_normalization(cut,n)
    sig=cut.sig(x)
    W=np.sqrt(cut.A(x))
    T=4*pi*cut.a2*float(w@(cut.komar_integrand(x)**2*sig**2/(W**3*(1-x*x))))
    mu=2*hawking_mass(cut,n)/cut.R
    if mu<=0:
        raise ValueError("torsion rate bound requires a positive Hawking margin")
    budget=4*pi*mu
    return dict(action=T,affine_budget=budget,fraction_at_terminal_action=budget/T,
                norm_slope_lower=T**1.5/(3*budget))


def equator_span(k,r0,r1,n=48):
    """E=1 affine lapse and chart-v lapse, not a proper-time interval."""
    _domain(k,r1,r0)
    x,w=_gauss(n,r1-r0)
    r=r0+x
    S,d,A0=_radial(k,r)
    D=np.sqrt(A0)
    return dict(killing_E1_affine=float(w@(r*r/D)),
                advanced_v=float(w@(2*S/d-k.a*k.a/(S+D))))


def natural_boost_gate(cut,n=128):
    """Scalar rejection for a constant relative boost to the BL unit normals."""
    if cut.delta<=0:
        raise ValueError("the natural BL normals require a strict subinner cut")
    x,w=_normalization(cut,n)
    kmax=sqrt(cut.delta)*cut.Ar(0.)/(2*cut.r*cut.A0)
    I=2*pi*sqrt(cut.delta)*float(w@(cut.Ar(x)*np.sqrt(cut.sig(x)/cut.A(x))))
    lo,hi=I/(8*pi),2/kmax
    return dict(affine_lower=lo,affine_upper=hi,minimum_angular_boost_range=lo/hi)


def boost_range_bounds(cut, ratio, cells=8192):
    """Riemann bracket of the optimal scalar feasibility ratio with bounded boost range."""
    if not (cut.delta>0 and isfinite(ratio) and ratio>=1 and cells>=2):
        raise ValueError("require strict subinner cut and boost range >= 1")
    x=np.linspace(0.,1.,cells+1)
    A=cut.A(x)
    k=sqrt(cut.delta)*cut.Ar(x)/(2*A*np.sqrt(cut.sig(x)))
    f=k*np.maximum(k,k[0]/ratio)*np.sqrt(A)
    return float(f[1:].mean()/4),float(f[:-1].mean()/4)


def inner_neck(k, advanced_length):
    """Mismatch gain for frozen nonexpanding, Killing-normalized inner horizon only."""
    if not (isfinite(advanced_length) and advanced_length>=0):
        raise ValueError("require a nonnegative finite advanced time length")
    kappa=(k.rm-k.rp)/(2*k.S(k.rm))
    return dict(kappa=kappa,e_fold=-1/kappa,gain=exp(-kappa*advanced_length))
