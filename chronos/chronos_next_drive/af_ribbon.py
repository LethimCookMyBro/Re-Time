"""Constraint comparison for opposed compact massless Vlasov ribbons (G=c=L=1).

Numerical evaluations here are geometric barriers and York-kernel probes, not
a spacetime evolution or a discretized nonlinear Hamiltonian solution.
"""
from dataclasses import dataclass
from math import asinh, ceil, exp, floor, hypot, isfinite, log, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss


@dataclass(frozen=True)
class Ribbons:
    length: float = 1.
    pulse: float = .01
    halfwidth: float = .006
    taper: float = .025
    xcenter: float = .015
    impact: float = .10

    def __post_init__(self):
        v=(self.length,self.pulse,self.halfwidth,self.taper,self.xcenter,self.impact)
        if (not all(isfinite(x) and x>0 for x in v) or 2*self.taper>=self.length
                or self.center_distance<=2*self.radius):
            raise ValueError("need disjoint finite supports and a positive plateau")

    @property
    def radius(self):
        return hypot(self.pulse/2,self.halfwidth)

    @property
    def center_distance(self):
        return hypot(2*self.xcenter,self.impact)

    @property
    def half_plateau(self):
        return self.length/2-self.taper


def root4(amplitude):
    """Lower endpoint for s>=1 solving (s−1)*s³=amplitude."""
    if not isfinite(amplitude) or amplitude<0:
        raise ValueError("nonnegative finite amplitude required")
    lo,hi=1.,1.+amplitude**.25
    for _ in range(64):
        m=(lo+hi)/2
        if (m-1)*m**3<=amplitude:
            lo=m
        else:
            hi=m
    return lo


def green_bounds(shape, halfband, axis=False):
    """Outward-rounded geometric bounds for U=P(2π q), in either ribbon."""
    p=shape.half_plateau
    if not 0<=halfband<p:
        raise ValueError("band must lie within the plateau")
    r,d=shape.radius,shape.center_distance
    b=shape.length/2
    # Monotone 32-bin integrals give N_x>0.00645, N_y>0.4209.
    qmax=2.5/(shape.pulse*shape.halfwidth)
    a=sqrt(1/(pi*qmax))
    single=asinh(b/a)+b/(hypot(a,b)+b)
    high=single+asinh(b/(d/2-r))
    t=d/4
    if t>r:
        high=min(high,max(single+asinh(b/(d-t-r)),2*asinh(b/(t-r))))
    s0=r if axis else 2*r
    low=.5*sum(asinh((p-halfband)/s)+asinh((p+halfband)/s) for s in (s0,d+s0))
    # Exact inequalities use analytic expressions; this explicit extra bin
    # keeps rounding well away from the reported margins.
    return (floor(low*1e5)/1e5-1e-5,ceil(high*1e5)/1e5+1e-5)


def point_and_band_bounds(shape, alpha_seed, halfband):
    if not isfinite(alpha_seed) or alpha_seed<0:
        raise ValueError("nonnegative finite seed index required")
    low,high=green_bounds(shape,halfband)
    axis,_=green_bounds(shape,halfband,axis=True)
    mu=alpha_seed/(4*pi)
    def lower(v):
        return max(1+(root4(mu*high)-1)*v/high,mu**.25*v/high**.75)
    support,axis_lower=lower(low),lower(axis)
    return dict(U_min_lower=low,U_max_upper=high,U_axis_lower=axis,psi_lower=support,
                alpha_slice_upper=alpha_seed/support**4,
                alpha_axis_volume_upper=alpha_seed/(support*axis_lower)**2,
                arbitrary_amplitude_alpha_cap=4*pi*high**3/low**4)


def plateau_exponent(shape):
    h,r,d=shape.half_plateau,shape.radius,shape.center_distance
    return (asinh(h/(2*r))+asinh(h/(d+2*r)))/pi


def seed_needed_for_floor(shape, target):
    """Necessary value for uniform Eulerian cross-section strength on both plateaus."""
    if not isfinite(target) or target<0:
        raise ValueError("nonnegative finite target required")
    return target*exp(plateau_exponent(shape)*target)


def floor_upper(shape, alpha_seed):
    if not isfinite(alpha_seed) or alpha_seed<0:
        raise ValueError("nonnegative finite seed index required")
    lo,hi=0.,alpha_seed
    c=plateau_exponent(shape)
    for _ in range(64):
        m=(lo+hi)/2
        if m and log(m)+c*m>log(alpha_seed):
            hi=m
        else:
            lo=m
    return hi


def momentum_moments(aperture=.1, order=48):
    """Normalized p distribution: radial smooth bump centered at ±e_x, p≠0."""
    if not 0<aperture<1:
        raise ValueError("require positive angular aperture and no zero momentum")
    v,g=leggauss(order)
    t=(1+v)/2
    weights=g*t*t*np.exp(-1/(1-t*t))
    weights/=weights.sum()
    m2=float(weights@(aperture*t)**2)
    m4=float(weights@(aperture*t)**4)
    e=1+m2/3
    return dict(energy_moment=e, flux_fraction=1/e, parallel_stress_fraction=(1-m2/3+2*m4/15)/e,
                min_null_projection_over_rho_omega2=2*m4/(15*e))


def quadrature(shape, transverse=18, axial=110):
    """Nodes of q_+ and q_- and normalized energy weights; nothing point-sourced."""
    a,g=leggauss(transverse)
    x=a*shape.pulse/2
    f=g*np.exp(-4/(1-a*a)); f/=f.sum()
    y=a*shape.halfwidth
    k=g*np.exp(-1/(1-a*a)); k/=k.sum()
    s,w=leggauss(axial)
    h=shape.half_plateau
    t=(1+s)/2
    lo,hi=np.exp(-1/t),np.exp(-1/(1-t))
    caps=h+shape.taper*t
    z=np.r_[-caps,s*h,caps]
    cap=w*shape.taper/2*hi/(lo+hi)
    hz=np.r_[cap,w*h,cap]
    pos=np.stack(np.meshgrid(x,y,z,indexing="ij"),axis=-1).reshape(-1,3)
    wt=(f[:,None,None]*k[None,:,None]*hz[None,None,:]).ravel()
    return pos,wt


def bowen_york(r,j):
    """Flat trace-free point-momentum kernel, integrated against smooth j."""
    r,j=np.asarray(r),np.asarray(j)
    radius=np.linalg.norm(r,axis=-1)
    if np.any(radius==0):
        raise ValueError("quadrature probes must not coincide with a node")
    n=r/radius[...,None]
    s=n@j
    prod=n[..., :,None]*n[...,None,:]
    return (3/(2*radius**2))[...,None,None]*(j[:,None]*n[...,None,:]
        +n[..., :,None]*j[None,:]-(np.eye(3)-prod)*s[...,None,None])


def probe(shape, source, at, alpha_seed=1.5):
    """Evaluate exact continuum operators at vacuum points by smooth quadrature."""
    if not isfinite(alpha_seed) or alpha_seed<0:
        raise ValueError("finite nonnegative seed index required")
    x=np.asarray(at,dtype=float)
    if x.shape!=(3,) or not np.isfinite(x).all():
        raise ValueError("three finite probe coordinates required")
    offset=np.array([-shape.xcenter,shape.impact/2,0.])
    pos,w=source
    V=momentum_moments()["flux_fraction"]
    a=np.zeros((3,3))
    u=0.
    for sign in (-1,1):
        if abs(x[2])<shape.length/2 and np.linalg.norm((x-sign*offset)[:2])<=shape.radius:
            raise ValueError("probe must be outside the matter bounding discs")
        r=x-pos-sign*offset
        u+=float(w@(1/np.linalg.norm(r,axis=-1)))/2
        a+=np.einsum("k,kij->ij",w,bowen_york(r,np.array([V*sign,0.,0.])))
    jz=-shape.impact*V*float(w.sum())*alpha_seed/(4*pi)
    return u,a*(alpha_seed/(4*pi)),jz
