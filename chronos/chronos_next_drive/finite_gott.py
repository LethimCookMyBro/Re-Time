"""Finite incoming null-ribbon screen, with an independent closed flat NG source."""
from functools import lru_cache
from math import atan, cos, hypot, isfinite, pi, sin, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.polynomial import polyder, polyval


def gott_index(gmu, gamma):
    if not (0 < gmu < 1/8 and isfinite(gamma) and gamma >= 1):
        raise ValueError("weak tension on the principal deficit branch and finite gamma>=1 required")
    return gamma*sin(4*pi*gmu)


def necessary_alpha(effective_length, gap):
    """Lower bound for compact Penrose boundary on the incoming shock sheets."""
    if not (0 < effective_length < float("inf") and 0 <= gap < float("inf")):
        raise ValueError("positive finite effective length and nonnegative gap required")
    q=gap/effective_length
    return hypot(1,q)+q


def slab_width(separation, alpha):
    """Full transverse width of infinite equal strips' noncompact slab."""
    if not (0 < separation < float("inf") and 1 < alpha < float("inf")):
        raise ValueError("positive separation and supercritical alpha required")
    return separation/sqrt((1-1/alpha)*(1+1/alpha))


def line_impulse(length, distance, alpha):
    """Midplane |dΦ/dy| relative to the infinite line, and Φ_yy, outside a thin finite line."""
    if not (0<length<float("inf") and 0<distance<float("inf") and 0<alpha<float("inf")):
        raise ValueError("positive finite length, distance and source strength required")
    a=length/2
    return 2/pi*atan(a/distance), (4*alpha/pi)*a/(distance*distance+a*a)


def symmetric_route(separation,gmu,gamma):
    """Ori/Gott t=0 witness: infimum x half-span and unwrapped seam distance."""
    q=gott_index(gmu,gamma)
    if not(0<separation<float("inf") and q>1):
        raise ValueError("strictly supercritical infinite string pair required")
    angle=4*pi*gmu
    beta=sqrt((1-1/gamma)*(1+1/gamma))
    x=separation*q*(beta+cos(angle))/(2*(q-1)*(q+1))
    return x,q*x-separation*cos(angle)/2


def closed_ng(length, separation, gamma, time):
    """Constant midpoint state on each temporal-gauge d'Alembert segment.

    Returns dσ lengths, midpoints, velocities and tangents; μ dσ is energy.
    The rectangle has two fast sides and two closure sides, not truncated strings.
    """
    if not (all(map(isfinite,(length,separation,gamma,time))) and length>0 and separation>0 and gamma>=1):
        raise ValueError("finite positive geometry and gamma>=1 required")
    fast=gamma*length
    beta=sqrt((1-1/gamma)*(1+1/gamma))
    sizes=np.array([fast,separation,fast,separation])
    ends=np.r_[0.,np.cumsum(sizes)]
    pos=np.array([0.,-separation/2,-length/2])
    v=np.array([[beta,0,0],[0,0,0],[-beta,0,0],[0,0,0]])
    d=np.array([[0,0,1/gamma],[0,1,0],[0,0,-1/gamma],[0,-1,0]])
    period=float(ends[-1])
    time%=period
    cuts=np.unique(np.r_[0.,(ends[:-1]+time)%period,(ends[:-1]-time)%period,period])
    ds=np.diff(cuts)
    ds=ds[ds>np.finfo(float).eps*period]
    mid=((cuts[:-1]+cuts[1:])/2)[np.diff(cuts)>np.finfo(float).eps*period]
    def get(s, data):
        q=np.remainder(s,period)
        j=np.minimum(np.searchsorted(ends,q,side="right")-1,3)
        primitive=np.vstack((np.zeros((1,3)),np.cumsum(sizes[:,None]*data,axis=0)))
        return primitive[j]+(q-ends[j])[:,None]*data[j], data[j]
    A,a=get(mid-time,d-v)
    B,b=get(mid+time,d+v)
    return ds,pos+(A+B)/2,(b-a)/2,(a+b)/2


@lru_cache(maxsize=32)
def _gauss(n):
    return leggauss(n)


def ribbon(length,separation,width,taper,n,ny):
    """One positive compact ribbon; complex coordinate y+i z and dE/λ weights."""
    if not (0 < 2*width < separation and 0 < 2*taper < length and n>=4 and ny>=4):
        raise ValueError("require disjoint ribbons and bounded taper")
    x,w=_gauss(n)
    inner=length/2-taper
    z0=x*inner
    w0=w*inner
    # Symmetric smooth step: its integral over a taper of length s is s/2.
    s=(x+1)/2
    yend=inner+taper*s
    lower,upper=np.exp(-1/s),np.exp(-1/(1-s))
    wend=w*taper/2*upper/(lower+upper)
    z=np.r_[-yend,z0,yend]
    wz=np.r_[wend,w0,wend]
    h,v=_gauss(ny)
    wy=v*np.exp(-1/(1-h*h))
    wy/=wy.sum()
    return (separation/2+width*h[:,None]+1j*z).ravel(),(wy[:,None]*wz).ravel()


def point_control(alpha_length,a,degree=63):
    """EG off-axis map with preimages ±a; αL/π=4GE per incident beam."""
    if not (alpha_length>0 and 0<=a<1 and degree>=1):
        raise ValueError("positive energy, 0<=a<1 and positive degree required")
    n=np.arange(1,degree+1,2)
    c=np.zeros(degree+1)
    c[n]=(alpha_length/pi)*(1-a*a)*a**(n-1)/n
    return c


def inverse(c, points, seed=None):
    """Invert only for an enclosing branch; no boundary crossing inferred."""
    a=points/c[1] if seed is None else np.array(seed,copy=True)
    a=a/np.maximum(1.,np.abs(a)/.97)
    dc=polyder(c)
    for _ in range(30):
        diff=polyval(a,c)-points
        err=float(np.max(np.abs(diff)))
        if err<4e-14:
            return a
        step=diff/polyval(a,dc)
        factor=1.
        for _ in range(24):
            u=a-factor*step
            new=np.abs(polyval(u,c)-points)
            if np.max(np.abs(u))<1.-1e-9 and np.max(new)<err:
                a=u
                break
            factor/=2
        else:
            break
    raise ArithmeticError("enclosure/inverse not certified by the current iterate")


def flux(c, points, weights, normal_energy, theta, seed=None):
    """For symmetric reflected beams, solve Dirichlet flux by the disk Poisson kernel."""
    a=inverse(c,points,seed)
    w=np.exp(1j*theta)
    load=weights*(1-np.abs(a)**2)
    p=load@(1/np.abs(w[None,:]-a[:,None])**2)
    q=load@(1/np.abs(w[None,:]+a[:,None])**2)
    return p*normal_energy,q*normal_energy,a


def solve_boundary(alpha, points, weights, degree=63, seed=None):
    """Find an enclosing polynomial-map candidate, then verify off grid."""
    n=8*(degree+1)
    th=2*pi*np.arange(n)/n
    w=np.exp(1j*th)
    c=np.zeros(degree+1)
    c[1]=alpha*weights.sum()/pi
    if seed is not None:
        m=min(len(c),len(seed))
        c[:m]=seed[:m]
    a=None
    for i in range(140):
        p,q,a=flux(c,points,weights,alpha/pi,th,a)
        # Harmonic conjugate of log|g'|; the mean fixes the real scale.
        F=np.fft.fft(np.log(p*q)/2).real/n
        h=np.zeros(degree)
        h[0]=F[0]
        h[2::2]=2*F[2:degree:2]
        dc=np.fft.fft(np.exp(polyval(w,h))).real/n
        new=np.zeros_like(c)
        k=np.arange(1,degree+1,2)
        new[k]=dc[k-1]/k
        if np.amax(np.abs(new-c))<2e-12:
            return new,i+1
        c=.65*c+.35*new
    raise ArithmeticError("boundary iteration did not converge")


def diagnostics(c,alpha,points,weights,samples=1200):
    """Independent angular grid and source quadrature; nonvalidated PDE residual."""
    th=2*pi*(np.arange(samples)+.37)/samples
    p,q,a=flux(c,points,weights,alpha/pi,th)
    w=np.exp(1j*th)
    d=polyval(w,polyder(c))
    n=np.arange(len(c))
    lower=float(np.min(d.real)-pi/samples*(n*(n-1)@np.abs(c)))
    area=float(pi*(n@np.abs(c)**2))
    x=polyval(w,c)
    perim=float(2*pi*np.mean(np.abs(d)))
    return {"max_relative_flux_product_residual":float(np.max(np.abs(p*q/np.abs(d)**2-1))),
            "re_derivative_lower":lower, "max_source_preimage_radius":float(np.max(np.abs(a))),
            "area":area,"perimeter":perim,"y_span":float(np.ptp(x.real)),"z_span":float(np.ptp(x.imag))}


def box_clearance(c,length,separation,width,samples=2048):
    """Conservative sampled-curve distance lower bound for the whole source rectangle."""
    inverse(c,np.array([complex(separation/2)]))
    w=np.exp(2j*pi*np.arange(samples)/samples)
    a=polyval(w,c)
    dy=np.maximum(0.,np.abs(a.real-separation/2)-width)
    dz=np.maximum(0.,np.abs(a.imag)-length/2)
    speed=np.arange(len(c))@np.abs(c)
    return float(np.min(np.hypot(dy,dz))-pi/samples*speed)
