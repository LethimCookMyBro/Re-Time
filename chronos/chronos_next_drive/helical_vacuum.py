"""Station observables of the spacelike helical flat quotient (not a formation model)."""
from __future__ import annotations

import math

import numpy as np

from ori_ltb import quadrature

MINKOWSKI = 1/(1120*math.pi**4)  # sigma**8 times one-field canonical variance
SPECIES = (7, 8)                 # periodic, antiperiodic independent real scalars


def geometry(L, gap, *, limit=False):
    if not (math.isfinite(L) and L>0 and math.isfinite(gap) and 0<=gap<=L
            and (limit or gap>0)):
        raise ValueError("use 0 < L-Delta <= L for a spacelike quotient")
    u=gap/L
    return 1-u, math.sqrt(u*(2-u))*L


def spectrum(y, L, gap, sigma, twist):
    """sigma**3 A(y/sigma), as its four nonzero Frobenius components.

    gap=0 is only the one-sided numerical observable, not a field on the null quotient.
    """
    v,_=geometry(L,gap,limit=True)
    if not (math.isfinite(sigma) and sigma/L>=1e-12 and twist in (0.,.5)):
        raise ValueError("invalid proper-time smear or boundary sign")
    y=np.asarray(y,dtype=float)
    if np.any(~np.isfinite(y)) or np.any(y<0):
        raise ValueError("frequency must be nonnegative and finite")
    spacing=2*math.pi*sigma/L
    lower=np.ceil(-(2-gap/L)*y/spacing-twist)
    upper=np.floor((gap/L)*y/spacing-twist)
    n=np.maximum(0.,upper-lower+1)
    center=spacing*((lower+upper)/2+twist)+v*y
    first=n*center
    second=n*(center**2+(spacing**2/12)*(n**2-1))
    q=n*y*y
    return (sigma/(4*math.pi*L))*np.stack((q,-math.sqrt(2)*y*first,second,(q-second)/math.sqrt(2)),axis=-1)


def _grid(L,gap,sigma,twist,n,cutoff):
    marks=[0.,cutoff,*np.arange(1.,cutoff)]
    for base in (gap,2*L-gap):
        if base==0:
            continue
        d=2*math.pi*sigma/base
        for i in np.arange(int(cutoff/d)+1):
            p=d*(i+twist)
            if 0<p<cutoff: marks.append(p)
    marks=np.unique(marks)
    if len(marks)>5000:
        raise ValueError("too many thresholds for direct quadrature; use the analytic envelope")
    x,w=quadrature(n)
    span=np.diff(marks)[:,None]
    return ((marks[:-1,None]+span*x).ravel(),(span*w).ravel())


def variance(L,gap,sigma,twist,order=8,cutoff=8.):
    """Dimensionless Gaussian proper-time-smeared connected variance, with finite cut."""
    if order<3 or not 4<=cutoff<=12:
        raise ValueError("invalid Gauss rule or cutoff")
    geometry(L,gap,limit=True)
    if not (math.isfinite(sigma) and sigma/L>=1e-12 and twist in (0.,.5)):
        raise ValueError("invalid proper-time smear or boundary sign")
    x,w=_grid(L,gap,sigma,twist,order,cutoff)
    A=spectrum(x,L,gap,sigma,twist)*w[:,None]
    total=0.
    for i in range(0,len(x),192):
        K=np.exp(-(x[i:i+192,None]+x[None,:])**2)
        total+=float(np.sum(A[i:i+192]*(K@A)))
    return total/2


def _int(p,q):
    return math.factorial(p)*math.factorial(q)*math.gamma((p+q+2)/2)/(2*math.factorial(p+q+1))


def envelope(L,sigma,cutoff=8.):
    """Analytic difference bound from BV lattice integration and Gaussian tail."""
    d=2*math.pi*sigma/L
    a=math.sqrt(4/3)/(4*math.pi**2)
    b=math.sqrt(54)*d/(8*math.pi**2)
    exp=math.exp(-cutoff**2)
    tail2=cutoff*exp/2+math.sqrt(math.pi)*math.erfc(cutoff)/4
    tail3=(cutoff**2+1)*exp/2
    return dict(relative_to_flat=(a*b*_int(3,2)+.5*b*b*_int(2,2))/MINKOWSKI,
                cutoff_absolute=(a*tail3+b*tail2)*(a/2+b*math.sqrt(math.pi)/4))


def zero_mode(L,gap,sigma):
    v,_=geometry(L,gap,limit=True)
    return (sigma/L)**2*(1.5+v*v+1.5*v**4)/(960*math.pi**2)


def line_wightman(L,gap,eta,twist):
    """W(-i eta) on the lab line, including the one-sided limit, eta>0."""
    geometry(L,gap,limit=True)
    if not (math.isfinite(eta) and eta>0 and twist in (0.,.5)):
        raise ValueError("invalid imaginary regulator or twist")
    n=1. if twist==0. else .5
    total=1. if twist==0. else 0.
    for base in (gap,2*L-gap):
        if base>0:
            x=2*math.pi*eta/base
            total+=math.exp(-n*x)/(-math.expm1(-x))
    return total/(4*math.pi*L*eta)


def antiperiodic_transverse_limit(L,eta):
    """One-sided W_yy(-i eta) for the antiperiodic field on the same lab line."""
    if not (math.isfinite(eta) and eta>0 and math.isfinite(L) and L>0):
        raise ValueError("invalid imaginary regulator or length")
    beta=math.pi/L
    x=beta*eta
    q=math.exp(-x)
    return beta*math.exp(-x/2)*(1+q)/(4*math.pi*L*eta**2*math.expm1(-x)**2)


def casimir(L,gap,mass=0.,order=40,cutoff=42.):
    """Rest/lab 00 and compact pressure matching the 7+8 free-field state.

    Nonzero mass uses the compactified Euclidean determinant with Minkowski removed.
    """
    v,ell=geometry(L,gap)
    if not (math.isfinite(mass) and mass>=0 and order>=8 and 20<cutoff<=80):
        raise ValueError("invalid mass or quadrature")
    z=ell*mass
    if mass==0:
        return dict(ell=ell,rho_rest=0.,p_compact=0.,rho_station=0.,
                    wick_sum=1/(4*ell**2),sectors=[-math.pi**2/(90*ell**4),7*math.pi**2/(720*ell**4)])
    x,w=quadrature(order)
    cuts=[0.,min(z,1.),min(8*z,1.),.03,.1,.3,1.,3.,8.,18.,cutoff]
    cuts=sorted(set(cuts))
    # Never subtract two already-large boosted tensors to obtain the mixed result.
    F,D=0.,0.
    for a,b in zip(cuts,cuts[1:]):
        y=a+(b-a)*x
        e=np.hypot(y,z)
        q=np.exp(-e)
        # Subtract the exactly cancelling massless mixture before quadrature.
        # z²/(e+y) avoids loss of the small e-y under detuning.
        q0=np.exp(-y)
        diff=-q0*np.expm1(-z*z/(e+y))
        change=7*np.log1p(diff/(-np.expm1(-y)))+8*np.log1p(-diff/(1+q0))
        F+=float(((y*y)*change)@((b-a)*w))
        D+=float(((y*y*z*z/e)*(7*q/(-np.expm1(-e))-8*q/(1+q)))@((b-a)*w))
    f=F/(2*math.pi**2)
    p=3*f-D/(2*math.pi**2)
    rho,P=f/ell**4,p/ell**4
    return dict(ell=ell,rho_rest=rho,p_compact=P,rho_station=(rho+v*v*P)*(L/ell)**2)


def echoes(L,gap,t,source_width,twist):
    """Image-only retarded scalar response to a fixed smooth pulse, at the source clock."""
    geometry(L,gap)
    if not all(math.isfinite(p) for p in (t,source_width)) or source_width<=0 or twist not in (0.,.5):
        raise ValueError("invalid pulse or twist")
    total=0.
    for lag in (gap,2*L-gap):
        if t/lag>1e7:
            raise ValueError("use the asymptotic rather than enumerating so many echoes")
        n=np.arange(1,max(0,int(t/lag))+1)
        u=(t-lag*n)/source_width
        sign=1 if twist==0 else 1-2*(n%2)
        s=np.clip(u,1e-6,1-1e-6)
        source=np.where((u>0)&(u<1),np.exp(4-1/(s*(1-s))),0.)
        total+=float(np.sum(sign*source/n))
    return total/(4*math.pi*L)
