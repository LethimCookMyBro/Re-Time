"""Canonical axial mouth certificate and passive ambient controls, units r_e=1."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mmp_static_gate import line_lengths
from mmp_neutral_readout import scales


def mouth(r,l,q,S,gm=1.):
    """Eqs. (7.18),(7.19),(7.25),(9.2), S=m_S^2, oriented positive zero vector."""
    a = l*(l+1)
    b = a-2
    if not (l>=2 and q>=2 and S>0 and r>=1 and 0<gm<=1):
        raise ValueError("outside canonical RN mouth domain")
    N = 1-2*gm/r+1/r**2
    hats = np.array([[a*r-6*gm+4/r,-2.,a*S/q],
                     [-2*b,a*r+4/r,a*S*(r-2/(q*r))],
                     [b/q,r-2/(q*r),S*(r+a/(q*q*r))]])
    s = np.array([-math.sqrt(b),-1.,math.sqrt(a*S)])
    u = np.array([(2+a/q)*S/(math.sqrt(b)*r),S,math.sqrt(a*S)])
    V = N/r**3*(s[:,None]*hats)/s[None,:]
    d1 = np.array([-N*u[0]/r,0.,0.])
    d2 = np.array([N*u[0]/r**2*(2*N-r*(2*gm/r**2-2/r**3)),0.,0.])
    return V,u,d1,d2,N


def form_test(a,b,l,q,S,n=128):
    """Independent quadrature of the raw and ground-state-transformed forms."""
    x,w = leggauss(n)
    raw = pos = 0.
    for t,v in zip(x,w):
        r = a+(b-a)*(1+t)/2
        V,u,du,_,N = mouth(r,l,q,S,.99)
        # Nonvanishing endpoints deliberately exercise the reference conormal.
        f = np.array([.7+1/r,.2-.4/r,.9+.03*r])
        df = N*np.array([-1/r**2,.4/r**2,.03])
        z = u*f
        dz = du*f+u*df
        raw += v*(dz@dz+z@V@z)/N
        pair = np.triu(-V*u[:,None]*u[None,:]*(f[:,None]-f[None,:])**2,1)
        pos += v*(sum((u*df)**2)+pair.sum())/N
    def edge(r):
        _,u,du,_,_ = mouth(r,l,q,S,.99)
        f = np.array([.7+1/r,.2-.4/r,.9+.03*r])
        return float((u*du)@(f*f))
    return raw*(b-a)/2,pos*(b-a)/2,edge(b)-edge(a)


def dtn(s,L):
    """Outward derivative DtN for a single massless scalar line."""
    if s == 0:
        return np.array([[1.,-1.],[-1.,1.]])/L
    z = np.exp(-s*L)
    den = -np.expm1(-2*s*L)
    return s*np.array([[1+z*z,-2*z],[-2*z,1+z*z]])/den


def dipole(nu,n=64,rb=0.):
    """d=1; speed and magnetic inductance per open dipole path, clipping both mouth spheres."""
    nu=np.atleast_1d(nu)[:,None]
    if not np.all((0<nu)&(nu<2)) or not 0<=rb<.5:
        raise ValueError("invalid dipole line or release radius")
    lo=np.arcsin(np.sqrt(nu/2))
    def geom(m):
        sh=nu/(2*np.sin(m))
        ch=np.sqrt(1-sh**2)
        dh=-sh/np.tan(m)/ch
        u=2*sh*ch
        du=2*(1-2*sh**2)*dh
        z=np.sin(2*m)/(2*u)
        rho=(np.sin(m)**2-sh**2)/u
        dz=(np.cos(2*m)-z*du)/u
        dr=(np.sin(2*m)-u*dh-rho*du)/u
        return z,rho,np.hypot(dz,dr)
    if rb:
        hi = np.full_like(lo,np.pi/2)
        for _ in range(46):
            mid=(lo+hi)/2
            z,rho,_=geom(mid)
            inside=np.hypot(z-.5,rho)<rb
            lo,hi=np.where(inside,mid,lo),np.where(inside,hi,mid)
        lo=(lo+hi)/2
    x,w=leggauss(n)
    wid=np.pi/2-lo
    z,rho,dv=geom(lo+wid*(x+1)/2)
    rp,rm=np.hypot(z-.5,rho),np.hypot(z+.5,rho)
    B=np.hypot(rho*(rp**-3-rm**-3),(z-.5)/rp**3-(z+.5)/rm**3)
    return (wid[:,0]*(dv@w),wid[:,0]*((dv/(rho*rho*B))@w))


def quadrature(cut,n):
    x,w=leggauss(n)
    dy=(math.log(2)-math.log(cut))/2
    nu=np.exp(math.log(cut)+dy*(x+1))
    return nu,w*dy*nu


def ambient(l,cut,rb,n=128):
    nu,w=quadrature(cut,n)
    L,J=dipole(nu,n//2,rb)
    P=Legendre.basis(l)
    intp=P.integ()
    I=intp(1)-intp(1-nu)
    # E_B = pi A^2 d/g^2 times this dimensionless integral of I^2 J.
    return float(np.dot(w,I*I*J)),L,w*(2*l+1)/2*P(1-nu)**2


def closed_root(length,w,Nint,static):
    """Scalar equal-end benchmark with a specified signed, total static weight."""
    if static>=0:
        return None
    lo,hi=0.,math.sqrt(-static/Nint)
    for _ in range(70):
        s=(lo+hi)/2
        mid=static+s*s*Nint+2*np.dot(w,s*np.tanh(s*length/2))
        if mid<0:
            lo=s
        else:
            hi=s
    return (lo+hi)/2


def run():
    q,l,g=2**19,2,.3
    branch=scales(q,g,.2,.95)
    d,ell=branch["d_r_e"],branch["ell_r_e"]
    a=l*(l+1)
    alpha=g*g/(4*math.pi**2*q)
    S=alpha*q*q
    H=a*(a-2)+(a+2)*S
    W=-math.pi**2*alpha**2*S/(2*H)
    _,uc,_,_,_=mouth(1.,l,q,S)
    cuts=[]
    for rb in (d**.4,d**.5,d**.6):
        _,u,du,_,_=mouth(rb,l,q,S)
        k=-float(u@du)/float(uc@uc)
        cuts.append(dict(rb=rb,reference_two_ports=2*k,ratio_to_abs_throat=2*k/abs(W)))
    cut=2/q
    rratio=1/math.sqrt(d)
    ext,L,w=ambient(l,cut,rratio,128)
    extf,_,_=ambient(l,cut,rratio,256)
    L=d*L
    Nint=math.pi*ell
    frozen=closed_root(L,w,Nint,W)
    om=2/d**1.5
    t0=math.sqrt(-W/Nint)
    x,wm=quadrature(cut,128)
    pc=np.array([math.sqrt((2*k+1)/2)*Legendre.basis(k)(1-x) for k in (2,4)])
    A=(pc*(2*wm*frozen*np.tanh(frozen*L/2)))@pc.T
    trials=[dict(mouth_over_abs_throat=rel,root=closed_root(L,w,Nint,W+rel*abs(W)))
            for rel in (-1.,0.,1.,2.)]
    nu,w0=quadrature(1.e-11,200)
    L0= line_lengths(nu,64)
    w0*=2.5*Legendre.basis(2)(1-nu)**2
    logtest=[]
    for k in (1.e-3,1.e-5,1.e-7):
        logtest.append(dict(kappa_d=k,unclipped=float(np.dot(w0,np.tanh(k*L0/2))/k),
                            cutoff=float(np.dot(w,np.tanh(k*L/d/2))/k)))
    even=np.ones(2)
    dc=float(sum(v*(even@dtn(0,length)@even) for length,v in zip(L,w)))
    return dict(q=q,l=l,g=g,alpha=alpha,S=S,d=d,ell=ell,throat_weight=W,
          mouth_form=form_test(1.1,6.,l,q,S),cut_loads=cuts,static_toroid=ext,
          static_toroid_fine=extf,toroid_cut_compare=[ambient(l,c,rratio)[0] for c in (.01,.001,cut)],
          raw_even_dc=dc,odd_dc=float(2*np.dot(w,1/L)),frozen_trials=trials,
          frozen_to_no_connector=frozen/t0,orbit_to_frozen_root=om/frozen,
          aperture_weight_rotating=float(sum(w[om*L>1])),
          projected_dynamic_l2_l4=float(A[0,1]/math.sqrt(A[0,0]*A[1,1])),
          tail=logtest,tail_expected_log_slope=2.5*(2+math.asinh(math.sqrt(3))/math.sqrt(3))/2)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    text=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    print(text,flush=True)
    a.output.write_text(text,encoding="utf-8")
