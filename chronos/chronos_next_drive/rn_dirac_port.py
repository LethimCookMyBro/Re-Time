"""Spherical RN/BR test-Dirac loads in an explicitly leading matched geometry."""
import math

import numpy as np


def spherical_modes(p):
    """Same surface-normal flux norm as the bispherical finite-volume variables."""
    q,m,b=p['q'],p['m'],p['b']
    def angle(theta):
        return 2*np.arctan2(np.sin(theta/2),math.tanh(b/2)*np.cos(theta/2))
    edges=p['theta_edges']
    theta=(edges[1:]+edges[:-1])/2
    a=angle(theta); h=np.diff(a); weights=np.diff(angle(edges))
    f=m*np.log(np.tan(a/2))+q*np.log(np.cos(a/2))
    d=np.diff(f); u=abs(d)
    rate=np.divide(u,-np.expm1(-u),out=np.ones_like(u),where=u>0)/h
    Q=np.zeros((len(a)-1,len(a)));j=np.arange(len(a)-1)
    Q[j,j]=-rate*np.exp(np.minimum(d,0))*np.sqrt(h/weights[:-1])
    Q[j,j+1]=rate*np.exp(-np.maximum(d,0))*np.sqrt(h/weights[1:])
    U,g,vt=np.linalg.svd(Q,full_matrices=True)
    z=vt[-1]*np.sign(vt[-1] @ np.exp(f-f.max()))
    k=np.arange(len(g),0,-1)
    ap=q*.5*np.cosh(b/2)*(1-np.cos(theta))/np.hypot(np.sinh(b/2),np.sin(theta/2))
    return dict(u=U,V=vt[:-1],z=z,lam=np.sqrt(k*(q+k)),angular_grid_gap=float(g[-1]),
                zero_mode_overlap=float(abs(z@p['z'])**2),
                monopole_gauge_error=float(np.max(abs(ap/q-np.sin(a/2)**2))))


def profile(b,a,ell,overlap=1.,steps=64):
    """Set exterior mouth lapse to 1 at r_b, in exterior Killing time (d=1)."""
    if not all(map(math.isfinite,(b,a,ell,overlap))) or not (2<=b<=20 and 0<a<ell and overlap>0 and steps>=4):
        raise ValueError('invalid overlap or geometry')
    rb=.5/math.sinh(b); nb=1-a/rb
    rho0=overlap*math.sqrt(ell/a)
    s0=math.asinh(rho0)
    lapse_m=nb*a/ell*math.cosh(s0)
    if not (nb>.9 and rho0>=5 and 0<lapse_m<.15):
        raise ValueError('require a weak outer cut and an inner RN–BR overlap')
    rho_m=lapse_m/(1-lapse_m)
    z=np.linspace(math.log(rho_m),math.log(rb/a-1),steps+1)
    s=np.linspace(0,s0,steps+1)
    xr=nb*a*(2*np.sinh(z)+2*z)
    xb=ell*np.arctan(np.sinh(s))
    dz,dr=np.diff(z),np.diff(xr); ds,dx=np.diff(s),np.diff(xb)
    length=np.r_[dr[::-1],dx[::-1],dx,dr]
    return dict(ds=np.r_[dz[::-1],ds[::-1],ds,dz],dx=length,
                rb=rb,rho0=rho0,rho_m=rho_m,optical_depth=float(length.sum()),
                rn_one_way=float(xr[-1]-xr[0]),br_through=float(2*xb[-1]),max_h=max(ell,rb,nb*a*(rho_m+2+1/rho_m)))


def finite_load(lam,E,ds,dx,peak_h=None):
    """Reflection r from the far end, -r from the near end, and through amplitude t."""
    lam=np.asarray(lam,dtype=float);ds=np.asarray(ds,dtype=float);dx=np.asarray(dx,dtype=float)
    E=complex(E)
    if (not np.isfinite(E) or E.imag<0 or (E.imag and E.real)
        or lam.ndim!=1 or not lam.size or not np.all(np.isfinite(lam)&(lam>0))
        or ds.shape!=dx.shape or ds.ndim!=1 or not ds.size
        or not np.all(np.isfinite(ds)&(ds>0)&np.isfinite(dx)&(dx>0))
        or not np.array_equal(ds,ds[::-1]) or not np.array_equal(dx,dx[::-1])):
        raise ValueError('positive mirror-symmetric collar and real E or iκ required')
    max_h=float(np.max(dx/ds)) if peak_h is None else peak_h
    if not math.isfinite(max_h) or max_h<np.max(dx/ds) or abs(E.real)*max_h>=lam.min():
        raise ValueError('require certified strictly subgap real energy')
    w=np.zeros(lam.size,complex); log_t=w.copy()
    for h,l in zip(ds,dx):
        o=E*l/h
        k=np.sqrt(lam**2-o**2)
        C=(1+np.exp(-2*k*h))/2
        S=-np.expm1(-2*k*h)/(2*k)
        den=lam*S*w+C-1j*o*S
        w=((C+1j*o*S)*w+lam*S)/den
        log_t-=k*h+np.log(den)
    p=np.sqrt(lam**2-(abs(E.real)*max_h)**2)*math.fsum(ds)
    log_bound=math.log(2)-np.logaddexp(p,-p)
    if np.any(log_t.real>log_bound+64*np.finfo(float).eps*np.maximum(1,abs(log_bound))) or np.any(abs(w)**2+np.exp(2*log_t.real)>1+3e-12):
        raise ArithmeticError('collar transmission bound or passivity failed')
    return w,np.exp(log_t),log_t.real,log_bound


def ports(modes,collar,E):
    r,t,_,_=finite_load(modes['lam'],E,collar['ds'],collar['dx'],collar['max_h'])
    return modes['u'],modes['V'],modes['z'],r,t,float(min(modes['lam'])/collar['max_h'])
