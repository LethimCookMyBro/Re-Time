"""Causal dependence on a full Kerr exterior Cauchy cut, in units M=1."""
from math import cos, isfinite, log1p, pi, sin, sqrt

import numpy as np

from incoming_kerr_gate import trace
from kerr_packet_gate import Kerr


def _cut(a, r0, r):
    if not (all(map(isfinite, (a,r0,r))) and abs(a)<1):
        raise ValueError("require finite coordinates and subextremal Kerr")
    k=Kerr(abs(a)) if a else None
    if not (r >= r0 > (k.rp if k else 2.)):
        raise ValueError("need r >= exterior cut > r_plus")
    return k


def _pole_time(k, r0, r):
    d=r-r0
    if k is None:
        return d+2*log1p(d/(r0-2))
    # Keep both cancellations out of the tortoise difference, including a→1.
    x,y=r0-k.rp,r0-k.rm
    return d+2*log1p(d/y)+(k.S(k.rp)/k.gap)*log1p((d/(y+d))*(k.gap/x))


def polar_jacobian_floor(a, r0):
    """Uniform fixed-r lower bound for the outward null-normal angular map."""
    _cut(a,r0,r0)
    s=abs(a)/r0
    return cos(s)-s**4/12


def front_labels(a,r0,r,labels,steps=96):
    """Sample the outgoing t=0 cut wavefront by northern launch angles."""
    b=np.asarray(labels,dtype=float)
    k=_cut(a,r0,r)
    if not (b.ndim==1 and b.size and np.all((0<=b)&(b<=pi/2))
            and isinstance(steps,int) and steps>=32):
        raise ValueError("ordered radii, northern labels, and steps >= 32 required")
    pole=_pole_time(k,r0,r)
    if k is None:
        return dict(theta=b.copy(),t=pole+np.zeros_like(b),polar_jac=np.ones_like(b),
                    dt_dtheta=np.zeros_like(b),dt_dr=r/(r-2)+np.zeros_like(b),
                    advance_from_pole=np.zeros_like(b))
    # Kerr reverses both t and phi. Use the verified backwards ingoing atlas
    # once; outgoing BL t = difference(r_star) - backwards ingoing v.
    th,p,J,v=trace(k,r0,[r],b,steps=steps)[0][[0,1,2,4]]
    S,D=k.S(r),k.delta(r)
    radial=np.sqrt(S*S-k.a*k.a*D*np.sin(b)**2)/D
    return dict(theta=th,t=pole-v,polar_jac=J,dt_dtheta=-k.a*p,dt_dr=radial,
                advance_from_pole=v)


def station_front(a,r0,r,theta,steps=96,clock="static"):
    """First exit of the common Kerr prediction at a named r,theta station."""
    k=_cut(a,r0,r)
    if not (r>r0 and isfinite(theta) and 0<=theta<=pi and clock in {"static","zamo"}):
        raise ValueError("require a station strictly beyond the cut and a named clock")
    north=theta<=pi/2
    th=theta if north else pi-theta
    b=th
    low,high=0.,pi/2
    for _ in range(16):
        row={name:float(v[0]) for name,v in front_labels(a,r0,r,[b],steps).items()}
        error=row["theta"]-th
        if abs(error)<3e-14:
            break
        if error<0: low=b
        else: high=b
        guess=b-error/row["polar_jac"]
        b=guess if low<guess<high else (low+high)/2
    else:
        raise ValueError("angular inverse did not converge")
    sig=r*r+a*a*cos(theta)**2
    delta=k.delta(r) if k else (r-2)*r
    area=(r*r+a*a)**2-a*a*delta*sin(theta)**2
    if clock=="static":
        redshift=1-2*r/sig
        if redshift<=0:
            raise ValueError("static clock is not timelike; choose zamo")
        omega=0.
    else:
        redshift=sig*delta/area
        omega=2*a*r/area
    row["theta"]=theta
    row["b"]=b if north else pi-b
    row["dt_dtheta"]*=1 if north else -1
    row.update(tau=row["t"]*sqrt(redshift),clock=clock,omega=omega)
    return row
