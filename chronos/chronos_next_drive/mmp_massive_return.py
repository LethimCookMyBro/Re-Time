from __future__ import annotations

import argparse
from functools import lru_cache
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mmp_static_gate import line_lengths


@lru_cache
def gauss(n):
    return np.polynomial.legendre.leggauss(n)


def dipole_arc(nu, d, rb):
    """Clip the D.19--D.21 point-dipole line at both radial release surfaces."""
    if not (0 < nu <= 2 and 0 <= rb < d/2):
        raise ValueError("invalid dipole line or radius")
    if nu == 2:
        return d-2*rb
    lower, upper = math.asin(math.sqrt(nu/2)), math.pi/2

    def geometry(u):
        sh = nu/(2*np.sin(u))
        ch = np.sqrt(1-sh**2)
        dh = -sh/np.tan(u)/ch
        den = 2*sh*ch
        dd = 2*(1-2*sh**2)*dh
        z = np.sin(2*u)/(2*den)
        r = (np.sin(u)**2-sh**2)/den
        speed = np.hypot((np.cos(2*u)-z*dd)/den,
                         (np.sin(2*u)-den*dh-r*dd)/den)
        return np.hypot(z-.5, r), speed

    if not 0 <= rb < d*geometry(upper)[0]:
        raise ValueError("release spheres intersect the dipole midpoint")
    lo, hi = lower, upper
    for _ in range(53):
        mid = (lo+hi)/2
        if d*geometry(mid)[0] < rb:
            lo = mid
        else:
            hi = mid
    x, w = gauss(64)
    u = (lo+hi)/2
    return float(d*(upper-u)*np.dot(w, geometry(u+(x+1)*(upper-u)/2)[1]))


def profile(ell=256., d=160., rho=12., rb=12., nu=1.2, n=32):
    """In units r_e=1, return proper widths, effective cell lapse, open-port index."""
    if not (ell > math.hypot(rho, 1) and 0 < nu < 2 and 1 < rb < d/2 and n >= 8):
        raise ValueError("outside the chart")
    # shortcut: lapse continuous at AdS/RN splice, curvature not solved there.
    nc = math.hypot(rho, 1)/ell
    ri = nc/(1-nc)
    if ri >= rb-1:
        raise ValueError("inner RN radius must precede release radius")
    u = np.geomspace(ri, rb-1, n+1)
    sr = np.diff(u+np.log(u))
    xr = np.diff(u+2*np.log(u)-1/u)
    a = np.linspace(-math.atan(rho), math.atan(rho), 2*n+1)
    st = np.diff(np.arcsinh(np.tan(a)))
    xt = ell*np.diff(a)
    t = (np.arange(n)+.5)/n
    sb = np.full(n, rb/(3*n))
    nb = 1-(1+np.cos(math.pi*t))/(2*rb)
    xb = sb/nb
    se = dipole_arc(nu,d,rb)-2*sum(sb)
    if se <= 0:
        raise ValueError("release collars exhaust the dipole line")
    s = np.r_[sb[::-1],sr[::-1],st,sr,sb,se]
    x = np.r_[xb[::-1],xr[::-1],xt,xr,xb,se]
    return s, s/x, len(s)-1


def exponent(omega, s, lapse, mass):
    """Euclidean half trace for the transfer generator m sigma3 + xi/N sigma1."""
    xi = np.atleast_1d(omega)
    a, b, c, d = np.ones_like(xi), np.zeros_like(xi), np.zeros_like(xi), np.ones_like(xi)
    for z, w in zip(mass*s, s/lapse):
        f = xi*w
        h = np.hypot(z, f)
        ch = np.cosh(h)
        sh = np.sinh(h)/np.where(h > 0, h, 1.)
        # At h=0 the terms proportional to sh all vanish.
        pp, mm, off = ch+z*sh, ch-z*sh, f*sh
        a, b, c, d = pp*a+off*c, pp*b+off*d, off*a+mm*c, off*b+mm*d
    return np.arccosh(np.maximum(1., (a+d)/2))


def energy(s,lapse,mass,n=112,umax=40.):
    """AP ground-state winding relative to the Bloch average of the same profile."""
    length = np.sum(s/lapse)
    if not (np.all(s > 0) and np.all(lapse > 0) and 0 < umax <= 160 and 0 <= mass*np.sum(s) < 500):
        raise ValueError("invalid cells or exponent beyond tested double precision")
    u,w = gauss(n)
    g = exponent(umax/2*(1+u)/length,s,lapse,mass)
    return float(-umax*np.dot(w,np.log1p(np.exp(-g)))/(math.pi*length))


def stress(s,lapse,mass,i,step=1.e-4):
    # Local metric derivatives with the same periodic cover subtracted.
    v = np.ones_like(s)
    v[i] = math.exp(step)
    rho = (energy(s,lapse*v,mass)-energy(s,lapse/v,mass))/(2*step)
    p = -(energy(s*v,lapse,mass)-energy(s/v,lapse,mass))/(2*step)
    return np.asarray([rho,p])/(lapse[i]*s[i])


def scatter(s,lapse,mass,omega,lead_mass=None):
    ml = mass if lead_mass is None else lead_mass
    if not omega > ml >= 0:
        raise ValueError("need two propagating lead modes")
    t = np.eye(2,dtype=complex)
    for dz,dx in zip(mass*s, s/lapse):
        f = omega*dx
        h = np.sqrt(dz**2-f**2+0j)
        a = np.array([[1j*f,-1j*dz],[1j*dz,-1j*f]])
        t = (np.eye(2)*np.cosh(h)+a*(np.sinh(h)/h if h else 1.)) @ t
    k = math.sqrt((omega-ml)*(omega+ml))
    a,b = np.sqrt(np.array([omega+k,omega-k])/(2*k))
    v = np.array([[a,b],[b,a]])
    t = np.linalg.solve(v,t@v)
    return 1/t[1,1], -t[1,0]/t[1,1]


def packet(s,lapse,port,mass,n=4608,omega=.35,width=12.):
    """Compact initial packet, tagged with the periodic/antiperiodic seam difference."""
    edges = np.r_[0.,np.cumsum(s/lapse)]
    length, arc = edges[-1],edges[port]
    ext = length-arc
    dx = length/n
    i, j = round(.30*ext/dx), round((arc+.55*ext+3.)/dx)
    if not (width < i*dx and i < j < n) or not omega > mass:
        raise ValueError("packet must fit before the throat in a flat exterior port")
    x = dx*np.arange(n)
    cell = np.searchsorted(edges[1:],(x+arc+.45*ext)%length)
    angle = mass*lapse[cell]*dx/2
    c, d = np.cos(angle), -1j*np.sin(angle)
    # The local mass half-step commutes nowhere with transport; the shifts are exact.
    def half(a,b):
        return c*a+d*b,d*a+c*b

    k = math.sqrt((omega-mass)*(omega+mass))
    z = (x-i*dx)/width
    f = np.zeros(n,complex)
    mask = abs(z) < 1
    f[mask] = np.cos(math.pi*z[mask]/2)**4*np.exp(1j*k*width*z[mask])
    a = np.tile(f,(2,1))
    b = a*(mass/(omega+k))
    phase = np.array([1.,-1.])
    norm = float(np.sum(abs(a)**2+abs(b)**2))
    t = dx*np.arange(round((length+6*width)/dx)+1)
    remote, loop = np.zeros_like(t),np.zeros_like(t)
    for step in range(1,len(t)):
        a,b = half(a,b)
        a,b = np.roll(a,1,axis=1),np.roll(b,-1,axis=1)
        a[:,0] *= phase
        b[:,-1] *= phase
        a,b = half(a,b)
        remote[step] = abs((a[0,j]+a[1,j])/2)
        loop[step] = abs((a[0,i]-a[1,i])/2)
    edge = int(np.max(np.abs(np.flatnonzero(mask)-i)))
    front_b,front_a = j-i-edge,n-edge
    return dict(dx=float(dx), length=float(length), front_b=float(t[front_b]),front_a=float(t[front_a]),
                peak_b=float(t[np.argmax(remote)]),peak_a=float(t[np.argmax(loop)]),
                max_before_b=float(np.max(remote[:front_b])),max_before_a=float(np.max(loop[:front_a])),
                peak_amp_b=float(max(remote)),peak_amp_a=float(max(loop)),
                norm_rel=float(np.sum(abs(a)**2+abs(b)**2)/norm-1))


def branch_gate(ell,omega,g=1.,fraction=.1):
    """Only a necessary throat-gap screen, using the massless Eq. (5.47) branch."""
    if not (ell > 0 and omega > 0 and g > 0 and 0 < fraction <= 1):
        raise ValueError("invalid branch parameters")
    return dict(max_q_at_ell=math.floor(ell*g*g/(16*math.pi)),
                min_q_at_carrier=max(1,math.ceil((omega*ell/fraction)**2-1)),
                fraction=fraction,g=g)


def run():
    s,n,port = profile()
    l = float(np.sum(s/n))
    ref = math.pi/(6*l)
    samples = []
    for m in (0.,.01,.04,.08):
        e = energy(s,n,m)
        t,r = scatter(s[:port],n[:port],m,.35)
        tp,tm = [scatter(s[:port],n[:port],m,.35+d)[0] for d in (1.e-5,-1.e-5)]
        row = dict(mr_e=m,E=e,frac_AP=-e/ref,uniform_bound=-energy(np.array([sum(s)]),np.array([sum(s)/l]),m)/ref,
                   core_rho_p=stress(s,n,m,port//2).tolist(),T=float(abs(t)**2),R=float(abs(r)**2),
                   Wigner_arc=float(np.angle(tp/tm)/2.e-5),packet=packet(s,n,port,m))
        print(m, row, flush=True)
        samples.append(row)
    scan, cutoff_delta = [], 0.
    for ell in (256.,1024.,4096.,16384.,65536.):
        for rho in (.75*math.sqrt(ell), 1.25*math.sqrt(ell)):
            u,v,_ = profile(ell=ell,rho=rho)
            length, proper = sum(u/v), sum(u)
            masses = (.25,.5,.75)
            en = [-energy(u,v,m) for m in masses]
            cutoff_delta = max(cutoff_delta,max(abs(-e/energy(u,v,m,n=144,umax=80.)-1) for e,m in zip(en,masses)))
            row = dict(ell=ell,rho=rho,L=float(length),S=float(proper),
                       scaled=[e*ell**2 for e in en],
                       amplitude_scaled=[e*ell**(1+2*m) for e,m in zip(en,masses)])
            print("scale",row,flush=True)
            scan.append(row)
    return dict(model="Prescribed free LLL only; relative winding and two phase-tagged closed-ring propagations.",
                optical=float(l),proper=float(sum(s)),arc=float(sum(s[:port]/n[:port])),
                clip=dipole_arc(1.2,160.,12.), full=float(160*line_lengths([1.2],64)[0]),
                cases=samples, scale=scan, cutoff_relative_diff=cutoff_delta,
                throat_gate=branch_gate(256.,.35), packet_refinement=packet(s,n,port,.08,n=9216))


if __name__ == "__main__":
    p=argparse.ArgumentParser(description="Massive free Dirac transport and winding on a prescribed MMP-style line.")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
