"""Minimal scalar RSET at the center of one open Bertotti-Robinson core (a=hbar=1)."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from open_neck_vacuum import product, propagate, wall

L, D = 4., 8.
H = 2*D/math.pi
N0 = 1/H
PREF = H**2/(8*math.pi**2)


def lapse(x):
    """Fixed smooth interpolation of the log lapse; N increases on this particular cap."""
    x = np.abs(np.asarray(x, dtype=float))
    u = np.clip((x-L)/2, 0, 1)
    f = np.exp(-1/np.maximum(u, 1e-10))
    g = np.exp(-1/np.maximum(1-u, 1e-10))
    return np.exp(g/(f+g)*np.log(N0/np.cos(np.minimum(x, 6.)/H)))


def load(angular, freq, cells, outer, reference):
    w2 = freq**2
    lo = np.zeros((len(angular), len(freq)))
    hi = None
    if reference:
        # l>0 fast solution at D is enclosed by all positive loads at D-eps.
        y = (D-L)*np.exp(np.linspace(0, math.log(.005/(D-L)), max(24, cells//3)+1))
        x = D-y
        v = (N0/np.sin(y/H))**2
        low, high = angular*v[:-1], angular*v[1:]
        dz = np.diff(x)
    else:
        z = np.expm1(np.linspace(0, math.log1p(outer), cells+1))
        dz = np.diff(z)
        v, acc = wall(z, 1.)
        rl = 1 + np.r_[0, np.cumsum(dz*v[:-1])]
        rh = 1 + np.r_[0, np.cumsum(dz*v[1:])]
        amin = np.minimum(acc[:-1], acc[1:])
        amax = np.maximum(acc[:-1], acc[1:])
        peak = .8**.25
        amax[(z[:-1]<peak)&(peak<z[1:])] = 5*math.exp(-1.25)/peak
        n = lapse(z+L)
        low = angular*(n[:-1]/rh[1:])**2 + amin/rh[1:]
        high = angular*(n[1:]/rl[:-1])**2 + amax/rl[:-1]
    for j in range(len(dz)-1, -1, -1):
        lo = propagate(lo, np.sqrt(w2+low[:, j, None]), dz[j])
        hi = propagate(hi, np.sqrt(w2+high[:, j, None]), dz[j])
    if reference:
        # The massless s wave requires the actual Dirichlet extension at both poles.
        h = np.divide(freq, np.tanh(freq*(D-L)), out=np.full_like(freq, 1/(D-L)), where=freq!=0)
        lo[angular[:,0]==0] = hi[angular[:,0]==0] = h
    return lo, hi


def rn_cap(s, end=3.):
    """Canonical coordinate from L; exact BR at 0 and extremal RN from end/2 on."""
    if not 0 < end <= H*math.sin((D-L)/H):
        raise ValueError("outside the ordered RN-tail construction")
    s = np.asarray(s, dtype=float)
    if not np.all(np.isfinite(s)) or np.any((s<0)|(s>=end)):
        raise ValueError("harmonic end is at spatial infinity")
    u = np.clip(2*s/end, 0, 1)
    f = np.exp(-1/np.maximum(u, 1e-10))
    g = np.exp(-1/np.maximum(1-u, 1e-10))
    chi = f/(f+g)
    br = N0/np.sin((D-L-s)/H)
    rn = 1/(end-s)
    return 1+chi*rn, br+chi*(rn-br)


def budget(end=3., cells=4096):
    """RN-cap load and source budgets; unit throat radius, one symmetric side."""
    if not isinstance(cells,int) or cells<1: raise ValueError("need positive cell count")
    s = np.linspace(0, end/2, cells+1)
    r, _ = rn_cap(s,end)
    I = [float(sum(np.diff(s)*v)) for v in (r[:-1]**3,r[1:]**3)]
    # Tkk(0) <= -C, all common-core points <= -C cos^2(x/H).
    C = H**2/192*((L+end)**-2-D**-2)
    cost = 4*math.pi*C*(L/2+H/4*math.sin(2*L/H))
    # High-redshift fixed-ratio limit: jump in N_y^2-N^2/a^2, lapse rescaled.
    cap_floor = 1/((H/(end/2))**2-1/math.cos(L/H)**2)
    b0, v0 = N0/math.cos(L/H), N0*math.tan(L/H)
    def length(c):
        return math.acos(v0/(c*b0))/math.sqrt((c*b0)**2-v0**2)
    left, right = 1., 2.
    while length(right)>end: right *= 2
    for _ in range(60):
        mid = (left+right)/2
        if length(mid)>end: left=mid
        else: right=mid
    return dict(end=end,harmonic_charge=1.,s_wave_center_negative_bound=C,
                core_flare_budget_lower_per_epsilon=cost,cap_weighted_volume_bounds=I,
                cap_negative_mean_required_times_Ga2=[1/(4*math.pi*i) for i in reversed(I)],
                scaled_cap_transverse_curvature_excess_floor=cap_floor,
                product_horn_c_lower=left,product_horn_transverse_excess_floor=left**2-1)


def rn_load(angular, freq, cells, end=3.):
    # Both r and B are nondecreasing; the unknown remainder has positive load.
    s = end*(-np.expm1(np.linspace(0, math.log(.003/end), cells+1)))
    r,b = rn_cap(s,end)
    lo = np.zeros((len(angular), len(freq)))
    hi = None
    for j in range(cells-1,-1,-1):
        h = s[j+1]-s[j]
        lo = propagate(lo, np.sqrt((r[j]**2*freq)**2+angular*b[j]**2), h)
        hi = propagate(hi, np.sqrt((r[j+1]**2*freq)**2+angular*b[j+1]**2), h)
    static = (angular==0) & (freq==0)
    lo[static] = hi[static] = 1/end
    return lo,hi


def core(angular, freq, cells, upper):
    x = np.linspace(0, L, cells+1)
    h = L/cells
    c, b, cp, e = 1., 0., 0., 1.
    for xx in (x[1:] if upper else x[:-1]):
        p = np.sqrt(freq**2+angular*(N0/math.cos(xx/H))**2)
        ch, sh = np.cosh(h*p), np.sinh(h*p)
        s = np.divide(sh, p, out=np.full_like(sh, h), where=p!=0)
        c, b, cp, e = ch*c+s*cp, ch*b+s*e, (p*sh)*c+ch*cp, (p*sh)*b+ch*e
    return c, b, cp, e


def tail(last, Z):
    """Bound on summed |delta m| including degeneracy and normalization."""
    t = math.sqrt(2)*L
    r = math.exp(-t/H)
    def corner(j, z):
        s0 = 1/(1-r)
        s1, s2 = r*s0**2, r*(1+r)*s0**3
        A = 1/t**2+(z+(j+.5)/H)/t
        return math.exp(-t*(z+j/H))*((2*j+1)*A*s0+(2*A+(2*j+1)/(H*t))*s1+2*s2/(H*t))
    k = min(Z, math.sqrt((last+1)*(last+2))/H)
    return 4*PREF*(corner(last+1, 0)+corner(0, Z))/(-math.expm1(-4*L*k)), k


def solve(cells=320, panels=240, last=18, Z=4., outer=120., end=None):
    if not (isinstance(cells,int) and 32<=cells<=6000 and isinstance(panels,int) and 16<=panels<=4000
            and isinstance(last,int) and 2<=last<=40 and 1<=Z<=10 and 16<=outer<=1000):
        raise ValueError("outside the resolved dimensionless fixture")
    ell = np.arange(last+1)[:,None]
    a = ell*(ell+1)
    w = Z*np.linspace(0, 1, panels+1)**2
    al, au = load(a, w, cells, outer, False) if end is None else rn_load(a, w, cells, end)
    bl, bu = load(a, w, cells, outer, True)
    matrices = [core(a, w, max(16,cells//5), up) for up in (False,True)]
    def center(mat, h):
        c,b,cp,e = mat
        return (cp+c*h)/(e+b*h)
    ml, mu = matrices
    zal, zau, zbl, zbu = center(ml,al), center(mu,au), center(ml,bl), center(mu,bu)
    def denom(m,h1,h2):
        _,b,_,e=m
        return (e+b*h1)*(e+b*h2)
    dn = denom(ml, al, bl)[:,:-1]; dx = denom(mu, au, bu)[:,1:]
    dl,du=product(al[:,:-1]-bu[:,1:], au[:,1:]-bl[:,:-1], 1/dx, 1/dn)
    iz = 1/(zau[:,1:]*zbu[:,1:]); iZ = 1/(zal[:,:-1]*zbl[:,:-1])
    t, T = np.minimum(1, w[:-1]**2*iz), np.minimum(1, w[1:]**2*iZ)
    ang, Ang = N0**2*a*iz, N0**2*a*iZ
    weight = PREF*(2*ell+1)*np.diff(w)
    tau, k = tail(last,Z)
    rows = {}
    def integrate(name, f,F, bound,ref=0.):
        lo, hi = product(dl,du,f,F)
        s, S = np.sum(lo*weight,axis=1), np.sum(hi*weight,axis=1)
        total = [float(sum(s))-bound+ref,float(sum(S))+bound+ref]
        rows[name] = dict(interval=total,finite_mode_intervals=np.stack((s,S),axis=1).tolist(),tail_abs=bound,
                          reference=ref)
    b0 = 1/(2880*math.pi**2)
    # Compute each contraction before integrating, retaining cancellations.
    integrate("null", t-1,T-1,tau)
    maxang = 1/math.tanh(k*L)**2
    integrate("rho", (t-1-Ang)/2,(T-1-ang)/2, tau*(1+maxang)/2, -b0)
    integrate("pr", (t-1+ang)/2,(T-1+Ang)/2, tau*max(1,maxang)/2, b0)
    integrate("pt", (1+t)/2,(1+T)/2, tau, b0)
    return dict(cells=cells,panels=panels,last_ell=last,zeta_max=Z,outer=outer,
                L=L,D=D,H=H,N0=N0,harmonic_RN_end=end,calculation="real-arithmetic bounds evaluated in binary64; no directed rounding",stress=rows)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path)
    args=cli.parse_args()
    out={label:[solve(n,p,end=end) for n,p in ((160,120),(480,360),(960,720))]
                     for label,end in (("original",None),("rn_tail",3.))}
    out["rn_budget"]=budget()
    data=json.dumps(out,indent=2,allow_nan=False)+"\n"
    if args.output: args.output.write_bytes(data.encode())
    else: print(data,end="")
