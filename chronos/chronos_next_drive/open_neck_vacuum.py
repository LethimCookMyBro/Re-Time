"""Absolute radial null vacuum stress inside an open ultrastatic product neck (a=1)."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np


def wall(z, d):
    """r' and r''; the smooth positive-curvature transition has no exact vacuum weld."""
    z = np.asarray(z, dtype=float)
    q = (d/np.where(z>0,z,1.))**4
    v = np.where(z>0,np.exp(-q),0.)
    return v, 4*q*v/np.where(z>0,z,1.)


def propagate(H,p,h):
    t = np.tanh(p*h)
    # tanh(ph)/p -> h also for the static massless mode.
    p,t=np.broadcast_arrays(p,t)
    v=np.divide(t,p,out=np.full_like(t,h,dtype=float),where=p!=0)
    if H is None:
        return 1/v
    return (H+p*t)/(1+H*v)


def impedances(ell, freq, d, cells=512, outer=120., xi=1/6):
    """Lower/upper half-line Dirichlet-to-Neumann data; endpoints bracket true infinity."""
    z=d*np.expm1(np.linspace(0,np.log1p(outer/d),cells+1))
    dz=np.diff(z)
    v,acc=wall(z,d)
    peak=d*(4/5)**.25
    rlo=1+np.r_[0., np.cumsum(dz*v[:-1])]
    rhi=1+np.r_[0., np.cumsum(dz*v[1:])]
    lo=np.zeros((len(ell),len(freq))); hi=None
    ang=ell[:,None]*(ell[:,None]+1); w2=freq[None,:]**2
    for j in range(cells-1,-1,-1):
        amin=min(acc[j],acc[j+1]); amax=max(acc[j],acc[j+1])
        if z[j]<peak<z[j+1]:
            amax=5*math.exp(-1.25)/peak
        lower=(ang+2*xi*(1-v[j+1]**2))/rhi[j+1]**2+(1-4*xi)*amin/rhi[j+1]
        upper=(ang+2*xi*(1-v[j]**2))/rlo[j]**2+(1-4*xi)*amax/rlo[j]
        lo=propagate(lo,np.sqrt(w2+lower),dz[j])
        hi=propagate(hi,np.sqrt(w2+upper),dz[j])
    return lo,hi


def product(x,X,y,Y):
    candidates=np.stack((x*y,x*Y,X*y,X*Y))
    return candidates.min(axis=0), candidates.max(axis=0)


def omitted(L,J,Z,xi):
    """Upper bound on absolute combined tails: union bound at ell>=J or zeta>=Z."""
    b=math.sqrt(2)*L
    e=math.exp(-b); s0=1/(1-e); s1=e*s0**2; s2=e*(1+e)*s0**3
    def corner(j,z):
        # Sum (2l+1) integral (l+1+w) exp[-b(l+1/2+w)] dw.
        A=j+1+z+1/b
        return math.exp(-b*(j+z))/b*((2*j+1)*A*s0+(2*A+2*j+1)*s1+2*s2)
    first=0 if xi else 1
    mu=math.sqrt(first*(first+1)+2*xi)
    tail=(2+4*xi)/(1-math.exp(-2*L*mu))*(corner(J,0)+corner(first,Z))
    if not xi:
        t=4*L
        tail+=2*math.exp(-t*Z)*(Z/t+1/t**2)/(1-math.exp(-t*Z))
    return tail/(4*math.pi**2)


def evaluate(L, d, cells=512, panels=160, outer=120., xi=1/6):
    """Enclose stress via monotonic DtN and interval panels (binary64, not directed rounding)."""
    if not (math.isfinite(L) and .25<=L<=32 and math.isfinite(d) and .1<=d<=10
            and xi in (0.,1/6) and cells>=16 and panels>=16 and 16<=outer<=1000):
        raise ValueError("outside the resolved dimensionless scan")
    J=math.ceil(18/L)+3; Z=18/L+3
    w=Z*np.linspace(0,1,panels+1)**2
    ell=np.arange(J); mu2=ell*(ell+1)+2*xi
    p=np.sqrt(w[None,:]**2+mu2[:,None])
    hl,hu=impedances(ell,w,d,cells,outer,xi)
    mu0=math.sqrt(2*xi)
    r0lo=(mu0-hu[0,0])/(mu0+hu[0,0]); r0hi=(mu0-hl[0,0])/(mu0+hl[0,0])
    s_low=s_high=s_est=0.
    if xi==0:
        # No single-reflection contribution to Tkk for the minimally coupled gapless mode.
        rl=(w[:-1]-hu[0,1:])/(w[:-1]+hu[0,1:])
        ru=(w[1:]-hl[0,:-1])/(w[1:]+hl[0,:-1])
        vl=np.where(rl*ru>0,np.minimum(rl*rl,ru*ru),0.)
        vu=np.maximum(rl*rl,ru*ru)
        den=np.expm1(4*L*w[:-1])+1-vu
        high_abs=np.minimum(1/(2*L),np.divide(2*w[1:]*vu,den,out=np.full_like(den,1/(2*L)),where=den>0))
        low_abs=2*w[:-1]*vl/(np.expm1(4*L*w[1:])+1-vl)
        h=(hu[0]+hl[0])/2
        v=((w-h)/(w+h))**2
        f=np.r_[-.5/(L+1/h[0]),-2*w[1:]*v[1:]/(np.expm1(4*L*w[1:])+1-v[1:])]
        s_low,s_high,s_est=[float(np.diff(w)@a)/(4*np.pi**2) for a in (-high_abs,-low_abs,(f[:-1]+f[1:])/2)]
        ell,mu2,p,hl,hu=ell[1:],mu2[1:],p[1:],hl[1:],hu[1:]
    pl,pu=p[:,:-1],p[:,1:]
    Rl=(pl-hu[:,1:])/(pl+hu[:,1:]); Ru=(pu-hl[:,:-1])/(pu+hl[:,:-1])
    q,Q=product(Rl,Ru,np.exp(-2*L*pu),np.exp(-2*L*pl))
    # Combine both derivatives and the improvement term before interval evaluation.
    A=((1-4*xi)*mu2[:,None]-4*xi*w**2)/p
    B=(mu2[:,None]+2*w**2)/p
    v,V=product(q,Q,B[:,:-1],B[:,1:])
    g,G=product(q/(1-q*q),Q/(1-Q*Q),A[:,1:]-V,A[:,:-1]-v)
    wt=(2*ell[:,None]+1)*np.diff(w)/(4*np.pi**2)
    tail=omitted(L,J,Z,xi)
    low=float(np.sum(wt*g))-tail+s_low
    high=float(np.sum(wt*G))+tail+s_high
    rr=(p-(hu+hl)/2)/(p+(hu+hl)/2)
    s=rr*np.exp(-2*p*L)
    integ=s*(A-s*B)/(1-s*s)
    estimate=float(np.sum(wt*(integ[:,:-1]+integ[:,1:])/2))+s_est
    asym=(mu0**1.5*math.exp(-2*mu0*L)*(r0lo+r0hi)/(48*math.pi**1.5*math.sqrt(L))
          if xi else -1/(192*L**2))
    return dict(L=L,flare_width=d,xi=xi,cells=cells,panels=panels,outer=outer,J=J,Z=Z,
                null_lower=low,null_estimate=estimate,null_upper=high,tail_abs=tail,
                minimal_s_wave_estimate=s_est if not xi else None,
                minimal_s_wave_bounds=[s_low-tail,s_high] if not xi else None,
                zero_reflection=[float(r0lo),float(r0hi)],long_limit_estimate=asym)


def scattering_length(d,n=8192,outer=400.):
    """Enclosure of aÂ² integral dz/rÂ² (a=1), including both bounds on the remaining tail."""
    z=d*np.expm1(np.linspace(0,np.log1p(outer/d),n+1))
    h=np.diff(z); v,_=wall(z,d)
    rlo=1+np.r_[0.,np.cumsum(h*v[:-1])]
    rhi=1+np.r_[0.,np.cumsum(h*v[1:])]
    return [float(np.sum(h/rhi[1:]**2)+1/rhi[-1]),
            float(np.sum(h/rlo[:-1]**2)+1/(v[-1]*rlo[-1]))]


def br_probe(q, D):
    """Minimal s-wave contribution relative to a homogeneous BR reference; a=1."""
    if q["xi"]!=0 or not q["L"]<D:
        raise ValueError("need the minimal field and a reference boundary beyond the patch")
    inv_lapse2=(2*D/math.pi)**2
    lo,hi=q["minimal_s_wave_bounds"]
    shift=1/(192*D**2)
    return dict(reference_half_strip=D, core_lapse=inv_lapse2**-.5,
                contribution_bounds=[inv_lapse2*(v+shift) for v in (lo,hi)],
                contribution_estimate=inv_lapse2*(q["minimal_s_wave_estimate"]+shift),
                critical_half_strip=[math.sqrt(-1/(192*v)) for v in (lo,hi)] if hi<0 else None)


def run():
    settings=[(.5,1.),(1.,.25),(1.,1.),(1.,4.),(2.,1.),(4.,.25),(4.,1.),
              (4.,4.),(8.,1.),(16.,1.),(32.,1.)]
    scan=[evaluate(L,d,512,180,xi=xi) for xi in (0.,1/6) for L,d in settings]
    for q in scan:
        if q["xi"]==0:
            length=scattering_length(q["flare_width"])
            leff=q["L"]+sum(length)/2
            gamma=-1/leff  # a=1, gamma=-2/integral(full line) dy/rÂ².
            q.update(scattering_length_bounds=length,far_gamma=gamma,
                     length_corrected_leading=-gamma**2/192,
                     minimal_required_F3=gamma/(4*math.pi),
                     minimal_required_lapse_squared3=-gamma/(12*math.pi))
    fine=evaluate(4.,1.,2048,720,480.,0.)
    return dict(br_swave_comparison=[br_probe(fine,D) for D in (5.,8.)],units="a=1; Tkk in hbar/a^4 for one real massless scalar; k=(1,1,0,0)",
                scan=scan,
                refinement=[evaluate(4.,1.,n,m,R,xi) for xi in (0.,1/6) for n,m,R in (
                    (256,100,60.),(512,180,120.),(1024,360,240.),(2048,720,480.))])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path)
    args=cli.parse_args()
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output: args.output.write_bytes(data.encode())
    else: print(data,end="")
