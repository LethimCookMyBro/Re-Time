"""One-ended charged Israel shell and a retarded scalar in its exterior collar."""
from dataclasses import dataclass
from math import cosh,sqrt

import numpy as np

from kerr_packet_gate import gauss


@dataclass(frozen=True)
class Shell:
    q: float = .8
    mass: float = .35  # rest mass; ADM mass is one

    def __post_init__(self):
        if not 0<self.q<1 or not 0<self.mass<self.rm:
            raise ValueError("require 0<m<r_- and strictly subextremal charge")

    @property
    def rp(self):
        return 1+sqrt(1-self.q**2)

    @property
    def rm(self):
        return self.q**2/self.rp

    @property
    def turn(self):
        return (self.q**2-self.mass**2)/(2*(1-self.mass))

    def F(self,r):
        return (r-self.rp)*(r-self.rm)/r**2

    def Fp(self,r):
        return 2*(r-self.q**2)/r**3

    def beta(self,r):
        return 1/self.mass-(self.mass**2+self.q**2)/(2*self.mass*r)

    def shell_v(self,r,order=92):
        # r=R_b+y² resolves the integrable speed zero at the turning point.
        def integrand(y):
            s=self.turn+y*y
            t=(1/self.mass-1)/s
            w=y*np.sqrt(t*(2+t*y*y))
            return 2/(np.sqrt(t*(2+t*y*y))*(self.beta(s)+w))
        return float(gauss(integrand,sqrt(max(0,r-self.turn)),sqrt(self.rp-self.turn),order))

    def obs_v(self,r):
        return .1+float(gauss(lambda s:1/(_speed(self,s)*(1+_speed(self,s))),r,self.rp,92))

    def shell_r(self,v):
        return _inverse(self.shell_v,v,self.turn,self.rp)


def _speed(k,r):
    return np.sqrt(1-k.F(r))


def _inverse(f,value,low,high):
    if not f(high)<=value<=f(low):
        raise ValueError("requested time is outside the monotone tracked arc")
    for _ in range(44):
        mid=(low+high)/2
        low,high=(mid,high) if f(mid)>value else (low,mid)
    return (low+high)/2


def shell_cutoff(k,r):
    """Time of latest shell encounter in the past of a pre-bounce observer event."""
    if not k.turn<r<k.rm or k.obs_v(r)>=k.shell_v(k.turn):
        raise ValueError("target must be below the inner root and before bounce")
    def arrival(R):
        return k.shell_v(R)+2*float(gauss(lambda s:1/k.F(s),R,r,80))
    hit=_inverse(arrival,k.obs_v(r),k.turn,r)
    return dict(r_target=r,r_shell_at_null_contact=hit,drive_v_threshold=k.shell_v(hit))


def shell_geometry(k):
    v0=.55
    r_end=.399
    v_end=k.obs_v(r_end)
    v_turn=k.shell_v(k.turn)
    r0=k.shell_r(v0)
    if not k.turn<r_end<k.rm or not k.shell_v(k.rm)<v0<k.obs_v(k.rm)<v_end<v_turn:
        raise ValueError("chosen pulse and observer fall outside certified pre-bounce diamond")
    gap_at_v0=k.rm-r0
    coef=(k.rp-r0)/(2*r0*r0)
    nmax=k.rm-gap_at_v0*np.exp(-coef*(v_end-v0))
    if not r_end>nmax or not k.obs_v(r_end)>k.shell_v(r_end):
        raise ValueError("observer must remain above causal future of the shell interaction")
    dt=float(gauss(lambda r:1/_speed(k,r),r_end,k.rm,80))
    # Below r_-<Q², the positive radial eigenvalue dominates and decreases in r.
    tidal=max(abs(-2/s**3+3*k.q*k.q/s**4) for s in (r_end,k.rm))
    return dict(r_outer=k.rp,r_inner=k.rm,r_turn=k.turn,v_shell_cross=k.shell_v(k.rm),v_bounce=v_turn,
                r_shell_at_drive=r0,r_shell_at_end=k.shell_r(v_end),
                v_drive=v0,v_cross=k.obs_v(k.rm),v_end=v_end,r_end=r_end,
                right_of_shell_future_lower=float(r_end-nmax),below_root_proper_interval=dt,
                tidal_component_bound=tidal,initially_comoving_short_jacobi_bound=cosh(sqrt(tidal)*dt)-1,
                **shell_cutoff(k,r_end))


def _bump(x):
    x=np.asarray(x)
    s=x*(1-x)
    out=np.zeros_like(x)
    mask=s>0
    out[mask]=np.exp(4-1/s[mask])
    return out


def collar_wave(k,geom,intervals=600,ticks=160,drive=.1):
    """Characteristic test scalar with compact interior source; no shell boundary data."""
    if intervals<80 or ticks<40 or not np.isfinite(drive):
        raise ValueError("invalid grid or source amplitude")
    v0,ve=geom['v_drive'],geom['v_end']
    x=np.linspace(geom['r_shell_at_drive'],k.rp,intervals+1)
    dx=x[1]-x[0]
    obs=_inverse(k.obs_v,v0,k.rm,k.rp)
    sol=np.array([x,np.ones_like(x),np.zeros_like(x)])
    vv=np.linspace(v0,ve,ticks+1)
    h=(ve-v0)/ticks

    def rhs(v,s):
        r,A,P=s
        f=k.Fp(r)
        src=drive*_bump((v-v0)/.025)*_bump((r-.65)/.25)
        g=.5*A*(f*P/r+r*src)
        integral=-.5*dx*np.r_[np.cumsum((g[1:]+g[:-1])[::-1])[::-1],0.]
        return np.array([k.F(r)/2,f*A/2,integral])

    def slope(r):
        w=_speed(k,r)
        return -w*(1+w)

    def sample(v,s,r):
        p=float(np.interp(r,s[0],s[2]))
        dr=float(np.interp(r,s[0],np.gradient(s[2],dx,edge_order=2)/s[1]))
        pv=float(np.interp(r,s[0],rhs(v,s)[2]))-.5*k.F(r)*dr
        phi_r=dr/r-p/(r*r)
        phi_v=pv/r
        w=_speed(k,r)
        u=phi_v/(1+w)-w*phi_r
        n=phi_v/(1+w)+phi_r
        return float(p/r),float(.5*(u*u+n*n)),float(phi_r),float(1+w)

    seen=[sample(v0,sol,obs)]
    for v in vv[:-1]:
        a=rhs(v,sol); b=rhs(v+h/2,sol+h*a/2)
        c=rhs(v+h/2,sol+h*b/2); d=rhs(v+h,sol+h*c)
        sol+=h*(a+2*b+2*c+d)/6
        a=slope(obs); b=slope(obs+h*a/2)
        c=slope(obs+h*b/2); d=slope(obs+h*c)
        obs+=h*(a+2*b+2*c+d)/6
        seen.append(sample(v+h,sol,obs))
    p,T,dr,dtaudv=np.asarray(seen).T
    return dict(at_launch=float(p[0]),at_inner=float(np.interp(geom['v_cross'],vv,p)),at_end=float(p[-1]),
                peak_proper_density=float(max(T)),at_inner_proper_density=float(np.interp(geom['v_cross'],vv,T)),
                proper_exposure=float(np.trapezoid(T*dtaudv,vv)),at_end_transverse_gradient=float(dr[-1]),
                endpoint_geodesic_error=float(abs(obs-geom['r_end'])),
                wave_exit_gap=float(obs-sol[0,0]), samples=ticks+1)
