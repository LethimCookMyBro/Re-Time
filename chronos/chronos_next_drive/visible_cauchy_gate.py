"""One-ended C-infinity Vaidya intake and two post-domain geometric controls."""
from dataclasses import dataclass
from math import exp, isfinite, log, log1p, sqrt

import numpy as np

from kerr_packet_gate import gauss


@dataclass(frozen=True)
class Intake:
    """Geometric v1=1; shift merely varies the initial incoming annulus."""
    final: float = .025
    shift: float = 0.

    def __post_init__(self):
        if not (0<self.final<1/32 and abs(self.shift)<=.02):
            raise ValueError("require the analytic subcritical envelope and monotone pulse")

    def mass(self,v):
        if v<=0:
            return 0.
        if v>=1:
            return self.final
        z=(v-.65)/.10
        h=v+self.shift*exp(1-1/(1-z*z)) if abs(z)<1 else v
        d=1/h-1/(1-h)
        if d>=0:
            y=exp(-d)
            return self.final*y/(1+y)
        return self.final/(1+exp(d))


def _rk(p,v,r,end,n):
    h=(end-v)/n
    def f(t,y): return .5-p.mass(t)/y
    for i in range(n):
        t=v+i*h
        a=f(t,r)
        b=f(t+h/2,r+h*a/2)
        c=f(t+h/2,r+h*b/2)
        d=f(t+h,r+h*c)
        r+=h*(a+2*b+2*c+d)/6
    return r


def _v_delta(M,start,stop):
    """Late Schwarzschild outgoing radial null travel in advanced v."""
    return 2*(stop-start)+4*M*log1p((stop-start)/(start-2*M))


def _rise_tau(p,station):
    return sum(float(gauss(lambda a:np.sqrt(1-2*np.array([p.mass(v) for v in a])/station),
                           lo,hi,64)) for lo,hi in ((0.,.55),(.55,.75),(.75,1.)))


def visible_front(p,station=1.,t0=-2.,eps=.05,steps=1536):
    """First outgoing tip generator and a static clock crossing in the late exterior.

    The analytic truncation bracket is separate from numerical RK4 error.
    """
    if not (all(map(isfinite,(station,t0,eps))) and station>.5 and t0<-station
            and 0<eps<=.125 and isinstance(steps,int) and steps>=64):
        raise ValueError("require a late exterior station, Minkowski clock start and resolved seeds")
    M=p.final
    upper=eps/2
    width=min(eps/4,4*M*eps*exp(2-1/eps))
    lower=upper-width
    l,u=(_rk(p,eps,z,1.,steps) for z in (lower,upper))
    early,late=(1+_v_delta(M,z,station) for z in (u,l))
    rise=_rise_tau(p,station)
    redshift=sqrt(1-2*M/station)
    base=-t0-station+rise
    return dict(r_at_v1=(l+u)/2,v_hit=(early+late)/2,
                tau_hit=base+redshift*((early+late)/2-1),
                analytic_seed_width=width*exp(32*M),
                rk_seed_r_interval=[l,u],rk_seed_v_interval=[early,late],
                station=station,initial_T=t0,late_clock_redshift=redshift)


def regular_echo(p,front,mirror,wait=.15):
    """An ordinary late, same-clock null echo entirely after D+ was lost."""
    R=front["station"]
    if not (2*p.final<mirror<R and wait>0 and isfinite(wait)):
        raise ValueError("require an exterior mirror and a strictly post-front send")
    dv=_v_delta(p.final,mirror,R)
    return dict(send_after_front_proper=wait*front["late_clock_redshift"],
                return_after_send_proper=dv*front["late_clock_redshift"],
                mirror=mirror)


def slit_echo(p,front,jump=1.,eta=1.2,edge_gap=.15,inside=.10):
    """Post-D+ Schwarzschild isometric bank splice (imposed topology only)."""
    if not (all(map(isfinite,(jump,eta,edge_gap,inside))) and jump>0 and eta>1 and edge_gap>0 and inside>0):
        raise ValueError("require disjoint banks, timelike radial speed and positive cut gaps")
    R,M=front["station"],p.final
    x=R+2*M*log(R/(2*M)-1)
    right=x-edge_gap
    middle=right-inside
    left=middle-inside
    uH=front["v_hit"]-2*x
    t1=max(1-left,uH+x)+.30
    t2=t1+jump
    leg=eta*(edge_gap+inside)
    if not 2*leg<jump:
        # For this benchmark itinerary the reflections must not meet another bank.
        # The scale 2*edge_gap remains the separate actual station threshold.
        raise ValueError("selected timelike itinerary is not a strict earlier return")
    t_send,t_read=t2-leg,t1+leg
    z=front["late_clock_redshift"]
    return dict(x_station=x,open_cut=[left,right],turn_x=middle,lower_bank_t=t1,
                upper_bank_t=t2,tagged_v_send=t_send+x,tagged_v_read=t_read+x,
                send_after_front_proper=(t_send-x-uH)*z,
                read_after_front_proper=(t_read-x-uH)*z,
                return_minus_send_proper=(2*leg-jump)*z,
                sharp_station_infimum_proper=(2*edge_gap-jump)*z,
                geometric_threshold_jump=2*edge_gap,
                entire_bank_late_and_outside_old_domain=(t1+left>1 and t1-right>uH))


def preloaded_shift(p,steps=1536):
    """A finite time-shift signal from changed data, not a late intervention."""
    if p.shift!=0:
        raise ValueError("use the unshifted common reference")
    A,B=Intake(p.final,-.02),Intake(p.final,.02)
    f,g=[visible_front(x,steps=steps) for x in (A,B)]
    area=float(gauss(lambda s: np.array([B.mass(v)-A.mass(v) for v in s]),.55,.75,96))
    z=f["late_clock_redshift"]
    return dict(cut_proper_difference=g["tau_hit"]-f["tau_hit"],
                cut_advanced_difference=g["v_hit"]-f["v_hit"],
                lower_cut_proper_difference=(4*z-1/z)*area,
                mass_difference_integral=area,
                spatial_annulus_on_initial_slice=[.55-f["initial_T"],.75-f["initial_T"]],
                misner_sharp_mass_difference_at_v065=B.mass(.65)-A.mass(.65),
                final_masses=[A.final,B.final])
