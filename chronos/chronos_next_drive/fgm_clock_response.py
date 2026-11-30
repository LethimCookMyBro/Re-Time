"""Same-station first variation for the transparent RN–Vaidya clock control."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_state_junction import incident
from fkz_finite_core import quad
from ori_ltb import quadrature
from shell_front import bisect
from transparent_vaidya import ETA, OFF, ON, Q, R0, RELAY, STATION, echo, equilibrium, evolve, f

B2 = f(1.,R0)
N = math.sqrt(f(1.,STATION))
RF = R0*B2
SF = STATION*N*N


def optical(r):
    return 2*quad(lambda x:1/f(1.,x),R0,r)


LB, LA = optical(RELAY),optical(STATION)
STATIC = N*(LB+LA)


def radial(t,end,length):
    if t<=0:
        return R0
    if t>=length:
        return end
    return bisect(lambda r:optical(r)-t,R0,end)


def geometric(r):
    return 4/(r*f(1.,r)**2)


def frequency(eta):
    vpp = equilibrium(eta=eta)[2]
    if not (0<=eta<=1 and vpp>0):
        raise ValueError("kernel requires a stable equation of state")
    return math.sqrt(B2*vpp/2)


def impulse(v,t,eta=ETA):
    """Proper-time derivative per positive Bondi mass impulse with label t."""
    if not (math.isfinite(v) and math.isfinite(t)):
        raise ValueError("finite emission and source labels required")
    k = frequency(eta)
    z,e = v+LB,v+LB+LA
    delay = lambda x:max(0.,x-t)
    inward = radial(z-t,RELAY,LB)
    outward = radial(t-z,STATION,LA)
    X1,X2 = (-math.sin(k*delay(x))/(R0*k) for x in (v,z))
    terms = np.array([
        2*N*(X2-X1+(delay(z)-delay(v))/R0)/B2,
        -4*N*X2/B2,
        -N*quad(geometric,R0,inward),
        N*quad(geometric,outward,STATION),
        -(delay(e)-delay(v))/(STATION*N),
    ])
    return terms


KEYS = ("shell_map","moving_crossing","B_inward","A_outward","station_clock")


def waveform(v, luminosity, bounds=(ON,OFF), eta=ETA, order=24):
    """Convolve the single incident flux, not independent functions on each end."""
    a,b = bounds
    if not (0<=a<b and 4<=order<=96):
        raise ValueError("invalid common-past support or quadrature")
    x,w = quadrature(order)
    edges = [a]+[c for c in (v,v+LB,v+LB+LA) if a<c<b]+[b]
    z = np.zeros(len(KEYS))
    for l,r in zip(edges[:-1],edges[1:]):
        for xi,wi in zip(x,w):
            t = l+(r-l)*xi
            z += (r-l)*wi*luminosity(t)*impulse(v,t,eta)
    return dict(zip(KEYS,map(float,z)),total=float(sum(z)))


def postlaunch_bound(v,t):
    """Conservative analytic bound for each unit positive impulse after launch."""
    if not (math.isfinite(v) and math.isfinite(t) and R0>Q and STATION>=RELAY
            and 2*(1-1/math.pi)*SF>=3*RF and t>=v):
        raise ValueError("outside sufficient sign hypotheses")
    z,e = v+LB,v+LB+LA
    if t>=z:
        return max(0.,e-t)/(STATION*N)
    d = z-t
    return (LA+d*(2*(1-1/math.pi)*SF/RF-3))/(STATION*N)


def late_minimum(luminosity, eta=ETA):
    """After the compact pulse: exact harmonic phase envelope of the tangent."""
    k = frequency(eta)
    u,w = quadrature(48)
    t = ON+(OFF-ON)*u
    weights = np.array([luminosity(x) for x in t])*w*(OFF-ON)
    area = float(weights.sum())
    harmonic = np.sum(weights*np.exp(-1j*k*t))
    factor = 4*N*math.cos(k*LB/2)/(RF*k)
    z = factor*np.exp(1j*k*LB/2)*harmonic
    bias = area*(2*N*LB/RF+N*quad(geometric,RELAY,STATION)-(LA+LB)/(STATION*N))
    target = ((-math.pi/2-np.angle(z))/k-OFF)%(2*math.pi/k)+OFF
    return dict(emission_label=float(target),mean=float(bias),amplitude=float(abs(z)),
                minimum=float(bias-abs(z)),maximum=float(bias+abs(z)))


def unit_lum(t):
    x=(t-ON)/(OFF-ON)
    return 30*x*x*(1-x)**2/(OFF-ON) if 0.<x<1. else 0.


def unit_profile(v):
    x=min(1.,max(0.,(v-ON)/(OFF-ON)))
    return x**3*(10+x*(-15+6*x)),unit_lum(v)


def replay(v, eps, profile=unit_profile, duration=42., n=4200, h=.04):
    """Nonlinear Israel+Vaidya ray with the *same clock reading* as baseline launch."""
    def scaled(t):
        m,dm = profile(t)
        return 1+eps*m,eps*dm
    d = evolve(n=n,profile=scaled,duration=duration)
    tau = N*v
    if v>0:
        def clock(t):
            return quad(lambda x:math.sqrt(f(d["ma"](x),STATION)),0.,t,
                        tuple(x for x in (ON,OFF) if x<t))
        v = bisect(lambda x:clock(x)-tau,0.,d["max_v"])
    if d["first_marginal_seam_event"]:
        raise ValueError("support failure; elapsed echo not extrapolated")
    r = echo(d,v,h)
    return dict(r,eps=eps,clock_launch=tau,min_seam_f=min(d["min_f_a_at_seam"],d["min_f_b_at_seam"]),
                max_normal_residual=d["max_normal_residual"],max_energy_residual=d["max_energy_residual"])


def chart_control(v):
    """Lie metric variations in both EF charts, including radial endpoint motion."""
    A,B = (.002,.03,.004,-.02),(-.001,.07,-.003,.012)
    def ray(sig, coeff, lo, hi, label, moving, initial):
        a,b,c,d = coeff
        def at(r):
            ff = f(1.,r)
            x = label+(optical(r)-optical(initial))*sig if moving else label
            return x,ff,2/ff if moving else 0.
        def endpoint(r):
            x,_,kv = at(r)
            return -a*x-b*r+sig*kv*(c*x+d*r)  # p dot xi
        def integrand(r):
            x,ff,kv = at(r)
            kr = sig if moving else -sig
            fp = 2*(1-Q*Q/r)/r**2
            h00 = -fp*(c*x+d*r)+2*(-ff*a+sig*c)
            h01 = sig*(a+d)-ff*b
            h11 = 2*sig*b
            return .5*(h00*kv**2+2*h01*kv*kr+h11*kr**2)
        return quad(integrand,lo,hi),endpoint
    p0,e0 = ray(1,A,R0,STATION,v,False,STATION)
    p1,e1 = ray(-1,B,R0,RELAY,v,False,R0)
    p2,e2 = ray(-1,B,R0,RELAY,v,True,RELAY)
    p3,e3 = ray(1,A,R0,STATION,v+LB,True,R0)
    bulk = [p0,p1,p2,p3]
    station = e0(STATION)-e3(STATION)
    seams = e1(R0)-e0(R0)+e3(R0)-e2(R0)
    relay = e2(RELAY)-e1(RELAY)
    return dict(bulk=bulk,station=station,seams=seams,relay=relay,
                proper_residual=N*(sum(bulk)+station+seams+relay))


def fgm_opening_only():
    """Conditional fixed-matching arithmetic; no FGM source inferred."""
    ref = json.loads(Path(__file__).with_name("fgm_budget_results.json").read_text("utf-8"))
    n = ref["nominal"]
    k,w,lapse = ref["dimensionless_applicability"]["round_kappa"],n["opening_w"],n["clock_lapse"]
    required = n["nominal_required_clock_advance"]
    shift = k*required/2
    permissive_gain = -2*math.log(w)/k  # set w_new=1, outside the nominal small-opening regime
    return dict(initial_w=w,required_delta_log_w=shift,required_w=math.exp(math.log(w)+shift),
                max_conditional_proper_gain_at_w_le_1=lapse*permissive_gain,
                remaining_proper_margin_at_w_eq_1=lapse*(required-permissive_gain),
                proper_gain_if_opening_doubles=2*lapse*math.log(2)/k)


def run():
    t = late_minimum(unit_lum)
    state = incident(1.)
    def signed(v):
        m,dm = state(v)
        return m-1,dm
    rows = []
    for name,v,profile in (("no causal overlap",-150.,unit_profile),("same precursor",0.,unit_profile),
                           ("pulse already on",13.,unit_profile),
                           ("prepared ringdown",t["emission_label"],unit_profile),
                           ("signed exterior only",-21.6875,signed)):
        analytic = waveform(v,lambda x:profile(x)[1])
        scales = [1e-5,1e-6,1e-7] if name!="signed exterior only" else [1e-3,1e-4,1e-5]
        numerical=[]
        for eps in scales:
            hi,lo = [replay(v,p,profile) for p in (eps,-eps)]
            central = (hi["elapsed_station_proper"]-lo["elapsed_station_proper"])/(2*eps)
            numerical.append(dict(positive=hi,negative=lo,central=central,
                                  error=central-analytic["total"]))
        print(f"{name}: launch label={v:.9f}, analytic={analytic['total']:+.10g}, "
              f"FD={numerical[-1]['central']:+.10g}, "
              f"tau+={numerical[-1]['positive']['elapsed_station_proper']:.12g}",flush=True)
        rows.append(dict(name=name,reference_label=v,proper_launch=N*v,derivative=analytic,fd=numerical))
    witness = []
    for u in (-20.,0.,ON,18.,40.):
        for p in np.linspace(u,u+LB+LA,65):
            exact = float(sum(impulse(u,p)))
            lower = postlaunch_bound(u,p)
            assert exact+1e-9>=lower
            witness.append(exact-lower)
    print(f"static={STATIC:.12g}; postlaunch bound sample minimum slack={min(witness):.8g}; "
          f"prepared minimum={t['minimum']:.10g}; gauge={chart_control(13.)['proper_residual']:.3g}")
    finite = replay(t["emission_label"],.0001,n=8400,h=.02)
    print(f"prepared finite +1e-4: tau={finite['elapsed_station_proper']:.12g}; "
          f"min seam f={finite['min_seam_f']:.9g}",flush=True)
    bound = fgm_opening_only()
    print(f"frozen FGM opening-only: required log gain={bound['required_delta_log_w']:.8g}; "
          f"required w={bound['required_w']:.8g}; residual at w=1={bound['remaining_proper_margin_at_w_eq_1']:.8g}")
    return dict(scope="transparent spherical comparator, not full FGM or chronology",
                static=STATIC,leg_A=LA,leg_B=LB,phase=t,gauge=chart_control(13.),
                postlaunch_min_witness_slack=min(witness),prepared_finite=finite,fgm_opening_only=bound,rows=rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
