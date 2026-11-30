"""Finite proper-clock receivers for a signed spherical uplift of the FGM pulse."""
from __future__ import annotations

import argparse
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

from fgm_precursor_gate import KAPPA, M, Q, RP, RM, rk4
from fgm_stiffness_response import CUT, RIGHT, cumulative, profile

START_X = 1e-4
SLOPE = 1/32
EPSILON = .005
NEAR_K = (.01085923678405, .01190)
FAR_R = 2.10


@lru_cache
def waveform(n):
    q, t, j, _ = profile(n)
    moment = cumulative(2*np.sin(q/2)*t, q[1])
    jmin = int(j.argmin())
    k = jmin+int(np.flatnonzero(j[jmin:]>0)[0])
    paid = float(np.interp(0.,j[k-1:k+1],q[k-1:k+1]))
    return q,j,moment,paid


def proper_distance(offset):
    delta = RP-RM
    return 2*M*math.asinh(math.sqrt(offset/delta))+math.sqrt(offset*(offset+delta))


def support_threshold():
    """Necessary DEC radius for ordinary same-charge RN/RN neutral static shells."""
    return (5*M+math.sqrt(25*M*M-24*Q*Q))/4


def shell_ratio(offset, outer_excess=0.):
    r = RP+offset
    f0 = offset*(offset+RP-RM)/r**2
    f1 = f0-2*outer_excess/r
    if not (offset>0 and outer_excess>=0 and f1>0):
        raise ValueError("the shell must be timelike and its excess mass nonnegative")
    return ((1-Q**2/r**2)/math.sqrt(f0*f1)-1)/4


def near_clock_scan(slope=SLOPE, n=16384):
    """Leading proper-time response in the O(eta) collar, with detector lapse."""
    q, j, moment, _ = waveform(n)
    x = np.tan(q/4)
    b = x*x/(8*math.pi*(1+x*x))
    area = moment-x*j
    support = (q>=.65)&(q<=RIGHT[0]+RIGHT[1])
    scan = []
    for k in np.flatnonzero(support):
        past = slice(1,k+1)
        y = x[k]*(slope+q[k]/(32*math.pi))
        clock = -.5*np.trapezoid(moment[past]/(x[past]*np.sqrt(y+b[past])),x[past])
        propagation = -area[k]/math.sqrt(y+b[k])
        scan.append((q[k], area[k], propagation+clock))
    s = np.array(scan)
    out = s[s[:,1]>1e-9]
    return {"slope_in_eta_over_rplus":slope,"n":n,"samples":len(s),
            "outward_samples":len(out),
            "outward_min_proper_time_coefficient":float(out[:,2].min()),
            "outward_q_range":[float(out[0,0]),float(out[-1,0])],
            "advanced_samples_all":int(np.count_nonzero(s[:,2]<-1e-9))}


def solve(eta=1e-8, offset=.5, epsilon=EPSILON, slope=SLOPE, step=.01, n=8192,
          initial_offset=None):
    if not (1e-10<=eta<=1e-4 and 0<offset<=1 and 0<=epsilon<=EPSILON
            and 0<=slope<=1/16 and 0<step<=.025):
        raise ValueError("outside the verified weak-coupling or receiver range")
    q, j, moment, paid = waveform(n)
    delta, scale = RP-RM, eta/RP
    span = epsilon**2
    p0 = math.log(START_X)
    station = RP+offset
    seed_lapse = math.sqrt(offset*(offset+delta))/station
    y0 = scale*START_X*(slope+math.atan(START_X)/(8*math.pi))
    if initial_offset is not None:
        y0 = initial_offset
    if not 0<y0<offset:
        raise ValueError("receiver must be outside the common starting ray")

    def functions(p, driven):
        x = math.exp(p)
        qx = 4*math.atan(x)
        dm = -eta*KAPPA*x*x/(8*math.pi*(1+x*x))
        if driven:
            dm += eta*KAPPA*span*float(np.interp(qx,q,moment))
        return x,qx,dm

    def linear(qx):
        x = math.tan(qx/4)
        return {
            "q":qx, "affine_impulse_coefficient_times_L":float(np.interp(qx,q,j)),
            "signed_mass_difference":eta*KAPPA*span*float(np.interp(qx,q,moment)),
            "signed_radial_difference":scale*span*float(np.interp(qx,q,moment)-x*np.interp(qx,q,j)),
            "seed_offset":scale*x*(slope+math.atan(x)/(8*math.pi)),
        }

    def run(driven):
        def rhs(p, state):
            _,_,dm = functions(p,driven)
            y = state[0]
            r = RP+y
            potential = y*(y+delta)/r**2-2*dm/r
            fs = seed_lapse**2-2*dm/station
            if fs<=0:
                raise ValueError("fixed-radius observer ceased to be timelike")
            return np.array([potential/(2*KAPPA), math.sqrt(fs)/KAPPA])

        ticks = sorted(set([RIGHT[0]-RIGHT[1], CUT, 1.10, paid, RIGHT[0]+RIGHT[1]]))
        tickp = {math.log(math.tan(t/4)):t for t in ticks}
        saved = {}
        p = p0
        y = np.array([y0,0.])
        while p<math.log(1e13):
            targets = [k for k in tickp if k>p+1e-13]
            end = min(p+step,*targets) if targets else p+step
            yn = rk4(rhs,p,y,end-p)
            if yn[0]>=offset:
                lo,hi = p,end
                for _ in range(42):
                    mid = (lo+hi)/2
                    if rk4(rhs,p,y,mid-p)[0]<offset:
                        lo=mid
                    else:
                        hi=mid
                a = (lo+hi)/2
                ya = rk4(rhs,p,y,a-p)
                x,qx,dm=functions(a,driven)
                return {"p":a, "q":qx, "x":x, "elapsed_proper_time":float(ya[1]),
                        "delta_mass":dm, "before_compensation":qx<paid, "samples":saved}
            p,y = end,yn
            if end in tickp:
                saved[str(tickp[end])] = float(y[0])
        raise ValueError("ray did not reach the finite receiver in the search interval")

    base, driven = run(False), run(True)
    dp = driven["p"]-base["p"]
    dtau = driven["elapsed_proper_time"]-base["elapsed_proper_time"]
    late_ratio = span*j[-1]/(slope+1/16)
    return {
        "eta":eta, "radius_offset":offset, "radius":station, "epsilon":epsilon,
        "common_launch_offset":y0,
        "slope_in_eta_over_rplus":slope, "step_ln_x":step, "waveform_n":n,
        "repayment_zero_q":paid, "support_end_q":RIGHT[0]+RIGHT[1],
        "seed_static_proper_distance":proper_distance(offset),
        "static_shell_test_load_pressure_to_density":shell_ratio(offset),
        "baseline":base, "driven":driven, "advanced_time_difference":dp/KAPPA,
        "proper_time_difference":dtau, "proper_clock_correction_to_seed_rate":dtau-seed_lapse*dp/KAPPA,
        "weak_coupling_late_advanced_time_difference":(-math.log1p(-late_ratio)/KAPPA
                                                      if initial_offset is None else None),
        "linear_peak_prefix_sample":linear(CUT), "linear_late_negative_prefix_sample":linear(1.10),
        "linear_band_to_repayment":linear(paid), "linear_band_through_support":linear(RIGHT[0]+RIGHT[1]),
        "signed_mass_difference_after_drive":eta*KAPPA*span*float(moment[-1]),
    }


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    opt=parser.parse_args()
    main={str(r):solve(offset=r,step=.005,n=16384) for r in
          (*[1e-8*k/RP for k in NEAR_K], FAR_R-RP)}
    report={"static_shell_necessary_DEC_radius":support_threshold(), "receivers":main,
            "leading_near_clock_scan":[near_clock_scan(b) for b in (0.,SLOPE,1/16)],
            "weak_coupling_scan":[solve(eta=a,offset=FAR_R-RP) for a in (1e-6,1e-8,1e-10)],
            "fixed_launch_regular_scan":[solve(eta=a,offset=FAR_R-RP,initial_offset=1e-6,step=.005,n=16384)
                                         for a in (1e-6,1e-7,1e-8)],
            "near2_refinement":[solve(offset=1e-8*NEAR_K[1]/RP,step=s,n=n)
                                for s,n in ((.02,4096),(.01,8192),(.005,16384))],
            "refinement":[solve(offset=FAR_R-RP,step=s,n=n)
                           for s,n in ((.02,4096),(.01,8192),(.005,16384))],
            "no_drive":solve(offset=FAR_R-RP,epsilon=0.)}
    opt.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    readouts=[r["proper_time_difference"] for r in main.values()]
    print("FGM collar: near-1 {:+.9g}; near-2 {:+.9g}; finite outer {:+.9g} (proper time / M)".format(*readouts))
