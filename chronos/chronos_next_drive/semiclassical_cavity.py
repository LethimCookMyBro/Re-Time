"""Static two-ended Einstein-Maxwell cavity with a genuine reduced 2D CFT."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_precursor_gate import rk4
from fkz_finite_core import quad


WALL_PHASE = math.pi/2


def critical_radius(g):
    return math.sqrt((1+math.sqrt(1+4*g))/2)


def initial(g, r0):
    return np.array([r0,0.,0.,math.sqrt((1-1/r0**2)/g),0.])


def field(g, y):
    r,b,a,z,_ = y
    a1 = (1/r**2-2*r*a*b-r*r*a*a-g*z*z)/(r*r-g)
    return np.array([b,a*b+g/r*(z*z-a1),a1,-a*z,z])


def constraint(g,y):
    r,b,a,z,_ = y
    return b*b+2*r*a*b+g*(a*a+z*z)-1+1/r**2


def barrier_derivative_at_zero(g,r,a):
    """Exact d(ra-2b)/dl on its zero set with the bulk constraint enforced."""
    return ((r*r+2*g)/(r*r-g)*(2/r**2-1+(r*a)**2/4)
            -2*(1-1/r**2)+(r*a)**2)/r


def wall_match(y):
    r,b,a,z,_ = y
    S = 1-1/r**2
    limit = min(b,1-1/r)
    if not (S>0 and limit>0):
        raise ValueError("ordinary outgoing subextremal wall domain is absent")
    x = min(limit,math.sqrt(S/5))
    # Maximize the p<=sigma margin over 0<x<=min(b,1-1/r).
    margin = 3*b+r*a-S/(2*x)-2.5*x
    D = (r*a+3*b)**2-5*S
    interval = None
    if D>=0:
        lo,hi = ((r*a+3*b)+sign*math.sqrt(D) for sign in (-1,1))
        lo,hi = max(0.,lo/5),min(limit,hi/5)
        if 0<lo<=hi:
            interval = [lo,hi]
    good = (margin>=0 and interval is not None and x<b)
    data = {"best_DEC_margin":float(margin),"best_exterior_lapse":float(x),
            "same_charge_subextremal_DEC_interval":interval,"matched":bool(good)}
    if good:
        m = r*(1+1/r**2-x*x)/2
        ao = (S-x*x)/(2*r*x)
        sig = 2*(b-x)/r
        p = ao-a+(x-b)/r
        # Sigma and P use 8 pi G; normal force uses the independently supplied g.
        normal = -(ao+a)*sig/2+(x+b)*p/r
        td = math.pi/(z*x)
        data.update(exterior_M_over_Q=float(m), exterior_horizon_over_Q=float(m+math.sqrt(max(0.,m*m-1))),
                    sigma_times_8piGQ=float(sig), pressure_times_8piGQ=float(p),
                    pressure_to_density=float(p/sig), normal_force_times_8piGQ2=float(normal),
                    crossing_wall_proper_time_over_Q=float(math.pi/z),
                    crossing_normalized_time_over_Q=float(td))
        if r<3.:
            def f(R):
                return 1-2*m/R+1/R**2
            flight = td+2*quad(lambda R:1/f(R),r,3.)
            data.update(exterior_station_radius_over_Q=3.,
                        one_way_reception_proper_interval_over_Q=float(math.sqrt(f(3.))*flight),
                        same_station_echo_proper_time_over_Q=float(2*math.sqrt(f(3.))*flight))
    return data


def integrate(g, r0, h=.01, phase_steps=None):
    if not (1e-5<=g<=1.2 and critical_radius(g)<r0<=3.
            and 0<h<=.02 and (phase_steps is None or phase_steps>=200)):
        raise ValueError("outside the controlled integration range or no flaring throat")
    def rhs(y):
        r,b,a,z,_ = y[:5]
        dy = field(g,y[:5])
        return np.r_[dy,(dy[2]-z*z)*z/r**2,b*b*z/r**2]

    y = np.r_[initial(g,r0),0.,0.]
    k = y[3]
    l = 0.
    residual = abs(constraint(g,y[:5]))
    monotone = True
    max_curvature = 0.
    while l<40:
        dy = field(g,y[:5])
        r,b,a,z,_ = y[:5]
        max_curvature = max(max_curvature,math.sqrt(4*((dy[2]+a*a)**2+2*(a*b/r)**2+
                                                       2*(dy[1]/r)**2+((1-b*b)/r**2)**2)))
        if phase_steps is None:
            yn=rk4(lambda p,s:rhs(s),l,y,h)
            step=h
            if yn[4]>=WALL_PHASE:
                lo,hi=0.,h
                for _ in range(40):
                    mid=(lo+hi)/2
                    if rk4(lambda p,s:rhs(s),l,y,mid)[4]<WALL_PHASE:
                        lo=mid
                    else:
                        hi=mid
                step=(lo+hi)/2
                yn=rk4(lambda p,s:rhs(s),l,y,step)
        else:
            dp=min(WALL_PHASE/phase_steps,WALL_PHASE-y[4])
            ans=rk4(lambda p,s:np.r_[rhs(s[:-1]),1.]/s[3],y[4],np.r_[y,l],dp)
            yn,step=ans[:-1],ans[-1]-l
        l,y=l+step,yn
        if not np.isfinite(y).all() or y[3]<=0 or y[0]**2<=g:
            raise ValueError("ODE left the regular bulk domain")
        monotone=monotone and y[1]>0
        residual=max(residual,abs(constraint(g,y[:5])))
        if abs(y[4]-WALL_PHASE)<1e-13:
            break
    else:
        raise ValueError("self-consistent optical wall not reached")
    r,b,a,z,phase,ane_bulk,ane_geom=y
    m=wall_match(y[:5])
    if m["matched"]:
        x=m["best_exterior_lapse"]
        norm=z*x
        bulk=4*g*ane_bulk/norm
        walls=2*m["sigma_times_8piGQ"]/x
        geom=-4*(1/r+ane_geom/norm)
        m.update(bulk_ANE_times_8piGQ=float(bulk),two_walls_ANE_times_8piGQ=float(walls),
                 complete_ANE_times_8piGQ=float(bulk+walls),raychaudhuri_ANE_residual_times_8piGQ=float(bulk+walls-geom))
        m["normal_balance_residual"]=float(m["normal_force_times_8piGQ2"]-g*(a*a+z*z)/r**2)
    return {"g_over_Q2":g,"r0_over_Q":r0,"g_over_r0_squared":g/r0**2,
            "throat_flare_second":float(field(g,initial(g,r0))[1]),
            "k_times_Q":float(k),"wall_phase":float(phase),"wall_proper_distance_over_Q":float(l),
            "wall_R_over_Q":float(r),"wall_areal_slope":float(b),"wall_log_lapse_gradient_times_Q":float(a),
            "wall_lapse_in_center_clock":float(k/z),"wall_local_optical_wavenumber_times_Q":float(z),
            "wall_barrier_r_a_minus_2b":float(r*a-2*b),"positive_areal_slope":bool(monotone),
            "max_constraint_residual":float(residual),"max_sqrt_Kretschmann_times_Q2_sampled":max_curvature,
            "step_proper":h if phase_steps is None else None,"steps_phase":phase_steps,
            **m}


def sample(g, d, h=.01):
    return integrate(g,critical_radius(g)+g*d,h)


def weak_limit(g,k):
    row = integrate(g,1/math.sqrt(1-g*k*k),h=.005)
    t = math.pi/(2*k)
    u = (k*k+(k*k-1)*t*math.tan(t))/2
    D = (k*k-1)*(math.sin(t)+t/math.cos(t))/2
    row.update(leading_R_minus_Q_over_g=u,leading_wall_slope_over_g=D,
               leading_wall_r_a=math.sin(t),actual_R_minus_Q_over_g=(row["wall_R_over_Q"]-1)/g,
               actual_wall_slope_over_g=row["wall_areal_slope"]/g)
    return row


def threshold_for_d(d):
    lo,hi = .6,1.1
    if not (sample(lo,d)["best_DEC_margin"]<0<sample(hi,d)["best_DEC_margin"]):
        raise ValueError("chosen threshold bracket does not straddle a sign change")
    for _ in range(25):
        mid=(lo+hi)/2
        if sample(mid,d)["best_DEC_margin"]>0:
            hi=mid
        else:
            lo=mid
    return {"d":d,"first_bracket_sampled_g_below":lo,"sampled_g_above":hi}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    opt=parser.parse_args()
    main=[sample(.8,.01,h) for h in (.01,.005,.0025)]
    out={"primary_wall_refinement":main,
         "alternate_optical_coordinate_witness":integrate(.8,critical_radius(.8)+.008,phase_steps=3200),
         "weak_limits":[weak_limit(g,k) for k in (1.05,1.2,1.5) for g in (1e-3,1e-4,1e-5)],
         "coarse_parameter_sweep":[sample(g,d) for g in (.0001,.01,.1,.25,.5,.7,.75,.8,1.)
                                   for d in (.0001,.001,.01,.05,.1,.3,1.)],
         "threshold_brackets_at_fixed_d":[threshold_for_d(d) for d in (.0001,.001,.01,.05)],
         "analytic_no_neutral_DEC_wall_in_near_band_R_over_Q":2/math.sqrt(3)}
    opt.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    w=main[-1]
    print("Cavity: both walls R/Q={:.9g}; total p/sigma={:.9g}; same-clock echo/Q={:.9g}".format(
        w["wall_R_over_Q"],w["pressure_to_density"],w["same_station_echo_proper_time_over_Q"]))
