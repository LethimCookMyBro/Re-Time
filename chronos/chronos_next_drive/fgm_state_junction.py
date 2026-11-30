"""Propagate one affine-past chiral state on the classical RN–Vaidya comparator."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fkz_finite_core import quad
from fgm_precursor_gate import rk4
from ori_ltb import quadrature
from transparent_vaidya import ETA, OFF, ON, Q, R0, echo, equilibrium, evolve, f

NODES, WEIGHTS = quadrature(48)


def derivatives(x, amp):
    """P', P'', P''' for P(v)=v+amp [4x(1-x)]^7, x=(v-ON)/(OFF-ON)."""
    a = np.clip(4*x*(1-x), 0., 1.)
    b = np.where((0<x)&(x<1), 4*(1-2*x), 0.)
    width = OFF-ON
    return (1+7*amp*a**6*b/width,
            amp*(42*a**5*b*b-56*a**6)/width**2,
            amp*(210*a**4*b**3-1008*a**5*b)/width**3)


def incident(h, amp=.2):
    """Input is a vacuum reparametrization, not a free signed-stress target."""
    if not (math.isfinite(h) and h>=0 and 28*abs(amp)<OFF-ON):
        raise ValueError("positive central-charge coupling and a certified monotone map required")

    def integral(x):
        d1,d2,_ = derivatives(x*NODES,amp)
        return float((OFF-ON)*x*np.dot(WEIGHTS,(d2/d1)**2))

    tail = .5*h*integral(1.)

    def profile(v):
        if not math.isfinite(v):
            raise ValueError("non-finite Bondi label")
        if v<=ON:
            return 1.,0.
        if v>=OFF:
            return 1.+tail,0.
        x = (v-ON)/(OFF-ON)
        d1,d2,d3 = derivatives(x,amp)
        j = d2/d1
        return float(1.-h*(j-.5*integral(x))), float(-h*(d3/d1-1.5*j*j))

    return profile


def fr(m,r):
    return 2*(m-Q*Q/r)/r**2


def frr(m,r):
    return -4*m/r**3+6*Q*Q/r**4


def tangent_slope():
    b = math.sqrt(f(1.,R0))
    slope = fr(1.,R0)/R0-2*b*b/R0**2
    return (-frr(1.,R0)+fr(1.,R0)**2/(2*b*b)-slope)/(2*slope)


def diagnostic(y, data, profile, h, eta=ETA):
    r,w,v,u,mb,_ = map(float,y)
    ma,mp = profile(v)
    a,b,dv,du,power,p,_,ka,kb,_,_ = data["local"](y)
    ls_v = ka-fr(ma,r)*dv/2
    ls_u = -kb+fr(mb,r)*du/2
    g_s = ls_v-ls_u
    g_ss = -(8*math.pi*eta+4*math.pi)*2*(p-(a+b)/(4*math.pi*r))*w/r
    for m,dclock,dm_ds,l in ((ma,dv,mp*dv,ls_v),(mb,du,-power/du,ls_u)):
        g_ss -= (frr(m,r)*w+2*dm_ds/r**2+fr(m,r)*l)*dclock/2
    s_map = (g_ss-ls_u*g_s-.5*g_s*g_s)/du**2
    dust = power/du**2
    mismatch = -h*s_map
    return dict(v=v,u=u,radius=r,q_prime=dv/du,log_ratio_du=g_s/du,
                schwarzian=s_map,linear_schwarzian=-math.sqrt(f(1.,R0))*equilibrium(eta=eta)[2]*w,
                incident=mp,classical_b=dust,same_state_b=dust+mismatch,delta_b=mismatch,
                # Area-integrated G*T4^mu_mu, not an instability measure.
                lifted_trace_a=-h*frr(ma,r),lifted_trace_b=-h*frr(mb,r),
                seam_g_sigma_2d=2*h*(ka+kb))


def stencil_schwarzian(s,y,data,step=.002):
    """Independent check from nearby RK-integrated clock rates; no Israel derivatives."""
    def observe(z):
        _,_,dv,du,*_ = data["local"](z)
        return np.array([math.log(dv/du),math.log(du)])

    rhs = data["rhs"]
    l = rk4(rhs,s,y,-step)
    r = rk4(rhs,s,y,step)
    a,b,c,d,e = map(observe,(rk4(rhs,s-step,l,-step),l,y,r,rk4(rhs,s+step,r,step)))
    gp,up = (a-8*b+8*d-e)/(12*step)
    gpp = (-a+16*b-30*c+16*d-e)[0]/(12*step**2)
    return float((gpp-up*gp-.5*gp*gp)/math.exp(2*c[1]))


def neutral_row(profile,v):
    """Kinematic identity-map loophole with the exact static-curve EOS."""
    ma,mp = profile(v)
    delta = ma-1.
    r = math.sqrt(R0**2-2*quad(lambda x:profile(x)[0]-1.,0.,v,
                              tuple(x for x in (ON,OFF) if 0.<x<v)))
    l = math.sqrt(f(1.,r))
    w = -delta/(r*l)
    acc = -mp/(r*l*l)-w*w*(1/r+fr(1.,r)/(2*l*l))
    betas = [math.sqrt(w*w+f(m,r)) for m in (ma,1.-delta)]
    a,b = betas
    ksum = sum((acc+.5*fr(m,r)+mp/(r*l*l))/beta for m,beta in zip((ma,1.-delta),betas))
    pressure = (ksum+(a+b)/r)/(8*math.pi)
    sigma = -(a+b)/(4*math.pi*r)
    sig0,p0,_ = equilibrium()
    return dict(v=v,radius=r,min_f=min(f(ma,r),f(1.-delta,r)),w=w,mass_excess=delta,
                q_prime=(b+w)/(a-w),pressure_residual=pressure-equilibrium(r)[1],
                fixed_eos_residual=pressure-(p0+ETA*(sigma-sig0)))


def qei_control(cut):
    """Geometric QEI residual for r=sqrt(4+lambda^2), ell=1; no state asserted."""
    if not (math.isfinite(cut) and cut>2.):
        raise ValueError("cutoff must exceed the radius of the control")

    def local(x):
        r = math.hypot(2.,x)
        t = x/cut-1
        chi,chi_prime = 1.,0.
        if 0<t<1:
            z = 1/(1-t)-1/t
            e = math.exp(-abs(z))
            chi = (e if z>=0 else 1)/(1+e)
            chi_prime = -e*(1/t**2+1/(1-t)**2)/(1+e)**2/cut
        theta = x/r**2
        return (-4*chi**2/r**4,
                2*chi*chi_prime*theta-chi**2*theta**2,
                (chi_prime-chi*theta)**2/r**2,
                chi_prime**2-(1-1/r**2)*(chi_prime-chi*theta)**2)

    # Split the feature of width 2 separately from the remote switching scale.
    direct, ibp, budget, square = [2*quad(lambda x:local(x)[i],0.,2*cut,(2.,cut)) for i in range(4)]
    return dict(cut=cut,residual=direct+budget,ibp_error=direct-ibp,square_error=direct+budget-square)


def run(steps=2400):
    strengths = (.01,.001,.0001,.00001)
    cases = []
    selected = []
    for eta in (ETA,tangent_slope()):
        for h in strengths:
            profile = incident(h)
            d = evolve(0.,steps,eta,profile=profile)
            s,ys = d["trajectory"]()
            rows = [diagnostic(y,d,profile,h,eta) for y in ys]
            # Don't label a chart stop as loss of traversability or extrapolate an echo.
            pp = max(rows,key=lambda row:abs(row["schwarzian"]))
            post = [row for row in rows if row["v"]>=OFF]
            cases.append(dict(eta=eta,h=h,regular=d["first_marginal_seam_event"] is None,
                              min_f=min(d["min_f_a_at_seam"],d["min_f_b_at_seam"]),
                              max_abs_s=abs(pp["schwarzian"]),max_abs_b_residual=abs(pp["delta_b"]),
                              peak_v=pp["v"],max_abs_incident=max(abs(x["incident"]) for x in rows),
                              max_abs_linear_error=max(abs(x["schwarzian"]-x["linear_schwarzian"]) for x in rows),
                              post_max_abs_b_residual=max((abs(x["delta_b"]) for x in post),default=None),
                              max_energy_residual=d["max_energy_residual"],max_normal_residual=d["max_normal_residual"]))
            if h==strengths[0] and eta==ETA:
                for v in (0.,10.,13.,16.,18.1,25.):
                    tau=d["invert"](v,2)
                    y=d["at"](tau)
                    row=diagnostic(y,d,profile,h,eta)
                    row["stencil_schwarzian"]=stencil_schwarzian(tau,y,d)
                    selected.append(row)
                power_echoes=[] if d["first_marginal_seam_event"] else [echo(d,v) for v in (0.,8.,13.,18.,26.)]
    return dict(model="classical transparent comparator; same-state Bondi and bulk residuals, not backreaction",
                epsilon_definition="h=G*c_CFT/(24*pi) in M=1 model units",steps=steps,amplitude=.2,
                fixed_eos_stiffness=equilibrium()[2],cases=cases,
                samples=selected,neutral=[neutral_row(incident(strengths[0]),v) for v in (0.,10.,14.,18.,25.)],
                smooth_qei_control=[qei_control(cut) for cut in (8.,32.,128.,256.)],
                classical_only_echoes=power_echoes,semiclassical_evolution="NOT_SOLVED",earlier_bit="NOT_DEMONSTRATED")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--steps",type=int,default=2400)
    args=parser.parse_args()
    result=run(args.steps)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    for row in result["cases"]:
        print("eta={eta:.9f} h={h:.2g}: max |S|={max_abs_s:.9g}, max |delta_B|={max_abs_b_residual:.9g}, min f={min_f:.9g}".format(**row))
    print("Smooth affine-profile QEI control residual: {residual:.12g} at cutoff {cut:g}".format(**result["smooth_qei_control"][-1]))
    print("Smallest sampled classical echo: {:.9f} M; no semiclassical trajectory inferred".format(
        min((x["elapsed_station_proper"] for x in result["classical_only_echoes"]),default=math.nan)))
