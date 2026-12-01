"""Counterterm-independent Dirac winding stress on R_t x S1_L x S2_R."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from dirac_loading import ME, PLANCK_L
from fkz_finite_core import quad
from shell_front import bisect

P = math.pi
J0 = P**2/12


def mode(x,theta=P):
    """J, K, x²T and J_theta for one circle mode."""
    if x==0:
        j = J0 if theta==P else -P**2/6+P*theta/2-theta**2/4
        return j,j,0.,(P-theta)/2  # right derivative at periodic zero-mode cusp
    def cutoff(s):
        return math.sqrt(s*(2*x+s))
    top = cutoff(48.)
    cuts = tuple(cutoff(v) for v in (1.,3.,8.,16.,32.))
    c,st = math.cos(theta),math.sin(theta)
    def thermal(p):
        e = math.hypot(p,x)
        w = math.exp(-e)
        return e,w
    if theta==P:
        def j(p):
            _,w = thermal(p)
            return math.log1p(w)
        def k(p):
            e,w = thermal(p)
            return e*w/(1+w)
        def a(p):
            e,w = thermal(p)
            return (x/e)*x*w/(1+w)
        return (*[quad(fun,0.,top,cuts) for fun in (j,k,a)],0.)
    def parts(p):
        e,w = thermal(p)
        den = (1-w)**2+2*w*(1-c)
        return e,w,den,(w-c)*w/den
    def j(p):
        _,w,_,_ = parts(p)
        return .5*math.log1p(w*(w-2*c))
    def k(p):
        e,_,_,fermi = parts(p)
        return e*fermi
    def a(p):
        e,_,_,fermi = parts(p)
        return (x/e)*x*fermi
    def h(p):
        _,w,den,_ = parts(p)
        return st*w/den
    return tuple(quad(fun,0.,top,cuts) for fun in (j,k,a,h))


def tail_bound(alpha,flux,start):
    """Analytic upper bound on omitted J+K, assuming all n >= start."""
    decay = math.exp(-alpha/math.sqrt(2))
    ratio = (1+1/start)**2*decay
    if ratio>=1:
        raise ValueError("tail start too early for geometric bound")
    return (2*(flux+2*start)*(2*math.sqrt(2)+alpha*start)
            *math.exp(-alpha*start/math.sqrt(2))/(1-ratio))


def spectrum(alpha,flux,mR=0.,theta=P):
    """Scaled (rho,p_long,p_tang) in units 1/(2 pi² R² L²); complex Dirac."""
    if not (0<alpha<math.inf and isinstance(flux,int) and flux>=0
            and 0<=mR<math.inf and 0<=theta<=P):
        raise ValueError("requires finite alpha>0 and mR>=0, integer flux>=0, 0<=theta<=pi")
    nmax = max(10, math.ceil((alpha*mR+52)*math.sqrt(2)/alpha))
    j=k=p=a_mass=h=0.
    if flux:
        j0,k0,dp,h0 = mode(alpha*mR,theta)
        j,k,a_mass,h = flux*j0,flux*k0,flux*dp,flux*h0
    else:
        j0=k0=0.
    for n in range(1,nmax+1):
        a2 = n*(n+flux)
        dis = mR*mR+a2
        J,K,X,H = mode(alpha*math.sqrt(dis),theta)
        deg = 2*(flux+2*n)
        h+=deg*H
        j+=deg*J
        k+=deg*K
        p+=.5*deg*X*a2/dis
        a_mass+=deg*X*mR*mR/dis
    return dict(alpha=alpha,flux=flux,mR=mR,theta=theta,scaled_rho=-j,scaled_p_long=-k,
                scaled_p_ang=p,scaled_null=-j-k,trace_residual=j-k+2*p+a_mass,
                scaled_mass_trace=-a_mass,holonomy_J_theta=h,nmax=nmax,
                tail_bound_null=tail_bound(alpha,flux,nmax+1)/(-math.expm1(-alpha*(nmax+1))),
                zero_mode_fraction=flux*(j0+k0)/(j+k) if j+k else 0.)


def local_loading(row,radius_pl):
    """Product estimate used in a one-point flaring-jet budget, not new metric."""
    factor = 2/(P*(row["alpha"]*radius_pl)**2)
    return dict(winding_flare=-factor*row["scaled_null"],
                radial_tension_fraction=-2*factor*row["scaled_p_long"],
                boost_invariant_energy_needed_fraction=1+2*factor*row["scaled_p_long"])


def exit_alpha_min(multiplier=2.,curvature_R2=1.,max_lapse_ratio=1.):
    return 2*math.acosh(multiplier)/(math.sqrt(curvature_R2)*max_lapse_ratio)


def massive_log10_flare_bound(alpha,flux,mL,radius_pl):
    """Analytic bound for all modes, even when the actual result underflows."""
    z = math.exp(-alpha/2)
    s0,s1,s2 = (z/(1-z),z/(1-z)**2,z*(1+z)/(1-z)**3)
    b,c = 2+mL/2,alpha/2
    coeff = flux*b+2*flux*b*s0+(2*flux*c+4*b)*s1+4*c*s2
    return (-.5*mL+math.log(coeff*2*math.sqrt(2)/P)-2*math.log(alpha*radius_pl))/math.log(10)


def run():
    ratios = (.07,.14,1.,2.,5.,10.,20.,40.)
    neutral = [spectrum(a,0) for a in ratios]
    flat = dict(reference=-7*P**2/180,
                scan=[dict(alpha=a["alpha"],rho_L4=a["scaled_rho"]*a["alpha"]**2/(2*P**2),
                           pressure_ratio=a["scaled_p_long"]/a["scaled_rho"]) for a in neutral[:2]])
    for a in neutral[-4:]:
        print(f'neutral L/R={a["alpha"]:g}: -(rho+p_long)*2pi^2 R^2 L^2={-a["scaled_null"]:.10g}; '
              f'tail < {a["tail_bound_null"]:.3g}',flush=True)
    flux = [spectrum(a,q,m) for a,q,m in ((2.,1,0.),(2.,8,0.),(2.,100,0.),
                                        (10.,100,0.),(10.,100,.1),(10.,100,.5),(10.,100,2.))]
    for a in flux:
        print(f'flux={a["flux"]} L/R={a["alpha"]:g} mR={a["mR"]:g}: '
              f'scaled null={a["scaled_null"]:.10g}; zero fraction={a["zero_mode_fraction"]:.9g}')
    candidates = []
    for m in (0.,.5):
        phase = lambda angle:spectrum(2.,8,m,theta=angle)
        angle = bisect(lambda a:phase(a)["scaled_null"],.5,P/2)
        row = phase(angle)
        assert row["holonomy_J_theta"]>0
        candidates.append(dict(mR=m,theta_null_zero=angle,
                               holonomy_J_theta=row["holonomy_J_theta"],
                               ns_scaled_null=phase(P)["scaled_null"],
                               periodic_scaled_null=phase(0.)["scaled_null"]))
    print("Null-zero phase (not current-free):",candidates)
    R = 1/PLANCK_L
    alpha = exit_alpha_min()
    s = spectrum(alpha,0)
    local = dict(radius_m=1.,optical_ratio_bound=alpha,
                 analytic_flat_tension_match_L_m=(14*P**3/15)**.25*math.sqrt(PLANCK_L),
                 neutral_at_optical_bound=local_loading(s,R))
    q = round(.3*R/math.sqrt(P))
    massive = dict(mL=10*ME*R,flux_near_extremal_example=q,
                  log10_flare_upper=massive_log10_flare_bound(10.,q,10*ME*R,R))
    print("Short-circle and smooth-exit comparison:",local)
    print("One-metre electron-mass charged comparator, analytic bound:",massive)
    return dict(neutral=neutral,flat=flat,flux_scan=flux,holonomy=candidates,local=local,massive=massive,
                scope="winding part only on fixed compact product; no exterior, absolute vacuum, or CTC")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a = p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
