"""Finite-occupation source budget and a held-metric Einstein–Dirac control."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fkz_finite_core import quad
from shell_front import bisect

PLANCK_M = 2.176434e-8
PLANCK_L = 1.616255e-35
ELECTRON_M = 9.1093837139e-31
ME = ELECTRON_M/PLANCK_M


def exposure_lower(gap,root_k,half_width=1.):
    """Analytic lower bound to integral exp(-2 gap y)/cosh(root_k y)."""
    scale = 2*gap+root_k
    return -math.expm1(-scale*half_width)/scale


def exposure(gap,root_k,half_width=1.):
    """Quadrature comparator, not an outward enclosure."""
    scale = 2*gap+root_k
    top = min(50.,scale*half_width)
    cuts = tuple(x for x in (1.,3.,8.,16.,32.) if x<top)
    return quad(lambda s:math.exp(-2*gap*s/scale)/math.cosh(root_k*s/scale),
                0.,top,cuts)/scale


def passive_cap(radius_pl,root_k,occupation,kappa,mass_pl):
    """One-sided conservative upper bound on Dirac tension / required tension."""
    gap = math.hypot(mass_pl*radius_pl,kappa)
    return (2*occupation*(gap/radius_pl)/radius_pl)/exposure_lower(gap,root_k)


def minimum_tidal_pl(radius_pl,occupation,kappa,mass_pl):
    """Necessary lower bound on l_P sqrt(max(N''/N)_+), one-sided."""
    gap = math.hypot(mass_pl*radius_pl,kappa)
    root_k = -math.expm1(-2*gap)*radius_pl**2/(2*occupation*gap)-2*gap
    return max(0.,root_k)/radius_pl


def min_lapse_radius_bound(root_k,occupation,kappa,*,exposure_fn=exposure_lower):
    """Two-sided bound in Planck lengths for throat at global minimum lapse."""
    return math.sqrt(occupation*kappa/exposure_fn(kappa,root_k))


def metric(x):
    """Weinbaum Eq. (112), mu=1; f, reciprocal areal radius."""
    lapse = 300*(1-.8*np.exp(-(x/300)**2))
    inv_r = 1/np.sqrt(1+(x/300)**2)+lapse*np.exp(-9*x*x)
    return lapse,inv_r


def stress_at_throat():
    lapse,inv_r = 60.,61.
    lapse_xx = 2*300*.8/300**2
    inv_r_xx = -1/300**2+lapse_xx-18*lapse
    radius = 1/inv_r
    r_ee = -lapse**2*inv_r_xx/inv_r**2
    return dict(radius=radius,r_proper_second=r_ee,
                geometric_rho_times_8piG_R2=1-2*radius*r_ee,
                lapse_tidal_times_R2=lapse*lapse_xx*radius**2)


def sample(x):
    f,p = metric(x)
    return float(p/f),float(1/f),float(1/f**2)


def mesh(x):
    nodes = [sample(s) for s in x]
    mids = [sample((a+b)/2) for a,b in zip(x[:-1],x[1:])]
    return [(float(h),u,v,w) for h,u,v,w in zip(np.diff(x),nodes[:-1],mids,nodes[1:])]


def radial_half(cells,omega,tail_sign,save=False):
    a,b,e = cells[0][1]
    tail = tail_sign*math.sqrt(a*a+b*b-(omega*e)**2)
    angle = math.atan2(tail+b,a-omega*e)
    log_amp = 0.
    trace = [(angle,log_amp)] if save else None
    def slopes(c,phi):
        a,b,e = c
        sn,cs = math.sin(2*phi),math.cos(2*phi)
        return a*cs+b*sn+omega*e,a*sn-b*cs
    for h,c0,cm,c1 in cells:
        k0,l0 = slopes(c0,angle)
        k1,l1 = slopes(cm,angle+h*k0/2)
        k2,l2 = slopes(cm,angle+h*k1/2)
        k3,l3 = slopes(c1,angle+h*k2)
        angle += h*(k0+2*k1+2*k2+k3)/6
        if save:
            log_amp += h*(l0+2*l1+2*l2+l3)/6
            trace.append((angle,log_amp))
    return np.asarray(trace) if save else angle


def bound_mode(edge,refine):
    # Local decaying eigendirection at each finite endpoint, verified by extension.
    grid = np.r_[np.linspace(0,4,201*refine)[:-1],
                 np.linspace(4,edge,int((edge-4)*refine)+1)]
    x1,x2 = -grid[::-1],grid[::-1]
    left,right = mesh(x1),mesh(x2)
    def mismatch(w):
        return math.sin(radial_half(left,w,1)-radial_half(right,w,-1))
    omega = bisect(mismatch,111.75,112.)
    y1,y2 = radial_half(left,omega,1,True),radial_half(right,omega,-1,True)
    x = np.r_[x1[:-1],x2[::-1]]
    phi = np.r_[y1[:-1,0],y2[::-1,0]]
    log_amp = np.r_[y1[:-1,1]-y1[-1,1],y2[::-1,1]-y2[-1,1]]
    f,inv_r = metric(x)
    density = np.exp(2*(log_amp-max(log_amp)))
    probability = density/f**2
    weight = probability/np.trapezoid(probability,x)
    # Eq. (113) radial convention integral, not physical 1/(4π) conversion.
    anec = np.trapezoid(weight*(inv_r**2/f)*(2*omega/f+inv_r*np.cos(2*phi)+np.sin(2*phi)),x)
    throat = len(x1)-1
    return dict(domain=edge,refine=refine,omega=omega,anec_radial_norm_1=anec,anec_isotropic_one_particle=anec/(4*math.pi),
                pruefer_match_residual=mismatch(omega),
                endpoint_norm_density_max=max(weight[0],weight[-1]),
                throat_D_over_S=math.cos(2*phi[throat]),
                throat_P_over_S=math.sin(2*phi[throat]))


def run():
    branches = [bound_mode(edge,n) for edge,n in ((2000,1),(2800,2),(4200,3))]
    for p in branches:
        print(f'edge={p["domain"]}: omega={p["omega"]:.10g}; Eq.113 ANEC={p["anec_radial_norm_1"]:.10g}; '
              f'match={p["pruefer_match_residual"]:+.3g}',flush=True)
    geo = stress_at_throat()
    print("Fixed metric throat:",geo)
    z = 1/PLANCK_L
    meter = dict(radius_pl=z,mu_e_pl=ME,occupation=2,kappa=1,
                 one_sided_ratio_bound=passive_cap(z,1.,2,1,ME),
                 ratio_bound_with_planck_tide=passive_cap(z,z,2,1,ME),
                 necessary_tidal_pl=minimum_tidal_pl(z,2,1,ME))
    scans = [dict(root_k=k,occupation=n,kappa=j,
                  min_lapse_bound_pl=min_lapse_radius_bound(k,n,j),
                  quadrature_estimate_pl=min_lapse_radius_bound(k,n,j,exposure_fn=exposure))
             for k in (0.,1.,10.) for j in (1,2,4) for n in (1,2*j)]
    print("One-metre electron-mass comparator:",meter)
    print("Minimum-lapse, kappa=1, filled shell, scaled curvature <=1:",
          min_lapse_radius_bound(1.,2,1),"Planck lengths (conservative)")
    return dict(fixed_background=branches,geometry=geo,one_meter=meter,occupation_scan=scans,
                scope="neutral free positive-frequency excitations only; no renormalized vacuum, self-consistent BVP or CTC")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a = p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
