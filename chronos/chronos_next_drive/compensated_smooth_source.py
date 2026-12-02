"""Trace-only source test on static finite-width versions of the compensated shell."""
from __future__ import annotations

import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from compensated_shell_loop import ADDED, M0, SKIN, THROAT, construction

M1 = M0 + ADDED
CAP_N2 = 1 / (1 - 2*M1/SKIN)
NECK_N2 = (construction(ADDED)[1] / construction(ADDED)[0])**2


def switch(u):
    """C-infinity step; true tail weights avoid cancellation at t≈1."""
    z = -1/u + 1/(1-u)
    e = np.exp(-np.abs(z))
    s = np.where(z < 0, e, 1)/(1+e)
    p = e/(1+e)**2
    z1, z2 = u**-2 + (1-u)**-2, -2*u**-3 + 2*(1-u)**-3
    return s, np.where(z < 0, 1, e)/(1+e), p*z1, p*((1-2*s)*z1*z1 + z2)


def schwarz(r, mass):
    return 1-2*mass/r, 2*mass/r**2, -4*mass/r**3


def cap(u, width):
    r = SKIN + width*(u-.5)
    f, f1, f2 = schwarz(r, M1)
    _, h, s1, s2 = switch(u)
    s1, s2 = s1/width, s2/width**2
    ell, ell1, ell2 = CAP_N2*f, CAP_N2*f1, CAP_N2*f2
    return r, 1+h*(f-1), h*f1+s1*(1-f), 1+h*(ell-1), h*ell1+s1*(1-ell), (
        h*ell2-2*s1*ell1+s2*(1-ell))


def neck(u, width, a):
    r = a + width*u
    f, f1, f2 = schwarz(r, M0)
    s, h, s1, _ = switch(u)
    p = u+(1-u)*s
    p1 = h+(1-u)*s1
    return r, f*p, f1*p+f*p1/width, NECK_N2*f, NECK_N2*f1, NECK_N2*f2


def sectional(r, f, f1, ell, ell1, ell2):
    """Static-adapted orthonormal components R_0101, R_0202, R_1212, R_2323."""
    d = ell1/(2*ell)
    return f*(ell2/(2*ell)-d*d)+f1*d/2, f*d/r, -f1/(2*r), (1-f)/r**2


def invariants(q):
    a, b, c, d = q
    ricci = -2*a-4*b+4*c+2*d
    weyl2 = (4/3)*(a-b+c-d)**2
    euler = -8*(a*d+2*b*c)
    return ricci, weyl2, euler


def required_stress(q):
    """Einstein-tensor-derived rho, radial p, transverse p in units 1/(8πG)."""
    a, b, c, d = q
    return 2*c+d, 2*b-d, a+b-c


@lru_cache(maxsize=10)
def nodes(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x+1)/2, w/2


def layer(kind, width, n=192, a=THROAT):
    if not (2*M0 < a < 29 and 1e-6 <= width <= 1 and isinstance(n, int) and n >= 8):
        raise ValueError("require external neck radius 2M0<a<29, 1e-6<=width<=1, n>=8")
    t, weights = nodes(n)
    if kind == "cap":
        geom, dr = cap(t, width), weights*width
        r0 = SKIN-width/2
        euler_edge = 16*M1**2*np.sqrt(CAP_N2)/r0**3
    elif kind == "neck":
        geom, dr = neck(t*t, width, a), 4*weights*width*t
        r0 = a+width
        euler_edge = -32*M0**2*np.sqrt(NECK_N2)/r0**3
    else:
        raise ValueError("require a cap or the two-sided neck")
    r, f, _, ell, _, _ = geom
    ds = dr/np.sqrt(f)
    w = ds*np.sqrt(ell)*r*r
    q = sectional(*geom)
    ricci, weyl2, euler = invariants(q)
    rho, pr, _ = required_stress(q)
    ir, iw, ie = (float(w @ x) for x in (ricci, weyl2, euler))
    anomaly = 1.5*iw-.5*ie
    absvec = np.abs(q)
    curv_l1 = float(w @ (np.array([1,2,2,1]) @ absvec))
    k_sample = float(np.max(absvec))
    source_length2 = -360*np.pi*ir/anomaly
    mixed = (5/24)*(iw-ie)  # a=c for 13 scalars plus one Maxwell field
    mixed_length2 = -28*np.pi*ir/mixed if mixed>0 and ir<0 else None
    flux = ie - euler_edge
    return dict(width=width, radius_at_neck=a, proper_width=float(sum(ds)),
                integrated_R=ir, integrated_Weyl2=iw, integrated_E4=ie, E4_edge=euler_edge,
                E4_residual=flux, integrated_anomaly=anomaly, required_species_length2=source_length2,
                mixed_13s1v_species_length2=mixed_length2,
                mixed_curvature_at_match=None if mixed_length2 is None else mixed_length2*k_sample,
                sampled_max_sectional=k_sample, species_curvature_at_match=source_length2*k_sample,
                species_curvature_lower_bound=90*np.pi*(-ir)/curv_l1 if ir<0 else 0.,
                integrated_radial_null_times_8piG=float(ds @ ((rho+pr)/np.sqrt(ell))),
                minimum_density_times_8piG=float(min(rho)), minimum_radial_null_times_8piG=float(min(rho+pr)))


def limits():
    a, b = THROAT, SKIN
    beta_a, beta_b = np.sqrt(schwarz(a, M0)[0]), np.sqrt(schwarz(b, M1)[0])
    n_a = np.sqrt(NECK_N2)*beta_a
    sigma_neck, p_neck = -4*beta_a/a, 2*(1-M0/a)/(a*beta_a)
    sigma_cap, p_cap = 2*(beta_b-1)/b, -(1-beta_b)**2/(2*b*beta_b)
    return dict(cap=dict(integrated_R=b*b*(sigma_cap-2*p_cap),
                         radial_null_times_8piG=sigma_cap),
                neck=dict(integrated_R=n_a*a*a*(sigma_neck-2*p_neck),
                          radial_null_times_8piG=sigma_neck/n_a))


def match_integrated_trace(neck_width):
    """Match the integrated scalar trace with different widths, not the local equation."""
    target = layer("neck", neck_width, 384)["required_species_length2"]
    lo, hi = .002, 1.
    def cost(width):
        return layer("cap", width, 384)["required_species_length2"]
    if not cost(lo) < target < cost(hi):
        raise ValueError("fixture root must be bracketed")
    for _ in range(42):
        mid = (lo+hi)/2
        if cost(mid) < target:
            lo = mid
        else:
            hi = mid
    return dict(cap=layer("cap", (lo+hi)/2, 384), neck=layer("neck", neck_width, 384))

def run():
    widths = (1., .2, .05, .01, .002, .0002)
    scan = {kind: [layer(kind, d, 384) for d in widths] for kind in ("cap","neck")}
    small = widths[-1]
    refinement = {kind: [layer(kind, small, n) for n in (96,192,384)] for kind in scan}
    # At r=3M, the two potentially singular contributions to the Weyl amplitude cancel.
    weyl_control = [layer("neck", d, 384, a=3*M0) for d in widths]
    return dict(units="G=c=1; lengths in M0; no computed quantum state",
                parameter_defaults=dict(M0=M0, M1=M1, neck_radius=THROAT, cap_radius=SKIN),
                widths=widths, scan=scan, refinement=refinement,
                weyl_cancellation_control=weyl_control, israel_limits=limits(),
                tuned_integrated_scalar_trace=match_integrated_trace(.05))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_bytes(data.encode("utf-8"))
    else:
        print(data, end="")
