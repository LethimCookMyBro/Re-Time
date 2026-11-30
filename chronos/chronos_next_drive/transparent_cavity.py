"""Two transmitting walls in the reduced static Einstein–Maxwell–CFT cavity."""
from __future__ import annotations

import argparse
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

from fgm_precursor_gate import rk4
from semiclassical_cavity import constraint, critical_radius, field, initial, integrate


G = .8  # g/Q^2; all distances and inverse frequencies use |Q|=1.
D_BRACKET = (.0001, .025)


@lru_cache(maxsize=None)
def quadrature(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 16*(x+1), 16*w


def determinant(beta, n=96):
    """J = -24 pi D^2 p/c, e_beta = d(DE/c)/d beta, e = DE/c."""
    if beta is None:
        return math.pi**2, 0., -math.pi/24
    if not math.isfinite(beta) or beta <= 0:
        raise ValueError("positive finite optical strength required")
    y, w = quadrature(n)
    h = 2*y+2*np.log1p(2*y/beta)
    f = 1/np.expm1(h)
    # Subtract the known Dirichlet integral to remove the endpoint logarithm.
    return (24*float(w@(y*f)), -float(w@(f*4*y/(beta*(beta+2*y))))/(2*math.pi),
            -math.pi/24+float(w@np.log(np.expm1(-h)/np.expm1(-2*y)))/(2*math.pi))


def wall(g, d, strength, h, n):
    y = initial(g, critical_radius(g)+g*d)
    peak = abs(constraint(g, y))

    def beta(v):
        return None if strength is None else 2*strength*v[4]/v[3]

    def residual(v):
        return v[4]-math.sqrt(determinant(beta(v), n)[0])/2

    for j in range(math.ceil(35/h)):
        advance = lambda step: rk4(lambda _, v: field(g, v), j*h, y, step)
        nxt = advance(h)
        if not np.isfinite(nxt).all() or not (nxt[0]**2 > g and nxt[1] > 0 and nxt[3] > 0):
            raise ValueError("leaves regular monotonically flaring interior")
        if residual(nxt) >= 0:
            if j == 0 or residual(y) >= 0:
                raise ValueError("unresolved nonzero first optical root")
            lo, hi = 0., h
            for _ in range(38):
                mid = (lo+hi)/2
                if residual(advance(mid)) < 0:
                    lo = mid
                else:
                    hi = mid
            step = (lo+hi)/2
            y = advance(step)
            return y, beta(y), j*h+step, float(max(peak, abs(constraint(g, y))))
        y = nxt
        peak = max(peak, abs(constraint(g, y)))
    raise ValueError("optical wall not bracketed")


def lapse_gradient(g, r, b):
    s = 1-1/r**2-b*b
    return s/(r*b+math.sqrt(r*r*b*b+g*s))

def flat_motional_fraction(x):
    """Isolated delta mirror: induced inertia fraction below omega=x*Omega."""
    return 2/math.pi*((1-1/x**2)*math.atan(x)+(1-math.log1p(x*x))/x)


@lru_cache(maxsize=1)
def material_eos():
    # Calibrate once at the old opaque interior, but allow the exterior anomaly.
    old = integrate(G, critical_radius(G)+.008, h=.0025)
    r, b, a, B = (old[k] for k in ("wall_R_over_Q", "wall_areal_slope",
                                   "wall_log_lapse_gradient_times_Q", "best_exterior_lapse"))
    da = lapse_gradient(G, r, B)-a
    sig = 2*(b-B)/r-2*G*da/r**2
    w = (da+(B-b)/r)/sig
    if not (sig > 0 and 0 < w < 1):
        raise ValueError("opaque calibration must be positive and causal")
    return r, sig, w


def trial(strength, d, h, n):
    v, beta, ell, peak = wall(G, d, strength, h, n)
    R, b, a, z, phi = map(float, v)
    R0, sig0, w = material_eos()
    S = 1-1/R**2
    J, ep, e = determinant(beta, n)
    sig_m = sig0*(R0/R)**(2*(1+w))
    sig_int = 0. if beta is None else 12*math.pi*G*strength*ep/R**2
    H = R*b+G*a-R**2*(sig_m+sig_int)/2
    if not H > math.sqrt(G*S):
        return None
    B = math.sqrt((H*H-G*S)/(R*R-G))
    if not 0 < B < math.sqrt(S):
        return None
    A = lapse_gradient(G, R, B)
    sig_an = 2*G*(A-a)/R**2
    sig = 2*(b-B)/R
    p = A-a+(B-b)/R
    balance = -(A+a)*sig/2+(B+b)*p/R-G*(a*a+z*z-A*A)/R**2
    optical = 2*phi/z
    mass = R*(b-B)  # G times total proper surface rest energy, in |Q| units.
    mu = None if strength is None else 3*G*strength
    # Flat isolated no-recoil comparison, not the dynamics of this shell.
    band = None if mu is None else mu*(math.atan(2)-math.atan(.5))/(3*math.pi)
    exact_band = None if mu is None else mu*(flat_motional_fraction(2)-flat_motional_fraction(.5))
    return dict(d=d, R=R, b_in=b, b_out=B, a_in=a, a_out=A, ell=ell, beta=beta, z=z,
                wall_optical_time=optical, wall_phase=phi, sigma=sig, pressure=p,
                sigma_material=sig_m, sigma_anomaly=sig_an, sigma_interaction=sig_int,
                mass_jump_residual=sig-sig_m-sig_an-sig_int, pressure_residual=p-w*sig_m,
                normal_force_residual=balance, max_interior_constraint_error=peak,
                determinant_pressure_residual=4*phi**2-J,
                determinant_energy_residual=None if beta is None else e+J/(24*math.pi)-beta*ep,
                total_DEC_margin=sig-abs(p), material_DEC_margin=sig_m-abs(w*sig_m),
                G_surface_rest_energy=mass, G_flat_full_induced_mass=mu,
                G_flat_band_induced_mass_lower_bound=band,
                G_flat_band_induced_mass_exact=exact_band,
                flat_band_to_total_wall_mass=None if band is None or mass <= 0 else band/mass)


def exterior(row, h):
    """Use log areal radius; solve the constraint for a at every RK stage."""
    R, B = row["R"], row["b_out"]
    if not 1.6 < R < 3.:
        raise ValueError("exterior proof and station require 1.6 < R < 3")
    y = np.array([R*(1+1/R**2-B*B)/2, 0., 0.])

    def rhs(u, v):
        r = R*math.exp(u)
        m, s, _ = v
        b = math.sqrt(1-2*m/r+1/r**2)
        a = lapse_gradient(G, r, b)
        ap = (2/r**2-1+b*b)/(r*r-G)-a*a
        return np.array([r*G*(ap+a*a/2), r*a/b, r*math.exp(-s)/b])

    at = {}
    u = 0.
    for radius in (3, 256, 4096):
        stop = math.log(radius/R)
        while u < stop:
            step = min(h, stop-u)
            y = rk4(rhs, u, y, step)
            u += step
        at[radius] = tuple(map(float, y))
    m3, s3, length = at[3]
    return dict(station_mass=m3, mass_at_256=at[256][0], mass_at_4096=at[4096][0],
                wall_lapse_over_lapse_at_4096=math.exp(-at[4096][1]),
                station_echo=2*math.exp(s3)*(row["wall_optical_time"]+2*length))


def solve(strength, h=.01, n=96):
    if strength is not None and not 2 <= strength <= 64:
        raise ValueError("tested range is 2<=lambda |Q|<=64 or opaque")
    if not (0 < h <= .02 and n >= 48):
        raise ValueError("require 0 < proper step <= .02 and >=48 quadrature nodes")
    lo, hi = D_BRACKET
    a, b = trial(strength, lo, h, n), trial(strength, hi, h, n)
    endpoints = [None if p is None else p["pressure_residual"] for p in (a, b)]
    data = dict(lambda_times_Q=strength, prescribed_d_bracket=list(D_BRACKET),
                endpoint_pressure_residuals=endpoints, proper_step=h, quadrature_nodes=n)
    if None in endpoints or endpoints[0]*endpoints[1] >= 0:
        return dict(status="NO_BRACKET", **data)
    for _ in range(28):
        mid = (lo+hi)/2
        row = trial(strength, mid, h, n)
        if row is None:
            return dict(status="DISCONNECTED_BRACKET", **data)
        if row["pressure_residual"]*endpoints[0] > 0:
            lo = mid
        else:
            hi = mid
    return dict(status="STATIC_MATCH", **data, **row, **exterior(row, h))


def report():
    r, sig, w = material_eos()
    return dict(g_over_Q2=G, material_EOS=dict(R_ref=r, sigma_ref=sig, w=w),
                continuation=[solve(x) for x in (None, 32., 16., 8., 6., 5., 4., 2.)],
                lambda8_refinement=[solve(8., .005, 144), solve(8., .0025, 216)],
                physical_earlier_bit="NOT_DEMONSTRATED")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = report()
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    r = out["lambda8_refinement"][-1]
    print(f"lambda Q=8: R/Q={r['R']:.9f}; echo/Q={r['station_echo']:.9f}; "
          f"isolated band / total rest mass >= {r['flat_band_to_total_wall_mass']:.9f}; earlier bit NOT_DEMONSTRATED")
