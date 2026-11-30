"""Stationary principal signals of the Mironov–Rubakov–Volkova quadratic model."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fkz_finite_core import quad
from shell_front import bisect


def background(x):
    """x=r/tau; j=J/tau. Keep F-1 explicit to resolve the outer radial delay."""
    if not math.isfinite(x):
        raise ValueError("finite radius required")
    e = math.exp(-abs(x))
    den = 1+e+e*e
    j = abs(x)+math.log1p(e+e*e)
    p = math.copysign((1-e*e)/den, x)
    pp = e*(1+4*e+e*e)/den**2
    s = 2*e/(1+e*e)
    db = -s*math.tanh(x)
    b = 1+s
    df = (b*j*(5+s)-5-4*s)*e*e/den**2
    return j, p, pp, b, db, df, s


def symbols(x):
    """Dimensionless K-whitened spatial principal matrices in the matter tetrad."""
    if not abs(x) <= 24:
        raise ValueError("use the analytic tail expansion outside the validated float range")
    j, p, pp, b, db, df, s = background(x)
    f, q, dq = 1+df, 1-2*s, -2*db
    # W = p^2 (2 P1-F); use the finite expression through p=0.
    w = p*p*(-2*s-df)+j*(p*dq-q*pp-.5*db/b*q*p)
    e_form = (db+2*b*p/j)/f
    n12 = p-q*(p+db*j/b)/f
    # This is q^2*S22/sqrt(B), from the leading full angular matrix.
    a22 = (-2*q*q - 2*j*j*b*(q*(pp/j-p*p/j**2+1.5*db*p/(b*j))-p*dq/j)
           + j*j*db*e_form*q*q/b)
    det = (a22-b*f*n12*n12)/(4*b*w)
    mix = p*(-2*s-df)/(2*math.sqrt(f*w))
    radial = np.array([1/f, 1/b])
    angular = np.array([[1., mix], [mix, det+mix*mix]])
    return radial, angular, w


def angular_readout(x):
    """Local principal residues for a conserved radial stress, k_r=0."""
    j, p, _, b, db, df, s = background(x)
    f, q = 1+df, 1-2*s
    if abs(x) < .05 or abs(q) < .05:
        raise ValueError("stay clear of the singular master charts for this readout")
    radial, ang, w = symbols(x)
    values, vec = np.linalg.eigh(ang)
    ratio = (2*p*(df+2*s)-q*db*j/b)/(2*math.sqrt(f*w))
    coupling = np.array([1., -ratio])
    fraction_fast = float((coupling@vec[:,1])**2/(coupling@coupling))
    return {"r_over_tau": x, "radial_speed_sq": radial.tolist(),
            "angular_speed_sq": values.tolist(), "kinetic_scalar_control_times_jprime_sq": w,
            "fast_hrr_residue_fraction": fraction_fast}


def radial_control(radius):
    """Axial baseline in matter clock units tau/c, from -radius to +radius."""
    if not 0 < radius < math.inf:
        raise ValueError("positive finite endpoint required")
    def deficit(x, mode):
        _, _, _, b, _, df, s = background(x)
        q = 1/math.sqrt(b)
        if mode == "odd":
            q *= math.sqrt(1+df)
            return (df-s)/(b*(1+q))
        return -s/(b*(1+q))
    # Recover the small transit differences directly rather than subtracting long flights.
    edges = tuple(x for x in (1, 4, 10, 20, 40) if x < radius)
    matter = 2*quad(lambda x: deficit(x, "matter"), 0, radius, edges)
    odd = 2*quad(lambda x: deficit(x, "odd"), 0, radius, edges)
    return {"endpoint_abs_r_over_tau": radius, "matter_minus_2R_over_tau": matter,
            "tensor_minus_2R_over_tau": odd, "tensor_minus_matter_over_tau": odd-matter,
            "scalar_minus_matter_over_tau": -matter}


def hamiltonian(x, pr):
    """Top branch, p_phi=1, coordinate time in tau/c."""
    j, _, _, b, *_ = background(x)
    radial, angular, _ = symbols(x)
    s, v = np.linalg.eigh(np.diag(radial*b*pr*pr)+angular/j**2)
    w = math.sqrt(s[1])
    vr = v[:,1]
    return w, b*pr*(vr**2@radial)/w, float(vr@angular@vr)/(w*j*j)


def local_front(n=64, derivative_step=1e-5):
    """A short linearized principal ray, plus a lower bound for any matter photon."""
    r0, duration, window = 3., .01, .0125
    def rhs(y):
        x, _, pr = y
        _, vx, va = hamiltonian(x, pr)
        kick = (hamiltonian(x-derivative_step,pr)[0]-hamiltonian(x+derivative_step,pr)[0])/(2*derivative_step)
        return np.array([vx, va, kick])
    t = duration/n
    y = np.array([r0, 0., 0.])
    for _ in range(n):
        a = rhs(y)
        b = rhs(y+t*a/2)
        c = rhs(y+t*b/2)
        d = rhs(y+t*c)
        y += t*(a+2*b+2*c+d)/6
    # A photon that arrives by window cannot travel radially farther than sqrt(2)*window.
    jmin = background(r0-math.sqrt(2)*window)[0]
    matter_lower = min(window, jmin*abs(y[1]))
    return {"emitter_r_over_tau": r0, "receiver_r_over_tau": float(y[0]),
            "receiver_azimuth_rad": float(y[1]), "fast_characteristic_time_over_tau": duration,
            "matter_time_lower_bound_over_tau_to_numerical_endpoint": matter_lower,
            "characteristic_advance_lower_estimate_over_tau": matter_lower-duration,
            "frozen_cutoff_required": "not determined; no resolved physical packet demonstrated"}


def circular_front(n=64):
    """Interior minimum of optical ring radius gives a geodesic, not a forced relay."""
    def optical(x):
        return background(x)[0]/math.sqrt(np.linalg.eigvalsh(symbols(x)[1])[1])
    lo, hi, witness = .375, 1., .675
    edge_values = [optical(lo), optical(hi)]
    interior = optical(witness)
    if not interior < min(edge_values+[math.log(3)]):
        raise ArithmeticError("no interior-below-throat optical radius witness")
    for _ in range(n):
        l, r = (2*lo+hi)/3, (lo+2*hi)/3
        if optical(l) < optical(r):
            hi = r
        else:
            lo = l
    x = (lo+hi)/2
    slope_step = 1e-4
    w = hamiltonian(x,0)[0]
    hxx = (hamiltonian(x+slope_step,0)[0]+hamiltonian(x-slope_step,0)[0]-2*w)/slope_step**2
    hpp = hamiltonian(x,slope_step)[1]/slope_step
    growth = math.sqrt(max(0., -hxx*hpp))
    t_mode = math.pi*optical(x)
    t_matter_floor = math.pi*math.log(3)
    return {"interior_witness_x": witness, "optical_radius_witness_over_tau": interior,
            "optical_radius_at_bracket_edges_over_tau": edge_values,
            "orbit_r_over_tau": x, "orbit_optical_radius_over_tau": optical(x),
            "characteristic_half_circle_time_over_tau": t_mode,
            "matter_half_circle_floor_over_tau": t_matter_floor,
            "matter_half_circle_upper_over_tau": math.pi*background(x)[0],
            "lead_from_interior_witness_over_tau": t_matter_floor-math.pi*interior,
            "local_hrr_residue_fraction": angular_readout(x)["fast_hrr_residue_fraction"],
            "radial_eikonal_instability_exponent_times_tau": growth,
            "radial_linearized_growth_over_half_circle": math.exp(growth*t_mode)}


def antipodal_front(radius=20.):
    """Finite-radius same-end characteristic; no asymptotic extrapolation."""
    if not 7 <= radius <= 24:
        raise ValueError("shooting bracket and precision verified on 7 <= R/tau <= 24")

    def trip(turn, breaks):
        jmin = background(turn)[0]
        impact = jmin/math.sqrt(np.linalg.eigvalsh(symbols(turn)[1])[1])
        def integrand(y, angle):
            x = turn+y*y
            j, _, _, b, *_ = background(x)
            r, A, _ = symbols(x)
            D = b*r
            # H_+=1 iff I - D p_r² - A b_impact²/J² is positive semidefinite and singular.
            E = A*(impact/j)**2
            lam, u = np.linalg.eigh((np.eye(2)-E)/np.sqrt(np.outer(D,D)))
            if lam[0] <= 0:
                raise ArithmeticError("inadmissible radial ray")
            v = u[:,0]/np.sqrt(D)
            v /= np.linalg.norm(v)
            vr = math.sqrt(lam[0])*(v*v@D)
            va = impact*(v@A@v)/j**2
            return 2*y*(va/vr if angle else 1/vr-1)
        stop = math.sqrt(radius-turn)
        edges = tuple(t*stop for t in breaks)
        theta = 2*quad(lambda y: integrand(y,True), 0, stop, edges)
        delay = 2*quad(lambda y: integrand(y,False), 0, stop, edges)-2*turn
        return theta, delay, impact
    splits = (.3,.65)
    lo, hi = 1.42, 1.85
    turn = bisect(lambda x: trip(x,splits)[0]-math.pi,lo,hi)
    angle, delay, impact = trip(turn,splits)
    check, refine, _ = trip(turn,(.18,.36,.6,.82))
    arrival = 2*radius+delay
    lower = 2*background(radius)[0]
    return {"endpoint_r_over_tau": radius, "turn_r_over_tau": turn, "impact_over_tau": impact,
            "angle_rad": angle, "angle_check_abs_error": abs(check-math.pi),
            "characteristic_time_over_tau": arrival, "travel_quadrature_abs_difference": abs(delay-refine),
            "matter_time_floor_over_tau": lower, "lead_estimate_over_tau": lower-arrival}


def run():
    return {"status": "intended stationary linear principal model; not a past signal or a verified usable EFT channel",
            "radial_comparator": radial_control(30.),
            "angular_and_source_samples": [angular_readout(x) for x in (2., 3., 5., 10., 20., -20.)],
            "angular_tail_limit_speed_sq": [.5, 1.], "radial_tail_limit_speed_sq": [1., 1.],
            "circular_characteristic": circular_front(),
            "same_end_antipodal_characteristic": antipodal_front(),
            "short_same_end_front": local_front(),
            "short_same_end_front_refined": local_front(128, 5e-6)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    data = run()
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    rd = data["radial_comparator"]
    lc = data["same_end_antipodal_characteristic"]
    print(f"MRV: axial tensor delay {rd['tensor_minus_matter_over_tau']:.9f} tau/c; "
          f"same-end antipodal characteristic lead >= {lc['lead_estimate_over_tau']:.6e} tau/c "
          "(principal theory, not a physical backward bit)")
