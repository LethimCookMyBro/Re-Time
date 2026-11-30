"""Renormalization-invariant scalar source screen in the exact FKZ product patch."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from fkz_finite_core import C, G, HBAR, UNIT, cap, quad, step
from shell_front import bisect

ZETA_ZERO = 1/(240*math.pi**2)
PLATEAU_HALF = .1


def product_zeta(s):
    """Continuation near s=0 of the Euclidean zeta density at k=mu=1."""
    a = .25
    thermal = quad(lambda u: u*(u*u+a)**(1-s)/(math.exp(2*math.pi*u)+1), 0, 12)
    return (a**(2-s)/(2*(s-2))-2*thermal)/(8*math.pi**2*(s-1))


def vacuum_coefficient():
    """Dimensionless rho/(hbar*c*k^4) at mu=k with no finite local shift."""
    a = .25
    thermal = quad(lambda u: u*(u*u+a)*(math.log(u*u+a)-1)/(math.exp(2*math.pi*u)+1), 0, 12)
    return (-(a*a/4)*(1.5-math.log(a))+2*thermal)/(16*math.pi**2)


def product_stress(k, mu, finite_shift=0.):
    """Reference vacuum stress in a declared local zeta convention."""
    if not (0 < k < math.inf and 0 < mu < math.inf and math.isfinite(finite_shift)):
        raise ValueError("require finite positive inverse lengths and finite shift")
    scale = HBAR*C*k**4
    rho = scale*(vacuum_coefficient()+ZETA_ZERO*(math.log(k)-math.log(mu))+finite_shift)
    return {"rho_J_m3": rho, "p_parallel_J_m3": -rho,
            "p_transverse_J_m3": rho+scale*ZETA_ZERO/2,
            "rho_minus_p_transverse_J_m3": -scale*ZETA_ZERO/2,
            "trace_J_m3": scale*ZETA_ZERO}


def clamped_mode():
    """Even first clamped-beam mode on [-1,1]; ratio ||g''||²/||g||²=lambda^4."""
    return bisect(lambda z: math.tan(z)+math.tanh(z), math.pi/2+1e-5, math.pi)


def cmc_scalar_probe(a, b, k):
    """Constructive DEC control, changing the full collar to a cosmological end."""
    # S'<=8, |S''|<=120; the angular warp is supported on r>=.7*b.
    lower_spatial_R = -2*(k*k+((k*b)**2+3200)/(b*(a-b)))
    expansion = 1.01*math.sqrt(-lower_spatial_R/6)
    path = a/4
    redshift_factor = math.sqrt(1+2*expansion*path)
    # The center chart can use radius (a-b)/2; the detector plus its light cone uses 3a/8.
    chart_clear = 3*a/8 < (a-b)/2
    reach = 1/(2*expansion)
    r0, r1 = 2*a, 3*a
    m0 = expansion**2*r0**3/2
    m_inf = m0+(3/2)*expansion**2*quad(lambda r: r*r*(1-step((r-r0)/(r1-r0))[0])**2, r0, r1)
    rg = 2*m_inf
    return {"spatial_R_lower_per_m2": lower_spatial_R,
            "constant_K_expansion_per_m": expansion,
            "scalar_pi2_lower_per_m2": lower_spatial_R+6*expansion**2,
            "end_scalar_pi2_per_m2": 6*expansion**2,
            "reflection_sphere_future_expansions_per_m": [2*expansion, 2*expansion],
            "flrw_clock_to_bang_or_crunch_s": 1/(3*C*expansion),
            "contracting_comoving_reach_m": reach,
            "cross_disc_axis_path_m": path, "cross_disc_chart_clear": chart_clear,
            "expanding_cross_disc_transit_s": (redshift_factor**3-1)/(3*C*expansion) if chart_clear else None,
            "expanding_cross_disc_frequency_received_over_emitted": 1/redshift_factor if chart_clear else None,
            "contracting_same_axis_transit_excluded": reach < path and chart_clear,
            "asymptotically_flat_variant": {
                "matter_matching_r0_m": r0, "matter_cutoff_r1_m": r1,
                "ADM_mass_each_end_kg": m_inf*C*C/G,
                "vacuum_schwarzschild_radius_m": rg, "inner_match_compactness": 2*m0/r0,
                "contracting_match_future_expansions_per_m": [-2*expansion+2/r0, -2*expansion-2/r0],
                "contracting_vacuum_separator_exists": r1 < rg,
                "localized_scalar_preserves_axial_forward_control": chart_clear},
            "end": "non-vacuum stiff-fluid FLRW, not the flat-spacetime FKZ collar"}


def screen(a=1., b=.01, beta=.09):
    """Einstein gravity plus curvature-squared terms, Lambda=0; local Hadamard states."""
    if not 0 < beta < PLATEAU_HALF:
        raise ValueError("support must fit strictly in the exact product diamond")
    k = cap(a, b)[0]/b
    length = beta*b
    eig = clamped_mode()
    stress = product_stress(k, k)
    required = UNIT*k*k
    gap_vac = -stress["rho_minus_p_transverse_J_m3"]
    q_coeff = HBAR*C*eig**4/(24*math.pi**2)
    difference_cost = q_coeff/length**4
    single_critical = (q_coeff/(required-gap_vac))**.25 if required > gap_vac else None
    return {
        "status": "necessary local source test; no backward signal or claim about general wormholes",
        "ring_radius_m": a, "cap_proper_radius_m": b, "k_per_m": k,
        "sample_half_width_m": length, "sample_half_duration_s": length/C,
        "sampler_eigenvalue": eig, "sampler_derivative_ratio_times_length4": eig**4,
        "zeta0_over_k4": ZETA_ZERO, "zeta_ground_convention_mu_equals_k": stress,
        "required_D_J_m3": -required, "reference_D_J_m3": -gap_vac,
        "D_difference_cost_upper_J_m3": difference_cost,
        "state_independent_min_species_necessary": required/(gap_vac+difference_cost),
        "single_scalar_critical_half_width_m": single_critical,
        "single_scalar_critical_half_duration_s": single_critical/C if single_critical is not None else None,
        "homogeneous_vacuum_trace_species_necessary": 2*required/stress["trace_J_m3"],
        "separate_classical_cmc_scalar_probe": cmc_scalar_probe(a, b, k),
        "assumptions": ["exact R^(1,1) x H^2 plateau in common globally hyperbolic diamond",
                        "free minimal massless scalars in Hadamard states with standard kinetic sign",
                        "Einstein G fixed, Lambda=0; all local curvature-squared ambiguity cancels in D",
                        "other sources, if present, obey DEC and cannot lower D"]
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    data = screen()
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(f"FKZ invariant-D screen: N >= {data['state_independent_min_species_necessary']:.6e}; "
          f"one-field critical half-window {data['single_scalar_critical_half_duration_s']:.6e} s; "
          "earlier independently selectable bit = NOT_DEMONSTRATED")
