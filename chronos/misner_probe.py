"""Misner–AdS3 brane: exact reduced classical test-KG and ray diagnostics.

The scalar is minimally coupled, massless, chi-independent, with finite
angular Fourier bandwidth and freely specified Cauchy data. No detector,
quantum state, local emitter, or incremental backreaction is modeled.
"""

from __future__ import annotations

import argparse
import cmath
import csv
import json
import math
from pathlib import Path

PERIOD = math.pi  # smooth bulk cap rho0=1 => alpha=2 and Delta=pi
EMIT_RADIUS = 0.8


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def metric_factor(r: float, mu: float) -> float:
    require(0 < r < 1 and 0 < mu < math.inf, "require 0 < r < 1 and finite mu > 0")
    return 1 - r * r + mu / r


def optical_potential(r: float, mu: float) -> float:
    f = metric_factor(r, mu)
    x = mu / r
    return -r * r + x / 4 - (2 * r * r + x) ** 2 / (16 * f)


def limiting_potential(zeta: float) -> float:
    require(0 < zeta < math.inf, "require finite optical distance > 0")
    t = math.exp(-zeta)
    return t * (1 + t + t * t) / math.expm1(-2 * zeta) ** 2


def ray_frequency(r: float, mu: float, angular_ray: float, p_chi: float = 0.0,
                  p_phi: float = 0.0) -> float:
    """Local -k.U, for k directed only along r and phi, and arbitrary observer."""
    require(angular_ray != 0 and all(map(math.isfinite, (angular_ray, p_chi, p_phi))),
            "ray needs nonzero angular momentum; inputs must be finite")
    x = p_chi / math.sqrt(metric_factor(r, mu))
    y = math.copysign(1.0, angular_ray) * p_phi / r
    gamma = math.hypot(1, x, y)
    doppler = (1 + x * x) / (gamma + y) if y >= 0 else gamma - y
    return abs(angular_ray) / r * doppler


def _z(r: float, mu: float) -> float:
    return 2 * math.asinh(math.sqrt(r / mu))


def _radius(z: float, mu: float) -> float:
    return mu * math.sinh(z / 2) ** 2


def _optical_density(z: float, mu: float) -> float:
    r = _radius(z, mu)
    return 1 / math.sqrt(1 - r ** 3 / (mu + r))


def optical_angle(r0: float, r1: float, mu: float, steps: int = 2048) -> float:
    require(0 <= r0 <= r1 < 1 and 0 < mu < math.inf, "radii must stay in the chronal interior")
    require(steps >= 4 and steps % 4 == 0, "extrapolated Simpson requires a positive multiple of four")
    z0, z1 = _z(r0, mu), _z(r1, mu)
    dz = (z1 - z0) / steps
    values = [_optical_density(z0 + i * dz, mu) for i in range(steps + 1)]

    def simpson(stride):
        return stride * dz / 3 * math.fsum(
            (1 if i in (0, steps) else 4 if (i // stride) % 2 else 2) * values[i]
            for i in range(0, steps + 1, stride)
        )

    fine = simpson(1)
    return fine + (fine - simpson(2)) / 15


def radius_for_angle(angle: float, mu: float, r_emit: float = EMIT_RADIUS) -> float:
    require(0 <= angle < optical_angle(0, r_emit, mu), "angle must lie strictly before singularity")
    lo, hi = 0.0, _z(r_emit, mu)
    for _ in range(50):
        z = (lo + hi) / 2
        if optical_angle(_radius(z, mu), r_emit, mu) > angle:
            lo = z
        else:
            hi = z
    return _radius(hi, mu)


def _coefficients(z: float, mu: float, formulation: str) -> tuple[float, float, float]:
    r = _radius(z, mu)
    if formulation == "canonical":
        d = _optical_density(z, mu)
        return (-d, d, -d * optical_potential(r, mu))
    p = mu + r - r ** 3
    dr_dz = math.sqrt(r * (mu + r))
    return (dr_dz / p, -dr_dz / r, 0.0)


def _canonical_start(r: float, mu: float) -> tuple[float, float, float]:
    f = metric_factor(r, mu)
    b = math.sqrt(f)
    a = math.sqrt(b)
    # a_tau/a for increasing optical time tau from emission
    log_adot = (2 * r * r + mu / r) / (4 * b)
    return a, b, log_adot


def _evolve(states: list[tuple[complex, complex]], jsq: list[float], z0: float, z1: float,
            mu: float, steps: int, formulation: str) -> list[tuple[complex, complex]]:
    step = (z1 - z0) / steps
    left = _coefficients(z0, mu, formulation)
    for i in range(steps):
        center = _coefficients(z0 + (i + 0.5) * step, mu, formulation)
        right = _coefficients(z0 + (i + 1) * step, mu, formulation)
        a, b, c = left
        am, bm, cm = center
        ae, be, ce = right
        for k, sq in enumerate(jsq):
            u, v = states[k]
            q0, q1, q2 = b * sq + c, bm * sq + cm, be * sq + ce
            l1, l2 = a * v, q0 * u
            m1, m2 = am * (v + step * l2 / 2), q1 * (u + step * l1 / 2)
            n1, n2 = am * (v + step * m2 / 2), q1 * (u + step * m1 / 2)
            r1, r2 = ae * (v + step * n2), q2 * (u + step * n1)
            states[k] = (u + step * (l1 + 2 * m1 + 2 * n1 + r1) / 6,
                         v + step * (l2 + 2 * m2 + 2 * n2 + r2) / 6)
        left = right
    return states


def mode_states(r_emit: float, radii: list[float], mu: float, modes: list[int],
                mesh_density: int, formulation: str = "canonical") -> list[list[tuple[complex, complex]]]:
    """Return (v, dv/dtau) for descending radii, via either original KG or canonical ODE."""
    require(formulation in ("canonical", "radial_flux") and mesh_density > 0, "invalid integrator options")
    require(bool(modes) and all(isinstance(m, int) and m > 0 for m in modes), "require positive integer mode numbers")
    require(bool(radii) and 0 < radii[-1] <= radii[0] < r_emit < 1
            and all(a > b for a, b in zip(radii, radii[1:])), "radii must descend strictly below emission")
    js = [2 * math.pi * m / PERIOD for m in modes]
    jsq = [j * j for j in js]
    ae, be, le = _canonical_start(r_emit, mu)
    states = ([(1 + 0j, -1j * j) for j in js] if formulation == "canonical"
              else [(1 / ae + 0j, be / ae * (1j * j + le)) for j in js])
    results = []
    zprev = _z(r_emit, mu)
    for r in radii:
        z = _z(r, mu)
        steps = max(1, math.ceil(mesh_density * (zprev - z)))
        _evolve(states, jsq, zprev, z, mu, steps, formulation)
        if formulation == "canonical":
            results.append(states[:])
        else:
            a, b, log_adot = _canonical_start(r, mu)
            results.append([(a * u, a * log_adot * u - a * p / b) for u, p in states])
        zprev = z
    return results


def finite_band_packet(states: list[tuple[complex, complex]], modes: list[int],
                       r: float, mu: float, elapsed: float, center: float, width: float) -> dict:
    """At phi=0, reconstruct the analytic signal from normalized Fourier weights."""
    w = [math.exp(-((m - center) / width) ** 2 / 2) for m in modes]
    norm = math.fsum(w)
    a = metric_factor(r, mu) ** 0.25
    value = sum(weight * model[0] for weight, model in zip(w, states)) / (a * norm)
    zero_q = sum(weight * cmath.exp(-2j * math.pi * m * elapsed / PERIOD)
                 for weight, m in zip(w, modes)) / (a * norm)
    return {"kg_real_field": value.real, "kg_analytic_magnitude": abs(value),
            "ray_reference_magnitude": abs(zero_q), "kg_minus_ray_complex_abs": abs(value - zero_q)}


def build(output: Path) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    delta, n = 0.08, 3
    c_e = 8 * EMIT_RADIUS / (1 + math.sqrt(1 - EMIT_RADIUS ** 2))
    mu = c_e * math.exp(-n * PERIOD - delta)
    angles = [n * PERIOD + i * .005 for i in range(-16, 15)]
    radii = [radius_for_angle(t, mu) for t in angles]
    idx = angles.index(n * PERIOD)
    recv = radii[idx]
    low, high = list(range(1, 9)), list(range(19, 30))
    modes = low + high
    solution = mode_states(EMIT_RADIUS, radii, mu, modes, 6400)
    reference = mode_states(EMIT_RADIUS, [recv], mu, modes, 12800, "radial_flux")[0]
    convergence = []
    for density in (96, 192, 384, 768, 1536, 3072):
        can = mode_states(EMIT_RADIUS, [recv], mu, [3, 24], density)[0]
        ref = [reference[modes.index(m)] for m in (3, 24)]
        convergence.append({"mesh_intervals_per_z": density,
                            "mode3_v_abs_error_vs_flux": abs(can[0][0] - ref[0][0]),
                            "mode24_v_abs_error_vs_flux": abs(can[1][0] - ref[1][0])})
    rows = []
    for r, t, sv in zip(radii, angles, solution):
        for band, mset, states, c, w in (("low", low, sv[:len(low)], 3.5, 1.4),
                                         ("high", high, sv[len(low):], 24.0, 2.3)):
            row = {"band": band, "optical_elapsed": t, "radius": r,
                   "optical_remaining": optical_angle(0, r, mu),
                   "q_potential": optical_potential(r, mu),
                   **finite_band_packet(states, mset, r, mu, t, c, w)}
            rows.append(row)
    scalar_checks = [{
        "n": nn,
        "mu": (q := c_e * math.exp(-nn * PERIOD - delta)),
        "radius": (r := radius_for_angle(nn * PERIOD, q)),
        "local_mode3_omega": ray_frequency(r, q, 6.0),
        "kg_Q_over_j_squared_mode3": optical_potential(r, q) / 36,
        "limit_Q_over_j_squared_mode3": limiting_potential(delta) / 36,
    } for nn in range(2, 10)]
    q_norm_error = max(abs((v.conjugate() * p).imag + 2 * m) / (2 * m)
                       for (v, p), m in zip(solution[idx], modes))
    agreement = max(abs(v[0] - v_ref[0]) for v, v_ref in zip(solution[idx], reference))
    control_mu = 1e-5
    control_r = radius_for_angle(PERIOD, control_mu)
    control = mode_states(EMIT_RADIUS, [control_r], control_mu, modes, 3200)[0]
    waves = output / "misner_probe_packet.csv"
    with waves.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "scope": "classical massless minimally coupled chi-independent brane test KG; no detectability claim",
        "geometry_source": "https://arxiv.org/abs/2109.03611",
        "emit_radius": EMIT_RADIUS, "period": PERIOD, "winding": n, "nominal_delta": delta, "mu": mu,
        "geometric_winding_radius": recv, "remaining_angle_at_winding": optical_angle(0, recv, mu),
        "intrinsic_curvature_at_winding": 12 + 6 * (mu / recv ** 3) ** 2,
        "point_data_at_geometric_winding": [r for r in rows if r["optical_elapsed"] == n * PERIOD],
        "lower_curvature_control": {
            "winding": 1, "mu": control_mu, "geometric_winding_radius": control_r,
            "intrinsic_curvature_at_winding": 12 + 6 * (control_mu / control_r ** 3) ** 2,
            "point_data_at_geometric_winding": [
                {"band": "low", **finite_band_packet(control[:len(low)], low, control_r, control_mu,
                                                       PERIOD, 3.5, 1.4)},
                {"band": "high", **finite_band_packet(control[len(low):], high, control_r, control_mu,
                                                        PERIOD, 24.0, 2.3)},
            ],
        },
        "phase_reference": "v''+j^2 v=0 with same initial canonical data and amplitude conversion, not another metric",
        "frequency_limits_local_only": {
            "comoving": "omega*r=abs(J)", "co_rotating_nonzero_p_phi": "omega->abs(J)/(2*abs(p_phi))",
            "counter_rotating_nonzero_p_phi": "omega*r^2->2*abs(J)*abs(p_phi)",
        },
        "both_formulations_max_mode_abs_agreement_v": agreement,
        "max_relative_wronskian_error": q_norm_error,
        "convergence": convergence, "nonuniformity_at_successive_windings": scalar_checks,
        "packet_rows": len(rows),
    }
    (output / "misner_probe_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    summary = build(args.output)
    print(f"{summary['packet_rows']} probe rows; "
          f"mode agreement {summary['both_formulations_max_mode_abs_agreement_v']:.2e}; "
          f"Wronskian residual {summary['max_relative_wronskian_error']:.2e}.")
    print((args.output / "misner_probe_summary.json").resolve())
