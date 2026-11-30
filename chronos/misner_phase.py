"""Same-geometry winding and curvature phase map for Misner–AdS3.

Metric: Emparan–Tomašević, arXiv:2109.03611v2, section 4, kappa=-1 brane
interior. Lengths and proper times are divided by the brane AdS scale L3.
The echo protocol never defines a CTC or a future-directed return to the past.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

REFERENCE = "https://arxiv.org/abs/2109.03611"
ADS_K = 12.0
START = 0.8
RHO0 = 1.0


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def cap_parameters(rho0: float) -> tuple[float, float]:
    """A smooth kappa=-1 bulk cap fixes alpha and identification period."""
    require(math.isfinite(rho0) and rho0 > 0, "require rho0 > 0")
    return rho0 * (rho0 * rho0 + 1), 4 * math.pi * rho0 / (3 * rho0 * rho0 + 1)


def bulk_cap_function(rho: float, alpha: float) -> float:
    return rho * rho + 1 - alpha / rho


def check_interval(r_low: float, r_high: float, mu: float) -> None:
    require(all(math.isfinite(v) for v in (r_low, r_high, mu))
            and 0 <= r_low <= r_high < 1 and mu >= 0, "require 0 <= r0 <= r1 < 1 and mu >= 0")


def f_interior(r: float, mu: float) -> float:
    check_interval(r, r, mu)
    require(r > 0, "r=0 is not in the chosen interior chart")
    return 1 - r * r + mu / r


def curvature(r: float, mu: float) -> dict:
    check_interval(r, r, mu)
    require(r > 0, "evaluate curvature only at an interior event")
    x = mu / r ** 3
    return {"ricci_scalar": -6.0, "ricci_sq": 12 + 1.5 * x ** 2,
            "kretschmann": ADS_K + 6 * x ** 2, "excess_k": 6 * x ** 2}


def rad_at_curvature(mu: float, kmax: float) -> float:
    require(mu > 0 and math.isfinite(mu) and math.isfinite(kmax) and kmax > ADS_K,
            "require finite mu > 0 and Kmax > 12")
    return math.exp(math.log(mu) / 3 + math.log(6 / (kmax - ADS_K)) / 6)


def simpson_integral(fn, low: float, high: float, tol: float = 1e-11) -> float:
    if low == high:
        return 0.0
    mid = (low + high) / 2
    fa, fm, fb = fn(low), fn(mid), fn(high)
    first = (high - low) * (fa + 4 * fm + fb) / 6

    def recurse(a, b, fa, fm, fb, whole, abserr, depth):
        m = (a + b) / 2
        fl, fr = fn((a + m) / 2), fn((m + b) / 2)
        left = (m - a) * (fa + 4 * fl + fm) / 6
        right = (b - m) * (fm + 4 * fr + fb) / 6
        diff = left + right - whole
        if abs(diff) <= 15 * abserr:
            return left + right + diff / 15
        if depth == 0:
            raise ArithmeticError("adaptive Simpson reached its subdivision limit")
        return (recurse(a, m, fa, fl, fm, left, abserr / 2, depth - 1)
                + recurse(m, b, fm, fr, fb, right, abserr / 2, depth - 1))

    return recurse(low, high, fa, fm, fb, first, tol, 28)


def _u_coordinates(r_low: float, r_high: float, mu: float) -> tuple[float, float]:
    denom = math.sqrt(mu)
    return (math.asinh(math.sqrt(r_low) / denom), math.asinh(math.sqrt(r_high) / denom))


def _u_integrand(u: float, mu: float) -> tuple[float, float]:
    r = (math.sqrt(mu) * math.sinh(u)) ** 2
    return r, 2 / math.sqrt(1 - r ** 3 / (mu + r))


def theta_total(r_low: float, r_high: float, mu: float, tol: float = 1e-11) -> float:
    """Maximum angular reach of any causal curve within the chronal branch."""
    check_interval(r_low, r_high, mu)
    if r_low == r_high:
        return 0.0
    if mu == 0:
        if r_low == 0:
            return math.inf
        antiderivative = lambda r: math.log(r / (1 + math.sqrt(1 - r * r)))
        return antiderivative(r_high) - antiderivative(r_low)
    low, high = _u_coordinates(r_low, r_high, mu)
    return 2 * (high - low) + simpson_integral(lambda t: _u_integrand(t, mu)[1] - 2,
                                               low, high, tol)


def theta_enclosure(r_low: float, r_high: float, mu: float, n: int = 4096) -> tuple[float, float]:
    """Darboux enclosure in exact arithmetic; floating evaluations padded by roundoff slack."""
    check_interval(r_low, r_high, mu)
    require(mu > 0 and n > 0, "enclosure requires positive mu and n")
    low, high = _u_coordinates(r_low, r_high, mu)
    step = (high - low) / n
    base = step * math.fsum(_u_integrand(low + step * i, mu)[1] for i in range(1, n))
    # Analytical monotonicity gives endpoints; slack is not a proof of machine-rounded intervals.
    slack = 1e-12 * max(1.0, abs(base))
    return (base + step * _u_integrand(low, mu)[1] - slack,
            base + step * _u_integrand(high, mu)[1] + slack)


def proper_time(r_low: float, r_high: float, mu: float, p_chi: float = 0.0,
                p_phi: float = 0.0, tol: float = 1e-11) -> float:
    """Elapsed timelike proper time on an infalling geodesic with Killing momenta."""
    check_interval(r_low, r_high, mu)
    require(math.isfinite(p_chi) and math.isfinite(p_phi), "require finite momenta")
    if r_low == r_high:
        return 0.0
    if mu == 0 and p_phi == 0:
        norm = math.hypot(1, p_chi)
        return math.asin(r_high / norm) - math.asin(r_low / norm)
    if mu > 0:
        low, high = _u_coordinates(r_low, r_high, mu)

        def integrate_at(u):
            r, theta_density = _u_integrand(u, mu)
            if r == 0:
                return 0.0
            root_f = math.sqrt(1 - r * r + mu / r)
            factor = math.hypot(1, p_chi / root_f, p_phi / r)
            return r * theta_density / factor

        return simpson_integral(integrate_at, low, high, tol)
    # mu=0 with nonzero tangential momentum: integrate directly in r.
    def integrate_r(r):
        if r == 0:
            return 0.0
        f = 1 - r * r
        return 1 / math.hypot(math.sqrt(f), p_chi, math.sqrt(f) * p_phi / r)

    return simpson_integral(integrate_r, r_low, r_high, tol)


def independent_midpoint(r_low: float, r_high: float, mu: float, n: int) -> tuple[float, float]:
    """Independent x=sqrt(r) integration of angle and zero-momentum proper time."""
    check_interval(r_low, r_high, mu)
    require(mu > 0 and n > 0, "require positive mu and n")
    lo, hi = math.sqrt(r_low), math.sqrt(r_high)
    dx = (hi - lo) / n
    points = [lo + dx * (i + 0.5) for i in range(n)]
    density = [2 / math.sqrt(mu + x * x - x ** 6) for x in points]
    return dx * math.fsum(density), dx * math.fsum(x * x * y for x, y in zip(points, density))


def numerical_curvature(r: float, mu: float, step: float) -> tuple[float, float]:
    """Independent Ricci contraction via numerical Christoffel derivatives."""
    require(0 < 2 * step < min(r, 1 - r), "central stencil must stay inside the chart")
    dim = range(3)
    radial = 1

    def metric(p):
        f = f_interior(p, mu)
        return (f, -1 / f, p * p)

    def christoffel(p):
        g = metric(p)
        plus, minus = metric(p + step), metric(p - step)
        dg = [(a - b) / (2 * step) for a, b in zip(plus, minus)]

        def partial(a, b, c):
            return dg[b] if a == radial and b == c else 0.0

        return [[[0.5 / g[i] * (partial(j, i, k) + partial(k, i, j) - partial(i, j, k))
                  for k in dim] for j in dim] for i in dim]

    g = metric(r)
    here, plus, minus = (christoffel(p) for p in (r, r + step, r - step))
    ricci = []
    for i in dim:
        row = []
        for j in dim:
            part1 = (plus[radial][i][j] - minus[radial][i][j]) / (2 * step)
            part2 = (math.fsum(plus[k][i][k] - minus[k][i][k] for k in dim) / (2 * step)
                     if j == radial else 0.0)
            gamma = math.fsum(here[k][k][m] * here[m][i][j] - here[k][j][m] * here[m][i][k]
                              for m in dim for k in dim)
            row.append(part1 - part2 + gamma)
        ricci.append(row)
    scalar = math.fsum(ricci[i][i] / g[i] for i in dim)
    sq = math.fsum(ricci[i][j] ** 2 / (g[i] * g[j]) for i in dim for j in dim)
    return scalar, 4 * sq - scalar * scalar


def solve_increasing(test, low: float, high: float) -> float:
    """Bisection for the first true on known monotone branches."""
    require(not test(low) and test(high), "first-true point not bracketed")
    for _ in range(72):
        mid = low + (high - low) / 2
        if mid in (low, high):
            break
        if test(mid):
            high = mid
        else:
            low = mid
    return high


def reach(r_start: float, mu: float, kmax: float | None = None) -> tuple[float, float]:
    """Angle and lower radius for observation window (singular limit or finite cut)."""
    check_interval(0, r_start, mu)
    require(r_start > 0 and (kmax is None or (math.isfinite(kmax) and kmax > ADS_K)),
            "require interior start and optional Kmax > 12")
    edge = rad_at_curvature(mu, kmax) if kmax is not None and mu > 0 else 0.0
    if edge >= r_start:
        return 0.0, edge
    return theta_total(edge, r_start, mu), edge


def critical_mu(n: int, r_start: float, period: float, kmax: float | None = None) -> float:
    """Unique positive mu at which n periods exactly exhaust the available angle."""
    require(n > 0 and period > 0 and math.isfinite(period), "require positive winding and period")
    target = n * period
    low, high = -1.0, 1.0
    predicate = lambda log_mu: reach(r_start, math.exp(log_mu), kmax)[0] <= target
    while predicate(low):
        low *= 2
        require(low > -710, "critical mu is below float range")
    while not predicate(high):
        high *= 2
        require(high < 700, "critical mu is above float range")
    return math.exp(solve_increasing(predicate, low, high))


def received_echo(n: int, r_start: float, period: float, mu: float,
                  kmax: float | None = None, tol: float = 1e-9) -> dict:
    """Echo from the emission event to the same comoving observer, or censor."""
    require(n > 0 and period > 0 and math.isfinite(period), "require positive winding and period")
    needed = n * period
    maximum, edge = reach(r_start, mu, kmax)
    if edge >= r_start:
        return {"status": "initial_event_outside_curvature_window", "r_received": None,
                "receiver_elapsed_proper_time": None}
    remaining = maximum - needed
    if abs(remaining) <= tol:
        status = "singular_edge_no_event" if kmax is None else "curvature_cut_at_echo_boundary"
    elif remaining < 0:
        status = "ends_at_singularity_before_echo" if kmax is None else "censored_by_curvature_cut"
    else:
        r = solve_increasing(lambda probe: theta_total(probe, r_start, mu) <= needed,
                             edge, r_start)
        return {"status": "model_echo_received", "r_received": r,
                "receiver_elapsed_proper_time": proper_time(r, r_start, mu),
                "received_k": curvature(r, mu)["kretschmann"]}
    return {"status": status, "r_received": None, "receiver_elapsed_proper_time": None}


def echo_count(theta: float, period: float) -> int:
    require(math.isfinite(theta) and theta >= 0 and math.isfinite(period) and period > 0,
            "finite positive-period window required")
    return max(0, math.ceil(theta / period) - 1)


def build(output: Path) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    alpha, period = cap_parameters(RHO0)
    cuts = [None, 100.0, 1e4]
    phases, threshold_rows, asymptotics = [], [], []
    for kmax in cuts:
        for i in range(61):
            mu = 10 ** (-15 + i / 4)
            angle, edge = reach(START, mu, kmax)
            echo = received_echo(1, START, period, mu, kmax)
            active = edge < START
            enclosed_l, enclosed_u = theta_enclosure(edge, START, mu) if active else (0.0, 0.0)
            phases.append({
                "mu": mu, "ell": mu / alpha, "kmax": kmax, "r_start": START, "r_lower": edge,
                "observational_window": "singular_limit" if kmax is None else "finite_curvature_cut",
                "theta": angle, "theta_darboux_lower": enclosed_l, "theta_darboux_upper": enclosed_u,
                "windings_continuous": angle / period, "echo_count_strict": echo_count(angle, period),
                "count_confirmed_with_darboux": echo_count(enclosed_l, period) == echo_count(enclosed_u, period),
                "first_echo_status": echo["status"], "first_echo_r": echo["r_received"],
                "first_echo_receiver_proper_time": echo["receiver_elapsed_proper_time"],
                "lower_edge_elapsed_proper_time": proper_time(edge, START, mu) if active else None,
                "ctc_onset": "not_in_chronal_component",
            })
        for n in range(1, 7):
            mu = critical_mu(n, START, period, kmax)
            previous = next((row["critical_mu"] for row in threshold_rows
                             if row["kmax"] == kmax and row["n"] == n - 1), None)
            theta, edge = reach(START, mu, kmax)
            scale = 1.0 if kmax is None else 1 / 3
            shape = math.sqrt(1 - START * START)
            c = (math.log(8 * START / (1 + shape)) if kmax is None else
                 math.log(2 * START / (1 + shape)) - math.log(6 / (kmax - ADS_K)) / 6)
            prediction = math.exp((c - n * period) / scale)
            threshold_rows.append({
                "kmax": kmax, "n": n, "critical_mu": mu, "critical_ell": mu / alpha,
                "ratio_to_previous": mu / previous if previous is not None else None,
                "r_edge": edge, "theta_minus_n_period": theta - n * period,
                "leading_asymptotic_mu": prediction,
                "relative_to_asymptotic": mu / prediction - 1,
                "echo_at_threshold": ("singular_edge_no_event" if kmax is None
                                      else "curvature_cut_at_echo_boundary"),
            })
    benchmark_mu = 0.02
    bench_angle, _ = reach(START, benchmark_mu)
    bench_time = proper_time(0, START, benchmark_mu)
    bench_windows = {}
    for kmax in cuts:
        angle, edge = reach(START, benchmark_mu, kmax)
        bench_windows[str(kmax)] = {
            **received_echo(1, START, period, benchmark_mu, kmax),
            "theta_available": angle, "r_lower": edge,
            "same_observer_proper_time_to_lower_limit": proper_time(edge, START, benchmark_mu),
        }
    convergence = []
    for n in (32, 64, 128, 256, 512, 1024, 2048):
        est_theta, est_time = independent_midpoint(0, START, benchmark_mu, n)
        convergence.append({"n": n, "theta_abs_error": abs(est_theta - bench_angle),
                            "proper_time_abs_error": abs(est_time - bench_time)})
    rav, mav = 0.3, 0.2
    curv_analytic = curvature(rav, mav)
    curvature_convergence = []
    for h in (1e-3, 5e-4, 2.5e-4, 1.25e-4, 6.25e-5):
        num_r, num_k = numerical_curvature(rav, mav, h)
        curvature_convergence.append({"h": h, "ricci_scalar_error": abs(num_r + 6),
                                      "kretschmann_error": abs(num_k - curv_analytic["kretschmann"])})
    for r in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
        # Rescale absolute quadrature tolerance with endpoint proper time.
        p0 = proper_time(0, r, benchmark_mu, tol=1e-11 * r ** 1.5)
        p1 = proper_time(0, r, benchmark_mu, p_phi=0.4, tol=1e-11 * r ** 2.5)
        asymptotics.append({
            "r": r, "zero_angular_remaining": p0,
            "zero_angular_over_r_power_1p5": p0 / r ** 1.5,
            "moving_angular_remaining": p1, "moving_angular_over_r_power_2p5": p1 / r ** 2.5,
            "kinvariant_times_remaining_fourth": curvature(r, benchmark_mu)["excess_k"] * p0 ** 4,
        })
    classical_echoes = [received_echo(n, START, period, 0.0) for n in (1, 2, 3)]
    summary = {
        "source": REFERENCE,
        "source_model": "Emparan–Tomašević kappa=-1 brane, positive alpha*ell",
        "units": {"r": "L3", "proper_time": "L3/c", "curvature": "L3^-4",
                  "identification_period": "dimensionless"},
        "normalization": {"rho0": RHO0, "alpha": alpha, "period": period, "r_start": START,
                          "initial_orbit_circumference_over_L3": period * START,
                          "qbtz_bulk_cap_residual": bulk_cap_function(RHO0, alpha)},
        "phase_definition": "same-observer winding null echoes, not CTCs or returns to the past",
        "physical_phase_status": {"chronal_branch": "verified_time_function",
                                  "ctc_or_chronology_horizon": "not_in_chronal_component",
                                  "boundary": "spacelike_curvature_singularity",
                                  "finite_curvature_mask": "observation_cut_not_physical_eft_bound"},
        "phase_rows": len(phases),
        "darboux_count_confirmed": sum(r["count_confirmed_with_darboux"] for r in phases),
        "thresholds": threshold_rows,
        "example": {"mu": benchmark_mu, "ell": benchmark_mu / alpha, "singular_limit_theta": bench_angle,
                    "receiver_time_to_singular_limit": bench_time,
                    "same_observer": bench_windows,
                    "second_echo": received_echo(2, START, period, benchmark_mu)},
        "zero_backreaction_alternate": {"mu": 0.0, "same_period": period,
                                       "chronal_angular_limit": "diverges",
                                       "early_echoes": classical_echoes,
                                       "elapsed_limit": math.asin(START),
                                       "comparison": "alternate classical quotient extension; no cross-model event subtraction"},
        "validation": {"independent_midpoint_at_mu_0p02": convergence,
                       "numeric_christoffel_curvature": curvature_convergence,
                       "proper_time_asymptotics_at_mu_0p02": asymptotics,
                       "theory_remaining_proper_time_coeff_1p5": 2 / (3 * math.sqrt(benchmark_mu)),
                       "theory_remaining_proper_time_coeff_2p5": 2 / (5 * 0.4 * math.sqrt(benchmark_mu)),
                       "theory_excess_k_times_proper_time_fourth": 32 / 27},
    }
    for name, rows in (("misner_phase.csv", phases), ("misner_thresholds.csv", threshold_rows)):
        with (output / name).open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    (output / "misner_summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    results = build(args.output)
    print(f"{results['phase_rows']} phase samples; "
          f"{results['darboux_count_confirmed']} counts confirmed with numerical Darboux checks.")
    print(f"mu={results['example']['mu']}: {results['example']['same_observer']['None']['status']}; "
          f"CTCs {results['physical_phase_status']['ctc_or_chronology_horizon']}")
    print((args.output / "misner_summary.json").resolve())
