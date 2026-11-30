"""CHRONOS finite-acceleration experiment and independent static shell screen.

Run with python experiments.py. No network access or third-party dependencies.
Time is in seconds, exterior distance in light-seconds, proper acceleration
in m/s², and speed inputs are fractions of c. Shell quantities use G=c=1.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import random
from pathlib import Path
from statistics import fmean

C = 299_792_458.0
SEED = 20261130
TOL_S = 1e-10
BASELINE = {"duration_s": 225.0, "peak_beta": 0.8, "distance_ls": 60.0,
            "traveler_beta": 0.8, "delay_s": 2.0, "accel_m_s2": 3e7}
BRIDGE_GATES = ["global_moving_junction", "matter_microphysics",
                "state_specific_qei", "semiclassical_backreaction",
                "global_causality"]


def _require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def proper_velocity(beta: float) -> float:
    _require(math.isfinite(beta) and 0 <= beta < 1, "require 0 <= beta < 1")
    return beta / math.sqrt((1 - beta) * (1 + beta))


def fractional_lag(w: float) -> float:
    """1 - 1/gamma; avoid subtractive cancellation at low velocity."""
    g = math.hypot(1, w)
    if abs(w) > 1:
        return 1 - 1 / g
    return w * w / (g * (1 + g))


def kinetic_cost(w: float) -> float:
    """Peak K/(m*c**2), not propulsion or wormhole construction energy."""
    g = math.hypot(1, w)
    return g - 1 if abs(w) > 1 else w * w / (1 + g)


def _ramp_mean_lag(w: float) -> float:
    if w < 0.01:
        z = w * w
        return z * (1 / 6 + z * (-3 / 40 + z * (5 / 112 - z * 35 / 1152)))
    return 1 - math.asinh(w) / w


def _inputs(duration_s: float, accel_m_s2: float) -> None:
    _require(math.isfinite(duration_s) and duration_s > 0, "require T > 0")
    _require(accel_m_s2 >= 0, "require nonnegative acceleration cap")


def profile(duration_s: float, accel_m_s2: float, w_cap: float = math.inf) -> dict:
    """Optimal |w| profile with rest at 0, T/2, T; each leg mirrors the other."""
    _inputs(duration_s, accel_m_s2)
    _require(w_cap >= 0, "require nonnegative proper-velocity cap")
    if accel_m_s2 == 0 or w_cap == 0:
        peak_w = ramp_s = lag_s = 0.0
    elif accel_m_s2 == math.inf:
        _require(math.isfinite(w_cap), "impulsive case requires finite speed cap")
        peak_w, ramp_s = w_cap, 0.0
        lag_s = duration_s * fractional_lag(peak_w)
    else:
        c_over_a = C / accel_m_s2
        peak_w = min(w_cap, duration_s / (4 * c_over_a))
        ramp_s = min(duration_s / 4, c_over_a * peak_w) if peak_w else 0.0
        lag_s = (4 * ramp_s * _ramp_mean_lag(peak_w)
                 + (duration_s - 4 * ramp_s) * fractional_lag(peak_w))
    g = math.hypot(1, peak_w)
    beta = peak_w / g
    coast_s = duration_s - 4 * ramp_s
    cost = kinetic_cost(peak_w)
    # Integrate v/c in the first half. At w=0, a ramp has zero duration.
    excursion_ls = (2 * ramp_s * cost / peak_w if peak_w else 0.0) + coast_s / 2 * beta
    return {"peak_w": peak_w, "actual_peak_beta": beta, "ramp_s": ramp_s,
            "coast_s": coast_s, "lag_s": lag_s, "turnaround_excursion_ls": excursion_ls,
            "proper_time_s": duration_s - lag_s, "cost_k_over_mc2": cost}


def route(lag_s: float, distance_ls: float, traveler_beta: float, delay_s: float) -> dict:
    _require(all(math.isfinite(x) for x in (lag_s, distance_ls, traveler_beta, delay_s))
             and lag_s >= 0 and distance_ls > 0 and 0 < traveler_beta < 1 and delay_s >= 0,
             "require finite lag >= 0, L > 0, 0 < u/c < 1, delay >= 0")
    external_s = distance_ls / traveler_beta
    h, hn = lag_s - (delay_s + external_s), lag_s - (delay_s + distance_ls)
    selected = "retro_arrival" if h > TOL_S else "zero" if h >= -TOL_S else "late"
    exterior = ("timelike_return_exists" if hn > TOL_S
                else "null_limit" if hn >= -TOL_S else "no_causal_return")
    return {"external_s": external_s, "budget_s": h, "null_limit_budget_s": hn,
            "selected_route": selected, "exterior_limit": exterior,
            "post_trip_departure_offset_min_s": max(h, 0)}


def bisect_first_true(test, low: float, high: float) -> float:
    """Require a bracket for a monotone predicate, preserve the feasible side."""
    _require(not test(low) and test(high), "threshold not bracketed")
    for _ in range(110):
        middle = low + (high - low) / 2
        if middle in (low, high):
            break
        if test(middle):
            high = middle
        else:
            low = middle
    return high


def min_peak_for_lag(duration_s: float, accel_m_s2: float, target_lag_s: float) -> dict | None:
    _inputs(duration_s, accel_m_s2)
    _require(math.isfinite(target_lag_s) and target_lag_s >= 0, "require finite target lag >= 0")
    if target_lag_s == 0:
        return profile(duration_s, accel_m_s2, 0)
    if target_lag_s >= duration_s or accel_m_s2 == 0:
        return None
    if accel_m_s2 == math.inf:
        z = target_lag_s / duration_s
        w = math.sqrt(z * (2 - z)) / (1 - z)
        return profile(duration_s, accel_m_s2, w)
    upper = profile(duration_s, accel_m_s2)
    if target_lag_s > upper["lag_s"]:
        return None
    w = bisect_first_true(
        lambda candidate: profile(duration_s, accel_m_s2, candidate)["lag_s"] >= target_lag_s,
        0.0, upper["peak_w"],
    )
    return profile(duration_s, accel_m_s2, w)


def min_accel_for_lag(duration_s: float, target_lag_s: float, w_cap: float = math.inf) -> float | None:
    _inputs(duration_s, 0)
    _require(math.isfinite(target_lag_s) and target_lag_s >= 0, "require finite target lag >= 0")
    _require(w_cap >= 0, "require nonnegative proper-velocity cap")
    if target_lag_s == 0:
        return 0.0
    optimistic = duration_s * fractional_lag(w_cap)
    if target_lag_s >= optimistic:
        return None
    fraction = target_lag_s / duration_s
    if math.isfinite(w_cap) and fraction > _ramp_mean_lag(w_cap):
        # At the optimum the fixed velocity cap is reached with a nonzero coast.
        gap = w_cap * (fractional_lag(w_cap) - _ramp_mean_lag(w_cap))
        return 4 * C * gap / (optimistic - target_lag_s)
    upper = 1.0
    while _ramp_mean_lag(upper) < fraction:
        upper *= 2
    w = bisect_first_true(lambda candidate: _ramp_mean_lag(candidate) >= fraction, 0.0, upper)
    return 4 * C / duration_s * w


def _shell_inputs(x: float, eta: float) -> None:
    _require(0 <= x < 0.5 and math.isfinite(eta), "require 0 <= x=m/a0 < 1/2 and finite eta")


def shell(x: float, eta: float) -> dict:
    """Static symmetric vacuum-cut Schwarzschild shell, independent of route."""
    _shell_inputs(x, eta)
    f = 1 - 2 * x
    sigma = -math.sqrt(f) / (2 * math.pi)
    p = (1 - x) / (4 * math.pi * math.sqrt(f))
    tangential = (3 * x - 1) / (4 * math.pi * math.sqrt(f))
    vpp = -4 * x - 2 * x * x / f + 2 * (1 + 2 * eta) * (3 * x - 1)
    sec_sum = x / (2 * math.pi * math.sqrt(f))
    radial_nec = sigma >= 0
    tangential_nec = tangential >= 0
    return {"a_sigma": sigma, "a_p": p, "a_sigma_plus_p": tangential, "a_sigma_plus_2p": sec_sum,
            "a_radial_nec_weight": sigma, "nec_cost_minus_a_sigma": -sigma, "a2_vpp": vpp,
            "shell_exterior_pass": True, "radial_nec_pass": radial_nec,
            "tangential_nec_pass": tangential_nec, "full_nec_pass": radial_nec and tangential_nec,
            "wec_pass": radial_nec and tangential_nec, "dec_pass": sigma >= abs(p),
            "sec_pass": radial_nec and tangential_nec and sec_sum >= 0,
            "linear_radial_stability_pass": vpp > 0,
            "closure_screen_pass": 0 <= eta <= 1}


def shell_potential(radius_ratio: float, x: float, eta: float) -> float:
    """Independent conservation-integrated V using p=p0+eta*(sigma-sigma0)."""
    _shell_inputs(x, eta)
    _require(math.isfinite(radius_ratio) and radius_ratio > 2 * x,
             "perturbed shell must remain finite and outside the horizon")
    state = shell(x, eta)
    log_ratio = math.log(radius_ratio)
    exponent = 1 + eta
    evo = -2 * log_ratio if exponent == 0 else math.expm1(-2 * exponent * log_ratio) / exponent
    a0_sigma = state["a_sigma"] + state["a_sigma_plus_p"] * evo
    return 1 - 2 * x / radius_ratio - (2 * math.pi * radius_ratio * a0_sigma) ** 2


def dynamic_shell_area_energy(time: float) -> tuple[float, float, float]:
    """Manufactured radial trajectory; dynamic junction stress, with a0=1."""
    a = 1 + 0.1 * math.sin(time)
    a_dot = 0.1 * math.cos(time)
    a_ddot = -0.1 * math.sin(time)
    mass = 0.25
    norm = math.sqrt(1 - 2 * mass / a + a_dot * a_dot)
    sigma = -norm / (2 * math.pi * a)
    p = (1 - mass / a + a_dot * a_dot + a * a_ddot) / (4 * math.pi * a * norm)
    area = 4 * math.pi * a * a
    return sigma * area, area, p


def optical_latency(z: float, station_r_over_m: float) -> float:
    """Coordinate light-crossing time over M for z=log[(a-2M)/(R-2M)]."""
    _require(math.isfinite(station_r_over_m) and station_r_over_m > 2
             and math.isfinite(z) and z <= 0, "require R/M > 2 and finite z <= 0")
    return -2 * (station_r_over_m - 2) * math.expm1(z) - 4 * z


def optical_state(z: float, station_r_over_m: float, throat_beta: float) -> dict:
    """Separate static Schwarzschild benchmark; endpoints share Killing-time units."""
    _require(0 < throat_beta <= 1, "require 0 < throat beta <= 1")
    time = optical_latency(z, station_r_over_m)
    gap = (station_r_over_m - 2) * math.exp(z)
    radius = 2 + gap
    _require(radius > 2, "a/M is too close to 2 to represent in this precision")
    root_f = math.sqrt(gap / radius)
    sigma_m = -root_f / (2 * math.pi * radius)
    return {"log_relative_horizon_gap": z, "horizon_gap_over_m": gap, "a_over_m": radius,
            "throat_beta": throat_beta, "null_time_over_m": time,
            "selected_time_over_m": time / throat_beta, "abs_shell_mass_over_m": 2 * radius * root_f,
            "m_times_sigma": sigma_m, "m_times_p": (1 - 1 / radius) / (4 * math.pi * radius * root_f),
            "m_times_radial_anec_over_killing_energy": sigma_m / root_f, "radial_nec_pass": False}


def minimize_shell_mass(margin_over_m: float, station_r_over_m: float, throat_beta: float) -> dict | None:
    """Minimize |m_shell| with fixed positive latency budget and 2M < a < R."""
    _require(math.isfinite(margin_over_m) and 0 < throat_beta <= 1, "require finite margin and 0 < beta <= 1")
    if margin_over_m <= 0:
        return None  # a=R at equality is only a degenerate, excluded limit.
    allowed_optical = margin_over_m * throat_beta
    z = bisect_first_true(lambda point: optical_latency(point, station_r_over_m) <= allowed_optical,
                          -allowed_optical / 4 - 1, 0)
    return optical_state(z, station_r_over_m, throat_beta)


def optical_validation(a_over_m: float, station_r_over_m: float) -> list[dict]:
    """Uniform midpoint on r, integrating geometrical dt/dr independently of log."""
    expected = optical_latency(math.log((a_over_m - 2) / (station_r_over_m - 2)), station_r_over_m)
    result = []
    for n in (32, 64, 128, 256, 512, 1024, 2048):
        width = (station_r_over_m - a_over_m) / n
        values = (1 + 2 / (a_over_m + (i + 0.5) * width - 2) for i in range(n))
        approx = 2 * width * math.fsum(values)
        result.append({"n_per_side": n, "estimate_over_m": approx, "abs_error_over_m": abs(expected - approx)})
    return result


def numerical_lag(duration_s: float, accel_m_s2: float, w_cap: float, n_per_ramp: int) -> float:
    # Independently integrate d(tau)/dt; each uniform ramp mesh avoids a derivative kink.
    _require(isinstance(n_per_ramp, int) and n_per_ramp > 0, "require positive integer mesh count")
    result = profile(duration_s, accel_m_s2, w_cap)
    w, ramp, coast = result["peak_w"], result["ramp_s"], result["coast_s"]
    tau_ramp = ramp * math.fsum(1 / math.hypot(1, w * (i + 0.5) / n_per_ramp)
                               for i in range(n_per_ramp)) / n_per_ramp
    return duration_s - (4 * tau_ramp + coast / math.hypot(1, w))


def evaluate(case: dict) -> dict:
    duration, beta, accel = (case[k] for k in ("duration_s", "peak_beta", "accel_m_s2"))
    w = proper_velocity(beta)
    finite = profile(duration, accel, w)
    geo = shell(case["compactness"], case["eta"])
    r = route(finite["lag_s"], case["distance_ls"], case["traveler_beta"], case["delay_s"])
    selected_pass = r["selected_route"] != "late"
    classical_pass = (geo["shell_exterior_pass"] and geo["closure_screen_pass"]
                      and geo["linear_radial_stability_pass"] and geo["full_nec_pass"])
    # No absent bridge can be turned into a physical pass. Keep unknowns distinct from fails.
    return {**case, **finite, **r, **geo,
            "impulsive_budget_s": route(duration * fractional_lag(w), case["distance_ls"],
                                        case["traveler_beta"], case["delay_s"])["budget_s"],
            "selected_closed_path_pass": selected_pass,
            "classical_screen_pass": classical_pass,
            "bridge_state": "unknown_not_solved",
            "fully_verified_physical": False}


BROAD = {
    "duration_s": (120.0, 360.0), "peak_beta": (0.55, 0.95),
    "distance_ls": (40.0, 90.0), "traveler_beta": (0.55, 0.95),
    "delay_s": (0.5, 5.0), "accel_m_s2": (1e7, 5e7),
    "compactness": (0.02, 0.49), "eta": (0.0, 1.0),
}
LOCAL = {
    "duration_s": (215.0, 235.0), "peak_beta": (0.78, 0.82),
    "distance_ls": (56.0, 64.0), "traveler_beta": (0.76, 0.84),
    "delay_s": (1.0, 3.0), "accel_m_s2": (2.5e7, 3.5e7),
}


def grid(bounds: dict, count: int):
    _require(count > 1, "grid requires at least two levels")
    levels = ([lo + (hi - lo) * i / (count - 1) for i in range(count)]
              for lo, hi in bounds.values())
    for values in itertools.product(*levels):
        yield dict(zip(bounds, values))


def lhs(bounds: dict, count: int, seed: int):
    _require(count > 0, "LHS requires at least one sample")
    rng = random.Random(seed)
    columns = []
    for lo, hi in bounds.values():
        values = [lo + (hi - lo) * (i + rng.random()) / count for i in range(count)]
        rng.shuffle(values)
        columns.append(values)
    for values in zip(*columns):
        yield dict(zip(bounds, values))


def _ranks(values: list[float]) -> list[float]:
    ranks = [0.0] * len(values)
    order = sorted(range(len(values)), key=values.__getitem__)
    start = 0
    while start < len(order):
        end = start + 1
        while end < len(order) and values[order[end]] == values[order[start]]:
            end += 1
        for index in order[start:end]:
            ranks[index] = (start + end - 1) / 2
        start = end
    return ranks


def spearman(xs: list[float], ys: list[float]) -> float | None:
    rx, ry = _ranks(xs), _ranks(ys)
    mid = (len(xs) - 1) / 2
    cov = sum((x - mid) * (y - mid) for x, y in zip(rx, ry))
    denom = math.sqrt(sum((x - mid) ** 2 for x in rx) * sum((y - mid) ** 2 for y in ry))
    return cov / denom if denom else None


def quantiles(values: list[float]) -> dict:
    ordered = sorted(values)
    result = {}
    for q in (0.05, 0.50, 0.95):
        i = q * (len(ordered) - 1)
        lower, upper = math.floor(i), math.ceil(i)
        result[f"q{int(100 * q):02d}"] = ordered[lower] + (i - lower) * (ordered[upper] - ordered[lower])
    return result


def counts(cases: list[dict]) -> dict:
    return {
        "n": len(cases),
        "selected_retro": sum(r["selected_route"] == "retro_arrival" for r in cases),
        "selected_zero": sum(r["selected_route"] == "zero" for r in cases),
        "selected_late": sum(r["selected_route"] == "late" for r in cases),
        "exterior_timelike_exists": sum(r["exterior_limit"] == "timelike_return_exists" for r in cases),
        "exterior_null_limit": sum(r["exterior_limit"] == "null_limit" for r in cases),
        "exterior_no_return": sum(r["exterior_limit"] == "no_causal_return" for r in cases),
        "impulsive_retro": sum(r["impulsive_budget_s"] > TOL_S for r in cases),
        "impulsive_retro_fails_finite_route": sum(r["impulsive_budget_s"] > TOL_S
                                                 and not r["selected_closed_path_pass"] for r in cases),
        "tangential_nec_pass": sum(r["tangential_nec_pass"] for r in cases),
        "radial_nec_pass": sum(r["radial_nec_pass"] for r in cases),
        "full_nec_pass": sum(r["full_nec_pass"] for r in cases),
        "wec_pass": sum(r["wec_pass"] for r in cases),
        "dec_pass": sum(r["dec_pass"] for r in cases),
        "sec_pass": sum(r["sec_pass"] for r in cases),
        "linear_radial_stability_pass": sum(r["linear_radial_stability_pass"] for r in cases),
        "selected_and_classical_screen_pass": sum(r["selected_closed_path_pass"]
                                                 and r["classical_screen_pass"] for r in cases),
        "fully_verified_physical": sum(r["fully_verified_physical"] for r in cases),
        "bridge_unknown": sum(r["bridge_state"] == "unknown_not_solved" for r in cases),
    }


def pareto(cases: list[dict], keys: tuple[str, ...], signs: tuple[int, ...]) -> list[dict]:
    """Strict componentwise nondominance; signs orient all objectives to max."""
    points = [(tuple(row[k] * s for k, s in zip(keys, signs)), row) for row in cases]
    # Lexicographic descending: later points cannot strictly dominate an earlier one.
    points.sort(key=lambda p: p[0], reverse=True)
    front = []
    for point, row in points:
        if not any(other != point and all(a >= b for a, b in zip(other, point)) for other, _ in front):
            front.append((point, row))
    return [row for _, row in front]


def validation() -> dict:
    duration, accel = BASELINE["duration_s"], BASELINE["accel_m_s2"]
    w_cap = proper_velocity(BASELINE["peak_beta"])
    expected = profile(duration, accel, w_cap)["lag_s"]
    quad = [{"n_per_ramp": n, "estimate_s": numerical_lag(duration, accel, w_cap, n)}
            for n in (16, 32, 64, 128, 256, 512, 1024, 2048)]
    for q in quad:
        q["absolute_error_s"] = abs(expected - q["estimate_s"])
    tests = [(0.1, 0.2), (0.333, 0.5), (0.4, 0.9), (0.4, 4.0), (0.12, -1.0)]
    fd, conservation = [], []
    for h in (1e-2, 5e-3, 2.5e-3, 1.25e-3, 6.25e-4):
        err = []
        for x, eta in tests:
            vm, v0, vp = (shell_potential(r, x, eta) for r in (1 - h, 1, 1 + h))
            err.append(abs((vp - 2 * v0 + vm) / h ** 2 - shell(x, eta)["a2_vpp"]))
        fd.append({"h_over_a0": h, "max_abs_error": max(err)})
        residuals = []
        for t in (0.1, 0.4, 0.7, 1.3, 2.2):
            um, am, _ = dynamic_shell_area_energy(t - h)
            up, ap, _ = dynamic_shell_area_energy(t + h)
            _, _, p = dynamic_shell_area_energy(t)
            residuals.append(abs((up - um + p * (ap - am)) / (2 * h)))
        conservation.append({"proper_time_step_over_a0": h, "max_abs_residual": max(residuals)})
    rng = random.Random(SEED + 2)
    trial_failures = 0
    smooth_best = 0.0
    for _ in range(512):
        coeff = [rng.uniform(-1, 1) for _ in range(4)]
        amplitude = sum(abs(b) for b in coeff)
        slope = 2 * math.pi / duration * sum(n * abs(b) for n, b in enumerate(coeff, 1))
        scale = min(w_cap / amplitude, accel / C / slope)
        steps = 256
        losses = (fractional_lag(scale * sum(b * math.sin(n * math.pi * (i + 0.5) / steps)
                                           for n, b in enumerate(coeff, 1)))
                  for i in range(steps))
        value = duration * fmean(losses)
        smooth_best = max(smooth_best, value)
        trial_failures += value > expected + 1e-7
    return {
        "quadrature": quad, "finite_difference_vpp": fd, "dynamic_conservation": conservation,
        "smooth_profile_falsification": {"n": 512, "best_lag_s": smooth_best,
                                         "analytic_bound_s": expected, "violations": trial_failures},
        "outside_closure_falsification": {"compactness": 0.4, "eta": 4.0, **shell(0.4, 4.0)},
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(output: Path) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    swept = [evaluate(dict(case_id=f"grid-{i:05d}", **case))
             for i, case in enumerate(grid(BROAD, 3))]
    sampled = [evaluate(dict(case_id=f"lhs-{i:05d}", **case))
               for i, case in enumerate(lhs(BROAD, 4096, SEED))]
    locals_ = [evaluate(dict(case_id=f"local-{i:05d}", **case, compactness=0.34, eta=0.5))
               for i, case in enumerate(lhs(LOCAL, 4096, SEED + 1))]
    extra_seed = [evaluate(dict(case_id=f"local-repeat-{i:05d}", **case, compactness=0.34, eta=0.5))
                  for i, case in enumerate(lhs(LOCAL, 4096, SEED + 3))]
    keys = ("budget_s", "cost_k_over_mc2", "nec_cost_minus_a_sigma", "a2_vpp")
    exploratory = pareto([r for r in swept + sampled if r["selected_closed_path_pass"]],
                         keys, (1, -1, -1, 1))
    fixed = []
    duration, accel = BASELINE["duration_s"], BASELINE["accel_m_s2"]
    lag_offset = BASELINE["delay_s"] + BASELINE["distance_ls"] / BASELINE["traveler_beta"]
    beta = BASELINE["peak_beta"]
    for i in range(201):
        cap = 0.99 * i / 200
        w_cap = proper_velocity(cap)
        state = profile(duration, accel, w_cap)
        fixed.append({"case_id": i, "peak_beta_cap": cap, **state,
                      "budget_s": state["lag_s"] - lag_offset,
                      "impulsive_budget_s": duration * fractional_lag(w_cap) - lag_offset})
    fixed_front = pareto(fixed, ("budget_s", "cost_k_over_mc2"), (1, -1))
    unique = {(row["actual_peak_beta"], row["budget_s"]): row for row in reversed(fixed_front)}
    fixed_front = sorted(unique.values(), key=lambda r: r["cost_k_over_mc2"])
    base_args = (BASELINE["distance_ls"], BASELINE["traveler_beta"], BASELINE["delay_s"])
    ideal = profile(duration, math.inf, proper_velocity(beta))
    finite = profile(duration, accel, proper_velocity(beta))
    thresholds = []
    for r, target_lag in (("null_limit", BASELINE["distance_ls"] + BASELINE["delay_s"]),
                          ("selected_zero", lag_offset), ("selected_plus_13", lag_offset + 13)):
        thresholds.append({"target": r, "target_lag_s": target_lag,
                           "min_accel_unconstrained_peak_m_s2": min_accel_for_lag(duration, target_lag),
                           "min_accel_at_baseline_peak_m_s2": min_accel_for_lag(duration, target_lag, proper_velocity(beta)),
                           "min_peak_at_fixed_accel": min_peak_for_lag(duration, accel, target_lag),
                           "min_peak_impulsive": min_peak_for_lag(duration, math.inf, target_lag)})
    # Illustrative compatibility test with optical latency replacing (not added to) the toy delay.
    station_r, mass_time_s, throat_beta = 6.0, 1.0, 0.8
    exterior_s = BASELINE["distance_ls"] / BASELINE["traveler_beta"]
    ideal_margin_s, finite_margin_s = ideal["lag_s"] - exterior_s, finite["lag_s"] - exterior_s
    optical_front = [
        {**optical_state(-12 + i / 20, station_r, throat_beta),
         "ideal_toy_budget_s": ideal_margin_s - mass_time_s * optical_latency(-12 + i / 20, station_r) / throat_beta,
         "finite_toy_budget_s": finite_margin_s - mass_time_s * optical_latency(-12 + i / 20, station_r) / throat_beta}
        for i in range(240)
    ]
    optical_cuts = []
    for schedule, margin_s in (("impulsive", ideal_margin_s), ("finite", finite_margin_s)):
        for speed in (1.0, throat_beta):
            optimum = minimize_shell_mass(margin_s / mass_time_s, station_r, speed)
            optical_cuts.append({"schedule": schedule, "remaining_budget_s": margin_s,
                                 "radial_light_only": speed == 1,
                                 **optimum})
    summary = {
        "schema_version": 1,
        "scope": "Kinematic schedule and independent static shell; not a coupled moving spacetime.",
        "seed": SEED, "c_m_s": C, "comparison_tolerance_s": TOL_S,
        "baseline": {"input": BASELINE, "impulsive": {**ideal, **route(ideal["lag_s"], *base_args)},
                     "finite": {**finite, **route(finite["lag_s"], *base_args)},
                     "one_g_unrestricted_peak": profile(duration, 9.80665)},
        "thresholds": thresholds,
        "exploration": {"bounds": BROAD, "grid_levels_per_dimension": 3, "grid": counts(swept),
                        "lhs_seed": SEED, "lhs": counts(sampled),
                        "exploratory_pareto_count": len(exploratory),
                        "exploratory_pareto_objectives": dict(zip(keys, ("max", "min", "min", "max"))),
                        "fixed_pareto_count": len(fixed_front)},
        "local_uncertainty": {"interpretation": "Independent uniform ranges; not empirical probabilities.",
                              "bounds": LOCAL, "lhs_seed": SEED + 1, "repeat_seed": SEED + 3,
                              "counts": counts(locals_), "repeat_counts": counts(extra_seed),
                              "budget_s_quantiles": quantiles([r["budget_s"] for r in locals_]),
                              "repeat_budget_s_quantiles": quantiles([r["budget_s"] for r in extra_seed]),
                              "spearman_budget": {k: spearman([q[k] for q in locals_], [q["budget_s"] for q in locals_])
                                                   for k in LOCAL}},
        "physical_bridge_gates": dict.fromkeys(BRIDGE_GATES, "unknown_not_solved"),
        "static_latency_benchmark": {
            "scope": "Separate static two-end toy compatibility; not a common exterior or a moving junction.",
            "station_r_over_m": station_r, "mass_time_s": mass_time_s, "selected_throat_beta": throat_beta,
            "external_s": exterior_s, "frontier_rows": len(optical_front), "minimum_mass_cuts": optical_cuts,
            "null_quadrature": optical_validation(optical_cuts[0]["a_over_m"], station_r),
        },
        "validation": validation(),
    }
    for name, rows in (("sweep.csv", swept), ("lhs.csv", sampled), ("local_lhs.csv", locals_),
                       ("fixed_pareto.csv", fixed_front), ("exploratory_pareto.csv", exploratory),
                       ("shell_latency_pareto.csv", optical_front)):
        write_csv(output / name, rows)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    s = run(args.output)
    print(f"baseline: impulsive {s['baseline']['impulsive']['budget_s']:+.9f} s; "
          f"finite {s['baseline']['finite']['budget_s']:+.9f} s")
    for sample in ("grid", "lhs"):
        row = s["exploration"][sample]
        print(f"{sample}: {row['selected_retro']}/{row['n']} retro-arrivals; "
              f"{row['fully_verified_physical']} fully verified physical points")
    print(args.output.resolve())
