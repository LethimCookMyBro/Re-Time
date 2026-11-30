"""Reconstruct Maeda v1.0 §II diagnostics; does not run the archived solver."""

import argparse
from bisect import bisect_left
import hashlib
import json
import math
from pathlib import Path
import tarfile


PREFIX = "tokimori-public-0e52c49"
MD5 = "12d7a7e5d093bf42b1c8a49844cfe7c5"
CASE = "R2_d_over_d0_1"
SERIES = f"layer2/out/evolve/{CASE}_0.1_const.json"
SUMMARY = "layer2/out/evolve_summary.json"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(archive):
    with archive.open("rb") as file:
        require(hashlib.file_digest(file, "md5").hexdigest() == MD5, "Wrong archive MD5")
    with archive.open("rb") as file:
        sha256 = hashlib.file_digest(file, "sha256").hexdigest()
    with tarfile.open(archive, "r:gz") as tar:
        def read(path):
            member = tar.getmember(f"{PREFIX}/{path}")
            require(member.isfile() and member.size < 1_000_000, f"Unexpected member: {path}")
            with tar.extractfile(member) as file:
                return file.read()

        manifest = dict(reversed(line.split(maxsplit=1)) for line in read("MANIFEST.sha256").decode().splitlines())
        paths = (SERIES, SUMMARY, "layer2/evolve.py", "docs/paper/manuscript-v1.0/tokimori-v1.0.tex")
        contents = {path: read(path) for path in paths}
        for path in contents:
            require(hashlib.sha256(contents[path]).hexdigest() == manifest[path], f"Manifest mismatch: {path}")
    return sha256, list(paths), json.loads(contents[SERIES]), json.loads(contents[SUMMARY])


def linear(x, y, at):
    i = bisect_left(x, at)
    require(x[0] <= at <= x[-1], "Interpolation outside archived departures")
    if x[i] == at:
        return y[i]
    return y[i - 1] + (y[i] - y[i - 1]) * (at - x[i - 1]) / (x[i] - x[i - 1])


def outside_clock(delta, ramp):
    """Return T(t1)=C1^-1(t1) and C1(T) for the constant drive in §II."""
    rate = math.exp(delta)

    def on_ramp(t1):
        n = 64
        h = t1 / n
        terms = []
        for k in range(1, n):
            x = (k * h) / ramp
            s = x**4 * (35 - 84*x + 70*x*x - 20*x**3)
            terms.append((4 if k % 2 else 2) * math.exp(delta * s))
        x = t1 / ramp
        s = x**4 * (35 - 84*x + 70*x*x - 20*x**3)
        return h / 3 * (1 + math.fsum(terms) + math.exp(delta * s))

    end = on_ramp(ramp)

    def outside(t1):
        if t1 <= 0:
            return t1
        if t1 >= ramp:
            return end + rate * (t1 - ramp)
        return on_ramp(t1)

    def mouth(T):
        if T <= 0:
            return T
        if T >= end:
            return ramp + (T - end) / rate
        lo, hi = 0, ramp
        for _ in range(45):
            mid = (lo + hi) / 2
            if outside(mid) < T:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    return outside, mouth


def arrivals(t, right, left, d, outside, mouth, window):
    """Reconstruct A12, A21 without throat coordinates; do not extrapolate g_L."""
    g_left = [departure + period for departure, period in zip(t, left)]
    rows = []
    for i, departure in enumerate(t):
        if departure > window:
            break
        T = outside(departure)
        earlier = mouth(T - d)
        if earlier < t[0]:
            continue
        a12 = outside(departure + right[i]) - T - 2*d
        a21 = linear(t, g_left, earlier) - mouth(T + d)
        rows.append((i, min(a12, a21)))
    return rows


def self_test():
    # At zero drive and finite d, throat traversal is pi and the outside leg is d.
    d = 0.75
    t = [0.0, 0.5, 1.0, 1.5, 2.0]
    outside, mouth = outside_clock(0.0, math.pi + d)
    periods = [math.pi + d] * len(t)
    result = arrivals(t, periods, periods, d, outside, mouth, t[-1])
    require([i for i, _ in result] == [2, 3, 4], "Static control departure coverage")
    require(all(abs(a - (math.pi - d)) < 1e-12 for _, a in result), "Static A != pi - d")
    outside, mouth = outside_clock(0.1, math.pi + d)
    require(all(abs(mouth(outside(x)) - x) < 1e-12 for x in (-0.5, 0.0, 0.5, 1.0, 5.0)),
            "Outside-clock inverse control failed")


def run(archive):
    sha256, verified_paths, series, summaries = load(archive)
    fine = summaries[f"{CASE}|0.1|const|M1024"]
    coarse = summaries[f"{CASE}|0.1|const|M512"]
    t, shift, length, reported_a, reported_b = (series[key] for key in ("t1", "Delta_net", "L", "A", "B"))
    require(len(t) > 2 and all(len(values) == len(t) for values in (shift, length, reported_a, reported_b)),
            "Unaligned time series")
    require(t[0] == 0 and all(next_t > this_t for this_t, next_t in zip(t, t[1:])) and
            all(math.isfinite(value) for values in (t, shift, length, reported_a, reported_b) for value in values),
            "Invalid time series")

    # §II gives Delta_net=(P_L-P_R)/2, L=(P_L+P_R)/2. B is not an input to this reconstruction.
    right = [l - delta for l, delta in zip(length, shift)]
    left = [l + delta for l, delta in zip(length, shift)]
    gap = [min(r, l) for r, l in zip(right, left)]
    last = fine["t1_end"]
    in_window = [i for i, departure in enumerate(t) if departure <= last]
    i = min(in_window, key=gap.__getitem__)
    b_error = max(abs(g - b) for g, b in zip(gap, reported_b))

    d = fine["Nd"] * fine["k"]  # layer2/evolve.py: grid step k = d / Nd
    outside, mouth = outside_clock(fine["delta"], math.pi + d)
    arrival = arrivals(t, right, left, d, outside, mouth, last)
    j, a_min = min(arrival, key=lambda pair: pair[1])
    a_error = max(abs(a - reported_a[j]) for j, a in arrival)
    require(b_error < 2e-8 and 0 < fine["min_B"] <= gap[i] + 2e-8 and abs(gap[i] - fine["min_B"]) < 2e-4,
            "Reconstructed B does not agree with archive at recorded resolution")
    require(a_min > 0 and a_error < 0.003, "Reconstructed A does not agree with archive at recorded resolution")
    return {
        "case": f"{CASE}|0.1|const|M1024",
        "archive_sha256": sha256,
        "verified_manifest_members": verified_paths,
        "units": "Maeda dimensionless model time, normalized to static throat length (c=1)",
        "departure_window_end": last,
        "archived_samples_total": len(t),
        "samples_in_window": len(in_window),
        "exterior_light_time_d": d,
        "static_round_trip_pi_plus_d": math.pi + d,
        "min_B_reconstructed_samples": gap[i],
        "min_B_t1": t[i],
        "min_B_direction": "R" if right[i] < left[i] else "L",
        "min_B_arrival_t1": t[i] + gap[i],
        "min_B_fraction_of_static": gap[i] / (math.pi + d),
        "max_sample_B_abs_difference": b_error,
        "archived_M1024_full_grid_min_B": fine["min_B"],
        "archived_M512_full_grid_min_B": coarse["min_B"],
        "A_samples_reconstructed": len(arrival),
        "min_A_reconstructed_samples": a_min,
        "min_A_t1": t[j],
        "max_sample_A_abs_difference": a_error,
        "archived_M1024_full_grid_min_A": fine["min_A"],
        "control": "PASS: static finite-exterior clock and driven inverse-clock checks",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    self_test()
    print(json.dumps(run(args.archive), indent=2))
