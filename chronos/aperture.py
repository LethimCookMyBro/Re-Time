"""Two-surface transfer benchmark. Lengths in light-seconds, angular inputs in degrees."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


def exact_chord(L: float, R: float, phi_deg: float) -> float:
    if not (all(map(math.isfinite, (L, R, phi_deg))) and 0 <= R < L / 2 and 0 <= phi_deg <= 180):
        raise ValueError("Require 0 <= R < L/2 and 0 <= phi <= 180 deg")
    return L - 2 * R * math.sin(math.radians(phi_deg) / 2)


def sampled_chord(L: float, R: float, phi_deg: float, n: int) -> tuple[float, int]:
    """Sample A entry normals; reject any chord pointing into either excised disk."""
    exact_chord(L, R, phi_deg)  # only input-domain check; formula is not used in minimization
    if n < 4:
        raise ValueError("Need at least four angular samples")
    phi = math.radians(phi_deg)
    best, accepted = math.inf, 0
    for i in range(n):
        angle = math.tau * i / n
        ax, ay = math.cos(angle), math.sin(angle)
        bx, by = math.cos(angle + phi), math.sin(angle + phi)
        dx, dy = L + R * (bx - ax), R * (by - ay)
        tol = 1e-12 * L
        if dx * ax + dy * ay < -tol or dx * bx + dy * by > tol:
            continue
        accepted += 1
        best = min(best, math.hypot(dx, dy))
    return best, accepted


def threshold_phi(L: float, R: float, u: float, offset: float, throat: float) -> float | None:
    if not (0 < u <= 1 and 0 < R < L / 2 and math.isfinite(offset) and 0 <= throat < math.inf):
        raise ValueError("Invalid propagation inputs")
    cut = (L - u * (offset - throat)) / (2 * R)
    if cut > 1 + 1e-14:
        return None
    return math.degrees(2 * math.asin(max(0.0, min(1.0, cut))))


def run(out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    fields = ("phi_deg", "samples", "accepted", "distance_exact_ls", "distance_sampled_ls", "abs_error_ls",
              "H_exact_s", "H_sampled_s")
    with out.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        for phi in (0, 5, 17, 30, 61, 74, 90, 107, 150, 180):
            for n in (128, 512, 2048, 8192):
                num, accepted = sampled_chord(60, 2, phi, n)
                ex = exact_chord(60, 2, phi)
                writer.writerow(dict(zip(fields, (phi, n, accepted, ex, num, abs(num-ex),
                                                   74-2-ex/.8, 74-2-num/.8))))
    print(f"aperture data: {out}; equality at {threshold_phi(60, 2, .8, 74, 2):.9f} deg")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("results") / "aperture.csv")
    run(parser.parse_args().out)
