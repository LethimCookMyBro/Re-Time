"""Independent audit of the test Klein-Gordon branch in Senjaya, EPJC 86:34 (2026).
Uses the published Eq. (41) after clearing denominators and the two-ended ultrastatic Ellis metric.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path


def cleared_residual(coeffs: list[F], A1: F, A2: F) -> tuple[F, ...]:
    """Coefficients of x(x-1)R''+(3x-1)R'/2+[(A1-A2)x-A1]R exactly."""
    out = [F(0)] * (len(coeffs) + 1)
    for n, c in enumerate(coeffs):
        out[n] += (n * (n - 1) + F(3*n, 2) - A1) * c
        out[n+1] += (A1-A2) * c
        if n:
            out[n-1] -= (n * (n - 1) + F(n, 2)) * c
    return tuple(out)


def regular_series(A1: F, A2: F, count: int) -> list[F]:
    if count < 1:
        raise ValueError("count >= 1")
    cs = [F(1)]
    for n in range(count - 1):
        rhs = (n*(n+F(1, 2))-A1)*cs[n]
        if n:
            rhs += (A1-A2)*cs[n-1]
        cs.append(rhs / ((n+1)*(n+F(1, 2))))
    return cs


def potential(x: float, b: float, mu: float, ell: int) -> float:
    r2 = x*x+b*b
    return mu*mu + ell*(ell+1)/r2 + b*b/(r2*r2)


def lowest_dirichlet(*, halfwidth: float, cells: int, b: float, mu: float, ell: int) -> float:
    """Sturm bisection of centered finite differences of -d²/dl²+V."""
    if not (halfwidth > 0 and cells >= 4 and b > 0 and mu >= 0 and ell >= 0):
        raise ValueError("Invalid Ellis KG grid")
    dx = 2*halfwidth/cells
    q = 1/(dx*dx)
    d = [2*q+potential(-halfwidth+j*dx,b,mu,ell) for j in range(1,cells)]
    def below(s: float) -> int:
        p = d[0]-s
        count = int(p < 0)
        for x in d[1:]:
            if abs(p) < 1e-25:
                p = math.copysign(1e-25, p)
            p = x-s-q*q/p
            count += int(p < 0)
        return count
    lo, hi = mu*mu-min(1., q), max(d)+2*q
    for _ in range(70):
        mid = (lo+hi)/2
        if below(mid): hi = mid
        else: lo = mid
    return (lo+hi)/2


def run(out: Path) -> dict:
    series = regular_series(F(1), F(0), 7)
    result = {
        "source_doi": "10.1140/epjc/s10052-026-15299-7",
        "equations": [41,42,43,48,53,65,68],
        "claim_test": "ell=0, b0^2(mu²-omega_-²)=4, A1=1, A2=0, c0=1",
        "polynomial_coeffs": ["1", "-2"],
        "cleared_residual_low_to_high": [str(x) for x in cleared_residual([F(1), F(-2)], F(1), F(0))],
        "actual_regular_series": [str(x) for x in series],
        "current_65_for_pure_imaginary_omega": 0,
        "finite_box_lowest_omega_squared": [
            {"halfwidth_b0": a, "cells": n, "mu_b0": mu, "ell": ell,
             "lambda_b0_squared": lowest_dirichlet(halfwidth=a,cells=n,b=1.,mu=mu,ell=ell)}
            for mu,ell in ((0.,0), (1.,0), (1.,1))
            for a in (10.,20.,40.) for n in (200,400,800)
        ],
        "scope": "standard test-field Cauchy problem on fixed, two-ended ultrastatic Ellis; no coupled ghost-metric evolution or resonance pole claim"
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n",encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("results") / "ellis_kg.json")
    args = parser.parse_args()
    results = run(args.out)
    print("Eq. (41) residual =", results["cleared_residual_low_to_high"],
          "; actual c3 =",results["actual_regular_series"][3], "; cases =",len(results["finite_box_lowest_omega_squared"]))
