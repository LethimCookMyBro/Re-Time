"""Independent weak-drive check of the coupled pump and target, on the same lattice."""

from pathlib import Path
import sys

import numpy as np


def bump(a):
    return np.maximum(1 - a * a, 0)**4


def weak_response(n, step, centers):
    x = np.linspace(-1.3, 1.3, n + 2)[1:-1]
    h = 2.6 / (n + 1)
    js = np.flatnonzero(abs(x - .45) < .13)
    b = bump((x[js] - .45) / .13)
    b = b * np.cos(x[js])**2 / b.sum()
    lap = 2 * np.eye(n) - np.diag(np.ones(n - 1), 1) - np.diag(np.ones(n - 1), -1)
    sec2 = 1 / np.cos(x)**2
    w2, u = np.linalg.eigh(lap / h**2 + np.diag(.9**2 * sec2))
    w = np.sqrt(w2)
    kp = lap / h**2 + np.diag(36 * sec2)
    src = bump((x + .55) / .08)
    kap = 4 * .9 * src * sec2
    padded = np.pad(u, ((1, 1), (0, 0)))
    ux = (padded[2:] - padded[:-2])[js] / (2 * h)
    us = u[js]

    def vacuum(t):
        return np.exp(-1j * w * t) / np.sqrt(2 * w)

    def rhs(t, state):
        pump, velocity, q, p = state
        q0 = vacuum(t)
        tad = 2 * np.real(np.sum((u * q0).conj() * (u @ q), axis=1))
        eta = t - x - .65
        force = src * np.where(
            (eta > 0) & (eta < .9), np.sin(np.pi * eta / .9)**4 * np.cos(5.5 * eta), 0
        )
        mass_insertion = (u.T @ ((2 * kap * pump)[:, None] * u)) * q0
        return velocity, force - kp @ pump - kap * tad / h, p, -w2[:, None] * q - mass_insertion

    total = np.zeros_like(centers)
    norm = np.zeros_like(centers)
    early = 0.0
    state = np.zeros(n), np.zeros(n), np.zeros((n, n), complex), np.zeros((n, n), complex)
    steps = round(2.15 / step)
    for i in range(steps + 1):
        t = i * step
        weights = bump((t - centers) / .135)
        if np.any(weights) or t < .89:
            _, _, q, p = state
            f0 = (-1j * us * w - ux) * vacuum(t)
            fluct = 2 * np.real(np.sum(f0.conj() * (us @ p - ux @ q), axis=1))
            null_mean = b @ fluct / h
            total += null_mean * weights
            norm += weights
            if t < .89:
                early = max(early, abs(null_mean))
        if i == steps:
            break
        a = rhs(t, state)
        b2 = rhs(t + step / 2, tuple(q + step / 2 * a0 for q, a0 in zip(state, a)))
        c = rhs(t + step / 2, tuple(q + step / 2 * b0 for q, b0 in zip(state, b2)))
        d = rhs(t + step, tuple(q + step * c0 for q, c0 in zip(state, c)))
        state = tuple(q + step / 6 * (a0 + 2 * b0 + 2 * c0 + d0)
                      for q, a0, b0, c0, d0 in zip(state, a, b2, c, d))
    return total / norm, early


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "chronos" / "chronos_next_drive"))
    from mmp_squeezed_pump import solve

    centers = np.array([1.52, 1.82])
    drive = .02
    np.set_printoptions(precision=12)
    print("gates=1.52,1.82; weak RK4 dt=.002; split amplitude=+/- .02, step_ratio=.1")
    for sites in (63, 103):
        rk4, early = weak_response(sites, .002, centers)
        split = [(solve(sites, drive, .1, t)["target_mean"]
                  - solve(sites, -drive, .1, t)["target_mean"]) / (2 * drive) for t in centers]
        error = np.abs(rk4 - split)
        print(f"sites={sites} RK4={rk4} split={np.array(split)} abs_error={error}"
              f" pre_t_.89_max={early:.12g}")
        assert np.max(error) < 5e-7
