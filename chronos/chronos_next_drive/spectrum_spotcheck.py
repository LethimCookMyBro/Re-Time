"""Check analytic identities using NumPy; no archive code is imported/run."""
import cmath
import math

import numpy as np


def parameters(static_delay, delta):
    pi = math.pi
    static_b = (2 * pi / (pi + static_delay)) ** 2
    u = math.tanh(delta / 2)
    if static_delay == 0:
        return 1 + u, 1 - u, pi, 4 / 6
    lo, hi = 0.0, pi / static_delay
    for _ in range(90):
        a = (lo + hi) / 2
        b = (2 * pi / (pi + a * static_delay)) ** 2
        sigma = (b - 1) / (static_b - 1)
        if a < sigma * (1 - u):
            lo = a
        else:
            hi = a
    a2 = (lo + hi) / 2
    return a2 * (1 + u) / (1 - u), a2, pi + a2 * static_delay, 2 / (static_b - 1)


def check():
    pi = math.pi
    nmax = 32768
    n = np.arange(1, nmax + 1, dtype=float)
    max_delta = 0.0
    fraction_tail = 0.0
    count = 0
    for static_delay in (0.0, 0.097664359, 1.1732951235635793, 2.6):
        for delta in (0.0, 0.1, 0.75, 1.5):
            a1, a2, period, k = parameters(static_delay, delta)
            b = (2 * pi / period) ** 2
            u = math.tanh(delta / 2)
            knorm = 2 / (b - 1)
            a = n * n * b
            sine = np.sin(n * pi * pi / period) ** 2
            cosine = 1 - sine
            coef = 8 / (pi * period)
            tail = 2 * coef / (b * nmax)
            for s in (0.25 + 0.72j, -0.64 + 2.1j, 0.9 + 1.7j, 0.13 + 7.9j, 1.3):
                x = s * s
                z = cmath.exp(s * pi / 2)
                w = cmath.exp(s * a2 * static_delay)
                cycle = cmath.exp(s * period)
                jt, c3, cft = z * pi * s * (x + 1), s * (x + b), s * (cycle - 1)
                matrix = np.array((
                    (jt, 0, -z * z * k, k),
                    (0, jt, k, -z * z * k),
                    (c3 * z * w / a1, -c3 * z / a2, cft, 0),
                    (-c3 * z / a1, c3 * z * w / a2, 0, cft),
                ))
                direct = np.linalg.det(matrix) / (x * z * z)
                cross = cmath.cosh(s * (2 * pi - period) / 2)
                center = cmath.cosh(s * period / 2)
                scale = pi * s * cmath.sinh(s * period / 2)
                ce, co = (center - cross) / scale, (center + cross) / scale
                alpha = (x + 1) / (x + b)
                he, ho = alpha + knorm * ce, alpha + knorm * co
                factored = (cycle - 1) ** 2 * pi ** 2 * x * (x + b) ** 2
                factored *= (he * ho - u * u * alpha ** 2) / (1 - u * u)
                error = abs(direct - factored) / max(1, abs(direct))
                max_delta = max(max_delta, error)
                assert error < 3e-12, (static_delay, delta, s, error)

                assert a[-1] >= 2 * abs(x)
                ce_n = coef * np.sum(sine / (x + a))
                co_n = 4 / (pi * period * x) + coef * np.sum(cosine / (x + a))
                fo = x * (x + b) * ho / (x + 1) ** 2
                residues = knorm * coef * cosine[1:] * a[1:] * (a[1:] - b) / (a[1:] - 1) ** 2
                fo_n = 1 + np.sum(residues / (x + a[1:]))
                truncation = max(abs(ce - ce_n), abs(co - co_n), abs(fo - fo_n) / (2 * knorm))
                fraction_tail = max(fraction_tail, truncation / tail)
                assert truncation < tail, (static_delay, delta, s, truncation, tail)
                count += 1

    def r1_h(w):
        x = -w * w
        return (x + 1) / (x + 4) - (4 / 3) / (pi * w * math.tan(pi * w / 2))

    lo, hi = 4.001, 5.999
    assert r1_h(lo) < 0 < r1_h(hi)
    for _ in range(60):
        m = (lo + hi) / 2
        if r1_h(m) < 0:
            lo = m
        else:
            hi = m
    omega = (lo + hi) / 2
    print(f"Schur/determinant identities: {count} nonexceptional cases "
          f"(max relative residual {max_delta:.3e})")
    print(f"Stieltjes truncation: same {count} cases; maximum "
          f"actual/proved tail bound = {fraction_tail:.6f}")
    print(f"R1 odd first nonstructural root in (4i,6i): s={omega:.12f}i")
    assert abs(r1_h(omega)) < 1e-12


if __name__ == "__main__":
    check()

