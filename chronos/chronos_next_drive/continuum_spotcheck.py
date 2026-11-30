"""Independent fixed-loop test; no bundled code is imported or run."""
import cmath
import math

import numpy as np


def check():
    pi = math.pi
    counts = np.arange(1.0, 32769.0)
    periods = pi * np.array((1.12, 2.37, 4.11))
    b = (2 * pi / periods) ** 2
    weights = np.array((0.75, 0.15, 0.10))
    weights *= 2 / np.dot(weights, b - 1)
    assert abs(np.dot(weights, b - 1) - 2) < 1e-14
    u = math.tanh(0.6 / 2)
    alpha1, alpha2 = 1 + u, 1 - u
    residual = 0.0
    tail = 0.0
    for s in (0.25 + 0.72j, -0.64 + 2.1j, 0.9 + 1.7j, 0.13 + 7.9j, 1.3):
        x, z = s * s, cmath.exp(s * pi / 2)
        jt = z * pi * s * (x + 1)
        mat = np.zeros((8, 8), dtype=complex)
        eye = np.eye(2)
        mat[:2, :2] = jt * eye
        se, so = x + 1, x + 1
        fo_n, se_n = 1.0, x + 1
        ff = jt ** 2 / ((x + 1) ** 2 * (1 - u * u))
        tail_bound = 0.0
        for j, (period, bj, weight) in enumerate(zip(periods, b, weights)):
            sl = slice(2 + 2 * j, 4 + 2 * j)
            y = cmath.exp(s * period)
            w = cmath.exp(s * (period - pi))
            cft = s * (y - 1)
            ff *= cft ** 2
            mat[:2, sl] = weight * np.array(((-z * z, 1), (1, -z * z)))
            mat[sl, :2] = s * (x + bj) * z * np.array((
                (w / alpha1, -1 / alpha2), (-1 / alpha1, w / alpha2)
            ))
            mat[sl, sl] = cft * eye
            mean, cross = y + 1, z * z + w
            se += weight * (x + bj) * (mean - cross) / (pi * s * (y - 1))
            so += weight * (x + bj) * (mean + cross) / (pi * s * (y - 1))
            a = counts ** 2 * bj
            coef = 8 / (pi * period)
            sin2 = np.sin(counts * pi * pi / period) ** 2
            se_n += weight * (x + bj) * coef * np.sum(sin2 / (x + a))
            fo_n += weight * coef * np.sum(
                (1 - sin2[1:]) * a[1:] * (a[1:] - bj) /
                ((a[1:] - 1) ** 2 * (x + a[1:]))
            )
            assert a[-1] >= max(4, 2 * abs(x))
            tail_bound += 4 * weight * coef / (bj * len(counts))

        expected = ff * (se * so - u * u * (x + 1) ** 2)
        err = abs(np.linalg.det(mat) - expected) / max(1, abs(expected))
        residual = max(residual, err)
        assert err < 1e-11
        fo = x * so / (x + 1) ** 2
        tail = max(tail, abs(fo - fo_n) / tail_bound)
        assert abs(fo - fo_n) < tail_bound
        for ke in (se - u * u * x / fo, se_n - u * u * x / fo_n):
            if x.imag:
                assert ke.imag / x.imag >= (1 - u * u) - 1e-11
            else:
                assert ke.real >= 1 + (1 - u * u) * x.real - 1e-11

    print("Three loop periods / pi: 1.12, 2.37, 4.11; constant-drive delta=0.6")
    print(f"5 raw 8x8 / summed Schur determinant checks: max rel residual {residual:.3e}")
    print(f"5 positive-residue series checks: max actual/proved tail bound {tail:.6f}")
    print("Herglotz slope / positive real checks passed for exact and truncated sums.")


if __name__ == "__main__":
    check()

