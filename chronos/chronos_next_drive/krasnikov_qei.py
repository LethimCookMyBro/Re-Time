"""Causal and source gates for the prescribed one-tube Krasnikov geometry."""
from math import exp, hypot, isfinite, log, pi, sqrt


def cone(k):
    """Bounds (g^-1(dT,dT), |dX/dT|, |dY_perp/dT|) for this value of k."""
    if not -.75 <= k <= 1:
        raise ValueError("k outside the one-tube hypothesis")
    a = (1 + k) / 2
    h = 1 - (1 - 1 / (8 * a)) ** 2
    return -h, 8., 1 / sqrt(h)


def _step(z):
    if z <= 0:
        return 0.
    if z >= 1:
        return 1.
    a, b = exp(-1 / z), exp(-1 / (1 - z))
    return a / (a + b)


def tube_weight(t, x, radius):
    # A prescribed causal-delay switch, not a solution for actuating matter.
    return _step(x) * _step(12 - x) * _step(t - x - hypot(radius, .1))


def diamond(h=1/64):
    """Causal-diamond enclosing intervals around the static sampler at (24, 6, 5/8)."""
    if not isfinite(h) or h <= 0:
        raise ValueError("positive finite proper-time half-width required")
    x = (6 - 8*h, 6 + 8*h)
    r = (5/8 - cone(1)[2]*h, 5/8 + cone(1)[2]*h)
    t = (24 - 8*h, 24 + 8*h)
    time = (75/4 - h, 75/4 + h)
    reserve = t[0] - x[1] - hypot(r[1], .1) - 1
    if not (1 < x[0] <= x[1] < 11 and .5 < r[0] <= r[1] < 1 and time[1] < 30 and reserve > 0):
        raise ValueError("diamond not certified inside the settled pre-onset wall")
    return dict(cauchy_time=time, x=x, r=r, exterior_time=t, switch_reserve=reserve, sampler_half_width=h/2)


def reference_depth_needed(c, length_lp, scale, log_coefficient, species=1):
    """Min. -B_signed(ref) to avoid QEI exclusion, not an estimate of that bound."""
    if not (isinstance(species, int) and species > 0 and
            all(isfinite(v) for v in (c, length_lp, scale, log_coefficient)) and
            c > 0 and length_lp > 0 and scale > 0):
        raise ValueError("positive scale, length, magnitude and integer species required")
    return c * length_lp**2 / species + log_coefficient * log(scale)


def trace_burden(i_gradient, i_laplacian, i_scalar, xi=1/6):
    """Positive coefficients A,B in required exterior trace or Wick flux = -A/G-B*hbar/L^2.

    I's include rF but not the trivial angular integral 2*pi. One scalar.
    """
    if not all(isfinite(v) and v >= 0 for v in (i_gradient, i_laplacian, i_scalar)) or not isfinite(xi):
        raise ValueError("finite nonnegative integral data and finite coupling required")
    return (i_gradient/(16*pi),
            (i_laplacian/360 + (xi-1/6)**2 * i_scalar/2)/(4*pi)**2)
