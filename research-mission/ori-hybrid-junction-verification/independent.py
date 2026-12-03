"""Integrate the null ODE and optimize independently of the algebraic maximum."""
from math import cosh, exp, sinh, sqrt
from pathlib import Path
import sys

from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "chronos/chronos_next_drive"))
from ori_hybrid_gate import exit_U, side_exit_peak


def integrated(epsilon, ell, b, a):
    nu = sqrt(1-8*a)/4

    def rhs(u, t):
        factor = b*exp((u-ell)/4)/sinh(nu*ell)
        r = factor*sinh(nu*u)
        dr = factor*(sinh(nu*u)/4 + nu*cosh(nu*u))
        return [(t[0] - dr**2 + a*r*r/2)/2]

    solution = solve_ivp(rhs, (0, ell), (-epsilon,), method="DOP853", rtol=3e-13, atol=2e-14)
    assert solution.success
    return solution.y[0, -1] + b*b/4


for A, b, a in ((1, .5601, 0), (1, .5601, .02), (.6, .8, .1)):
    optimum = minimize_scalar(lambda l: -exp(-l/2)*(A+integrated(0, l, b, a)),
                              bounds=(.05, 8.), method="bounded", options={"xatol": 1e-9})
    closed = side_exit_peak(A, b, a)
    assert optimum.success and abs(-optimum.fun-closed["epsilon_star"]) < 2e-11
    assert abs(optimum.x-closed["longitudinal_distance_at_star"]) < 3e-7
    for ell in (.25, .75, 1., 3.):
        assert abs(integrated(.01, ell, b, a)-exit_U(.01, ell, A, b, a)) < 3e-11
    print(f"A={A:g}, b={b:g}, a={a:g}: epsilon*={-optimum.fun:.12g}, ell*={optimum.x:.12g}")
print("ORI_HYBRID_INDEPENDENT_ORACLE_PASS")
