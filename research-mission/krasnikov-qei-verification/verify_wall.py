"""Reproduce the same-wall source burdens and the signed QEI log coefficient."""
import argparse
import json
from math import exp, isclose, log, pi, sqrt
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.integrate import quad
import sympy as s

from symbolic import radial

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'chronos' / 'chronos_next_drive'))
from krasnikov_qei import cone, diamond, reference_depth_needed, trace_burden


def log_jet():
    r, keys, exprs = radial()
    ops = {name:s.lambdify((r, *keys), expr, 'mpmath') for name,expr in exprs.items()}

    def calculate(dps):
        with mp.workdps(dps):
            amp, width, rho = mp.log(8), mp.mpf('.5'), mp.mpf('.625')
            bump = lambda z: mp.exp(-1/(z*(1-z))) if 0 < z < 1 else mp.mpf(0)
            norm = mp.quad(bump, [0, .5, 1])
            p = mp.log(mp.mpf('.125')) + amp * mp.quad(bump, [0, .25]) / norm
            q = lambda x: amp * bump((x-width)/width) / (norm*width)
            jets = [mp.diff(q, rho, n) for n in range(4)]
            return jets, {name:f(rho,p,*jets) for name,f in ops.items()}

    jets, low = calculate(42)
    _, high = calculate(68)
    with mp.workdps(64):
        assert max(abs(high[k]-low[k]) for k in high) < mp.mpf('1e-35')
        return [float(q) for q in jets], {k:float(v) for k,v in high.items()}


def weighted_integrals():
    bump = lambda z: exp(-1/(z*(1-z))) if 0 < z < 1 else 0.
    amp, r0, width = log(8), .5, .5
    norm = quad(bump, 0, 1, epsabs=1e-15, epsrel=1e-13)[0]

    def F(r):
        z = (r-r0)/width
        if z <= 0:
            return .125
        if z >= 1:
            return 1.
        return .125*exp(amp*quad(bump, 0, z, epsabs=1e-15, epsrel=1e-13)[0]/norm)

    def terms(r):
        z = (r-r0)/width
        f = F(r)
        q = amp*bump(z)/(norm*width)
        q1 = q*(1-2*z)/(width*z*z*(1-z)**2)
        S, w = q1+q/r, r*f
        R = -2*S-1.5*q*q
        return w*np.array([q*q, S*S, R*R, R, (4*q*q1+2*q**3)/r])

    a = np.array([quad(lambda r:terms(r)[i], .5, 1, epsabs=3e-12, epsrel=3e-13)[0] for i in range(5)])

    def gauss(order):
        x, w = np.polynomial.legendre.leggauss(order)
        return sum(wi*terms(.75+.25*xi) for xi,wi in zip(x,w))*.25

    b, c = gauss(160), gauss(256)
    assert np.max(np.abs(b-c)) < 1e-9 and np.max(np.abs(a-c)) < 1e-9, (a, b, c, b-c, a-c)
    assert abs(a[3] - a[0]/2) < 1e-10 and abs(a[4]) < 1e-10
    return list(map(float, a[:3])), float(np.max(np.abs(a-c))), float(a[4]), F


def pp_exterior(F, reference):
    # H=1-1/F, u=t-X. The Lousto-Mazzitelli vacuum kernel is evaluated strictly off support.
    from math import cos

    def integrate(f):
        return quad(f, 0, 1, points=[.5], epsabs=1e-13, epsrel=1e-12)[0]

    def tail(r, profile):
        def angular(s):
            a, b = r*r+s*s, 2*r*s
            return pi*(2*a*a+b*b)/(r*r-s*s)**5
        return integrate(lambda s:s*profile(s)*angular(s))/(60*pi**3)

    H = lambda s:1-1/F(s)
    m0 = 2*pi*integrate(lambda s:s*H(s))
    radii = (1.05, 1.2, 1.5, 2., 3., 5., 10., 40.)
    values = [tail(r,H) for r in radii]
    r = 1.5
    cross = integrate(lambda s: s*H(s)*quad(lambda theta:(r*r+s*s-2*r*s*cos(theta))**-3,
                                             0, 2*pi, epsabs=1e-11, epsrel=1e-12)[0])/(60*pi**3)
    assert isclose(cross, values[radii.index(r)], rel_tol=5e-12)
    assert m0 < 0 and all(val<0 for val in values) and tail(1.5,lambda _:0.) == 0.
    far = m0/(60*pi**3)
    assert isclose(400.**6*tail(400.,H), far, rel_tol=3e-5)
    return dict(scope='Smooth v-independent pp comparator in the prescribed in-vacuum; not capped-pair backreaction.',
                inherited_formed_pair_same_clock_delta=reference['same_station_proper_time_difference'],
                core_H=H(0), integrated_H=m0, radial_samples=list(radii),
                vacuum_T_uu_units_N_hbar_over_L4=values,
                angular_crosscheck_abs_delta=abs(cross-values[radii.index(r)]),
                r6_tail_limit=far,
                verdict='Trace zero does not imply support: exterior T_uu<0. No smooth compact H with compact classical source; nonnegative classical null matter also cannot compensate with zero integral.')


def run(reference):
    source = json.loads(reference.read_bytes())
    geometry = source['wall']
    jets, vals = log_jet()
    density = vals['G']/(8*pi)
    assert geometry['sample_radius'] == .625
    assert isclose(density, geometry['density_for_static_geodesic'], rel_tol=2e-13)
    assert vals['log'] < 0
    numbers, delta, euler, F = weighted_integrals()
    lower = 4*(1-sqrt(.125))**2/log(2)
    assert numbers[0] > lower > 0
    a, conformal = trace_burden(*numbers)
    a_min, minimal = trace_burden(*numbers, xi=0)
    assert a == a_min and minimal > conformal > 0
    return dict(scope='Semiclassical necessary conditions on prescribed stationary walls; no formation or signal experiment.',
                one_tube=dict(reference_diamond=diamond(), max_inverse_T_norm=cone(1)[0],
                              sample_r=.625, latest_single_tube_T=30,
                              hypothesis='Second tube identically inactive through an open collar of T=30.'),
                minimal_qei=dict(jets=jets, tensor_and_point_split=vals, source_G_KK_over_8pi=density,
                                 reference_signed_bound=None,
                                 required_reference_depth_at_1e30_lp_if_Lref_equals_lp=reference_depth_needed(-density,1e30,1e30,vals['log']),
                                 verdict='Eventual exclusion for fixed finite species and couplings; no computed finite cutoff.'),
                pp_comparator=pp_exterior(F, source['geometry']),
                trace_gate=dict(radial_integrals_rF= dict(grad_squared=numbers[0], laplacian_squared=numbers[1], R_squared=numbers[2]),
                                gradient_profile_independent_min=lower, quadrature_max_abs_delta=delta,
                                euler_boundary_residual=euler, Einstein_coefficient=a,
                                anomaly_coefficient_one_conformal_scalar=conformal,
                                anomaly_coefficient_one_minimal_scalar=minimal,
                                minimal_radial_wick_flux_required_coefficients=[2*a,2*minimal],
                                verdict='Conformal + trace-free: no wall at any L. Radial bounded Wick square with no flux: also no massless minimal-scalar wall.'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, default=Path(__file__).resolve().parents[1] /
                        'current-drive-verification' / 'krasnikov-results.json')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = run(args.reference)
    args.output.write_bytes((json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+'\n').encode())
    tr, q = data['trace_gate'], data['minimal_qei']
    print(f"Conformal weighted trace: Einstein -{tr['Einstein_coefficient']:.12g}/G; one scalar +{tr['anomaly_coefficient_one_conformal_scalar']:.12g} hbar/L^2.")
    print(f"Required minimal-scalar radial Wick flux: {tr['minimal_radial_wick_flux_required_coefficients']}.")
    print(f"Pre-onset sampler: G_KK/(8pi)={q['source_G_KK_over_8pi']:.12g}; signed QEI log coefficient={q['tensor_and_point_split']['log']:.12g}.")
    print('Base curved QEI constant: NOT COMPUTED; no numeric cutoff.')
    pp = data['pp_comparator']
    print(f"PP comparator: inherited formed return {pp['inherited_formed_pair_same_clock_delta']:.8g}; exterior T_uu(1.5)={pp['vacuum_T_uu_units_N_hbar_over_L4'][2]:.12g} N hbar/L^4; compact-source gate fails.")
