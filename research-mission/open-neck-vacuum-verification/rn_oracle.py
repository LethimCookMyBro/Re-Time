"""Flat and extreme-RN radial Green-kernel controls for the open-neck transfer step."""

import hashlib
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'chronos' / 'chronos_next_drive'))
from open_neck_vacuum import propagate


def flat_row(r, omega, cells):
    # The regular radial mode has u(0)=0, not a reflecting wall at r>0.
    H = None
    for _ in range(cells):
        H = propagate(H, omega, r / cells)
    H_right = propagate(omega, omega, r)
    g = 1 / (r*r*(H + H_right))
    exact = -math.expm1(-2*omega*r) / (2*omega*r*r)
    return dict(r=r, omega=omega, cells=cells, g=float(g), exact=exact,
                relative_error=float(abs(g/exact - 1)))


def rn_impedance(y, ell, left):
    r = 1+y
    # u_L=r*y**ell, u_R=r*y**(-ell-1); take +u_s/u on the left and -u_s/u on the right.
    return (y/r)**2 * (1/r+ell/y if left else (ell*r+1)/(r*y))


def rn_branch(y_end, y_target, ell, cells, left):
    H = rn_impedance(y_end, ell, left)
    ratio = math.exp(math.log(y_target/y_end)/cells)
    root_ratio = math.sqrt(ratio)
    a = y_end
    for j in range(cells):
        b = y_target if j == cells-1 else a*ratio
        mid = a*root_ratio
        r = 1+mid
        f = (mid/r)**2
        df = 2*mid/r**3
        V = f*(ell*(ell+1)/r**2+df/r)
        # s=y+2 log y-1/y with y=r-1, so integrate ds exactly on each cell.
        ds = abs((b-a)*(1+1/(a*b))+2*math.log(b/a))
        H = propagate(H, math.sqrt(V), ds)
        a = b
    return H


def rn_row(y, ell, cells):
    H_left = rn_branch(1e-4, y, ell, cells, left=True)
    H_right = rn_branch(1e4, y, ell, cells, left=False)
    g = 1 / ((1+y)**2*(H_left + H_right))
    exact = 1 / ((2*ell+1)*y)
    return dict(r_over_M=1+y, ell=ell, cells_per_branch=cells, g=float(g), exact=exact,
                relative_error=float(abs(g/exact - 1)),
                left_impedance_relative_error=float(abs(H_left/rn_impedance(y, ell, True)-1)),
                right_impedance_relative_error=float(abs(H_right/rn_impedance(y, ell, False)-1)))


def br_local(M):
    # Locally conformal Minkowski vacuum on exact AdS2 x S2, not a numeric RN mode sum.
    # R=0, Weyl=0, Ric^a_b=diag(-1,-1,1,1)/M^2; here H3=Ric^2-I*tr(Ric^2)/2.
    eigenvalues = [-1/M**2, -1/M**2, 1/M**2, 1/M**2]
    squares = [v*v for v in eigenvalues]
    H3 = [v-sum(squares)/2 for v in squares]
    T = [-v/(2880*math.pi**2) for v in H3]
    expected = 1/(2880*math.pi**2*M**4)
    assert all(math.isclose(v, expected, rel_tol=1e-14) for v in T) and T[1]-T[0] == 0
    return dict(M=M, mixed_T=T, trace=sum(T), radial_null=T[1]-T[0])


def run():
    flat = [flat_row(r, w, n) for r in (.25, 1., 4.) for w in (.025, .5, 6.) for n in (1, 24)]
    maxima = []
    results = []
    for n in (128, 256, 512, 1024):
        rows = [rn_row(y, ell, n) for y in (.05, .25, 1., 4., 19.) for ell in range(3)]
        maxima.append(max(row['relative_error'] for row in rows))
        results.append(dict(cells_per_branch=n, max_relative_error=maxima[-1], rows=rows))
    flat_error = max(row['relative_error'] for row in flat)
    assert flat_error < 2e-14
    assert maxima[-1] < 3e-5 and all(fine < coarse/3.5 for coarse, fine in zip(maxima, maxima[1:]))
    return dict(
        transfer_sha256=hashlib.sha256(Path(propagate.__code__.co_filename).read_bytes()).hexdigest(),
        flat_radial_s_wave=dict(max_relative_error=flat_error, rows=flat),
        extreme_rn_zero_frequency=dict(
            assumptions=('M=1, neutral real massless conformal scalar (R=0); exact zero-mode Robin data '
                         'at y=1e-4 and y=1e4 project the horizon-regular and infinity-decaying field '
                         'branches. g is diagonal, with no angular degeneracy or frequency weight.'),
            refinements=results),
        bertotti_robinson_local=dict(
            scope='Exact product in the conformal-image vacuum; local H3 only, with hbar=1.',
            reference='Arrechea et al., Phys. Rev. D 111, 085009 (2025), sec. IV.3, doi:10.1103/PhysRevD.111.085009.',
            rows=[br_local(1.), br_local(2.)]),
        limitation=('Validates radial transfer and kernel normalization, not a full Boulware RSET '
                    'mode sum, point-splitting subtraction, or a proof of horizon regularity.'))


if __name__ == '__main__':
    out = run()
    Path(__file__).with_name('rn-results.json').write_bytes((json.dumps(out, indent=2, allow_nan=False)+'\n').encode())
    print(f"Flat radial s wave: max relative error {out['flat_radial_s_wave']['max_relative_error']:.12g}")
    for row in out['extreme_rn_zero_frequency']['refinements']:
        print(f"Extreme RN omega=0: {row['cells_per_branch']} cells/branch, max relative error {row['max_relative_error']:.12g}")
    print(f"Bertotti-Robinson local check: mixed diagonal at M=1 {out['bertotti_robinson_local']['rows'][0]['mixed_T'][0]:.12g}; radial null=0")
