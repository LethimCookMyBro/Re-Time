"""Check all three mixed Einstein components in optical areal coordinates (stdlib only)."""
import json
from fractions import Fraction as F
from pathlib import Path


def jet(coeffs, s):
    """Value and first two s-derivatives of a finite inverse-radius polynomial."""
    terms = [v/s**i for i, v in enumerate(coeffs)]
    return (sum(terms), -sum(i*t for i,t in enumerate(terms))/s,
            sum(i*(i+1)*t for i,t in enumerate(terms))/s**2)


def einstein(s, lapse, optical):
    # g=N^2[-dt^2+ds^2/U+s^2 dOmega^2]; L=dy/ds is the proper-radial factor.
    N, Ns, Nss = jet(lapse, s)
    U, Us, _ = jet(optical, s)
    R, Rs, Rss = s*N, N+s*Ns, 2*Ns+s*Nss
    invL2, Ls_over_L = U/N**2, Ns/N-Us/(2*U)
    curvature = (invL2*Rs**2-1)/R**2
    radial = invL2*(Rss-Rs*Ls_over_L)/R
    lapse_radial = invL2*Ns*Rs/(N*R)
    lapse_second = invL2*(Nss-Ns*Ls_over_L)/N
    return R, (2*radial+curvature, 2*lapse_radial+curvature,
               lapse_second+lapse_radial+radial)


def tensor_rows(M, e, k, du, dv):
    # e is geometric charge squared; du,dv change U,N at cubic order beyond RN.
    U = [1, -4*M, 3*(e-M**2), 6*M*(e-M**2)+du]
    N = [1, -M, (e-3*M**2)/2, 2*M*(e-2*M**2)+dv]
    observed = (-2*du+12*dv, du-12*dv, -3*du/2+18*dv)
    wanted = (4*k, 2*k, -3*k)
    rows = []
    for s in map(F, [10**3, 10**4, 10**5, 10**6, 10**7]):
        R, G = einstein(s, N, U)
        coeffs = [R**5*(g-sign*e/R**4) for g, sign in zip(G, [-1, -1, 1])]
        err = max(abs(c-t) for c, t in zip(coeffs, observed))
        rows.append(dict(s=int(s), scaled_coefficients=list(map(float, coeffs)),
                         max_abs_error=float(err)))
    assert all(b["max_abs_error"] < a["max_abs_error"]/9 for a, b in zip(rows, rows[1:]))
    assert rows[-1]["max_abs_error"] < 0.0001
    return dict(M=str(M),charge_squared=str(e),k=str(k),optical_cubic_shift=str(du),
                lapse_cubic_shift=str(dv),predicted_coefficients=list(map(str,observed)),
                wanted_coefficients=list(map(str,wanted)),matches_source=observed==wanted,
                data=rows)


def run():
    # At either end normalize time by a constant lambda: s=lambda R/N_seed.
    for lam in (F(1), F(7, 3)):
        for z in (F(1,30), F(1), F(3), F(40)):
            s = lam*(z+1)**2/z  # seed mass set to one
            d_s = lam*(1-1/z**2)
            d_l = lam*(z+1)**2/z**2
            assert (d_s/d_l)**2 == 1-4*lam/s
            # Zero-mode branches p=z/(z+1) and q=1/(z+1) have no common decaying mode.
            p, q, dp, dq = z/(z+1), 1/(z+1), 1/(z+1)**2, -1/(z+1)**2
            assert (z+1)**2*(p*dq-q*dp) == -1
    k = F(1, 10)
    rows = [tensor_rows(F(1), F(1), k, 0*k, 0*k),
            tensor_rows(F(1), F(1), k, 0*k, k/3),
            tensor_rows(F(1), F(1), k, -6*k, -2*k/3),
            tensor_rows(F(7, 6), F(3, 4), k, -6*k, -2*k/3),
            tensor_rows(F(1), F(1), F(0), F(0), F(0))]
    assert [r["matches_source"] for r in rows] == [False, False, True, True, True]
    return dict(method="Exact rational optical-coordinate curvature at five radii; JSON samples rounded.",
                source="Carlson et al., Eq. (93), https://arxiv.org/html/1008.1433v2",
                normalization="Unit end clock; k=n*G*hbar*M/(30*pi), e=Q_geom^2.",
                observable="R^5[G^a_b-diag(-e,-e,e,e)/R^4], order (t,r,theta).",
                frozen_optical="Exact U=(ds/dl_opt)^2=1-4*M_opt/s; nonzero k requires a cubic term.",
                lapse="R=s*N; ends with Q^2=M^2 need N=(1+sqrt(1-4*M/s))/2-2*k/(3*s^3)+o(s^-3).",
                zero_mode="Weighted l=0 Wronskian on the scalar-flat optical metric is -1 (z normalization).",
                limitations="Regular AF derivative expansion, standard static scalar ground state and Einstein branch. Tests no subleading RSET, global solution, stability, or return signal.",
                cases=rows)


if __name__ == "__main__":
    result = run()
    out = Path(__file__).with_name("independent-results.json")
    out.write_bytes((json.dumps(result, indent=2, allow_nan=False)+"\n").encode())
    assert json.loads(out.read_bytes()) == result
    print("PASS: exact optical identity, zero-mode W=-1, and 5 end-tensor controls")
