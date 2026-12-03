"""Numerical cross-check: Cartesian Kerr–Schild core (Python + NumPy).

Convention: eta=(-,+,+,+), R_ij=d_k Gamma^k_ij-d_j Gamma^k_ik+...
The affine ray is backward in T with this choice of k^sharp.
"""

import numpy as np


ETA = np.diag([-1., 1., 1., 1.])
A = 0.37
MU = 0.36
V = np.array([0.60, np.sqrt(1 - 0.60**2 - MU**2), MU])
U0 = 0.23
BASIS = np.eye(4)


def radial(r):
    return 0.08 + 0.50*r - 0.19*r*r + 0.035*r**3


def profile(T, r, mu, varied):
    u, m = T + r - U0, mu - MU
    return radial(r) + varied*((0.12*r*r + 0.20)*u + 0.30*(1+r)*m
                              + 0.08*u*u - 0.17*u*m + 0.24*m*m)


def geometry(q):
    _, x, y, z = q
    d = x*x + y*y + z*z - A*A
    r = np.sqrt((d + np.sqrt(d*d + 4*A*A*z*z)) / 2)
    s = r*r + A*A
    k = np.array([1, (r*x + A*y)/s, (r*y - A*x)/s, z/r])
    return r, k


def metric(q, varied):
    r, k = geometry(q)
    sigma = r*r + A*A*k[3]*k[3]
    return ETA + (2*profile(q[0], r, k[3], varied)/sigma)*np.outer(k, k)


def connection(q, varied):
    dg = np.array([metric(q + 1e-25j*b, varied).imag/1e-25 for b in BASIS])
    return 0.5*np.einsum('ad,ijd->aij', np.linalg.inv(metric(q, varied)),
                         dg + dg.swapaxes(0, 1) - dg.transpose(1, 2, 0))


def ricci(q, varied, h):
    gamma = connection(q, varied)
    dgamma = np.array([(connection(q - 2*h*b, varied)
                       - 8*connection(q - h*b, varied)
                       + 8*connection(q + h*b, varied)
                       - connection(q + 2*h*b, varied))/(12*h) for b in BASIS])
    return (np.einsum('kkij->ij', dgamma) - np.einsum('jkik->ij', dgamma)
            + np.einsum('kkm,mij->ij', gamma, gamma)
            - np.einsum('kjm,mik->ij', gamma, gamma))


def frame(q, varied):
    r, k = geometry(q)
    l = ETA @ k
    n = k/2 - (profile(q[0], r, k[3], varied)/(r*r + A*A*k[3]**2))*l
    e = np.cross(k[1:], [0., 0., 1.])
    e /= np.linalg.norm(e)
    return np.array([l, n, np.r_[0., e], np.r_[0., np.cross(k[1:], e)]])


def main():
    tol = 1e-8
    null_frame_metric = np.eye(4)
    null_frame_metric[:2, :2] = [[0., 1.], [1., 0.]]
    for r in (0.85, 1.35, 2.20):
        q = np.r_[U0 - r, r*V + A*np.cross([0., 0., 1.], V)]
        r_q, k = geometry(q)
        assert abs(r_q-r) < 1e-14 and abs(k[3]-MU) < 1e-14
        dr = np.array([geometry(q + 1e-25j*b)[0].imag/1e-25 for b in BASIS])
        assert abs((ETA @ k) @ dr - 1.) < 1e-14
        sigma = r*r + A*A*MU*MU
        fp, fpp = 0.50 - 0.38*r + 0.105*r*r, -0.38 + 0.210*r
        target = -fpp/sigma + 4*(r*fp - radial(r))/sigma**2
        samples = []
        for variant in (False, True):
            f = frame(q, variant)
            assert np.max(np.abs(f @ metric(q, variant) @ f.T - null_frame_metric)) < 1e-14
            projected = [(f @ ricci(q, variant, h) @ f.T) for h in (0.004, 0.002, 0.001)]
            p = projected[-1]
            xi = np.diag(p)[2:] - p[0, 1]
            errors = [np.max(np.abs(np.diag(m)[2:] - m[0, 1] - target)) for m in projected]
            null_error = np.max(np.abs(p[0, [0, 2, 3]]))
            screen_error = abs(p[2, 3])
            symmetry_error = np.max(np.abs(p-p.T))
            refinement_delta = np.max(np.abs(projected[-1] - projected[-2]))
            print(f'r={r:.2f} varied={int(variant)} Xi=({xi[0]:+.10f},{xi[1]:+.10f}) '
                  f'formula={target:+.10f} Xi_errors={",".join(f"{v:.1e}" for v in errors)} '
                  f'null={null_error:.1e} screen={screen_error:.1e} sym={symmetry_error:.1e} '
                  f'refine={refinement_delta:.1e}')
            assert max(errors[-1], null_error, screen_error, symmetry_error, refinement_delta) < tol
            samples.append(p)
        tensor_delta = samples[1] - samples[0]
        print(f'  delta R(nn)={tensor_delta[1, 1]:+.8f} '
              f'delta R(ne1)={tensor_delta[1, 2]:+.8f} '
              f'delta R(ne2)={tensor_delta[1, 3]:+.8f}')
        assert np.max(np.abs(tensor_delta[1, 1:])) > 1e-3
    print('RICCI_CROSS_CHECK_PASS')


if __name__ == '__main__':
    main()
