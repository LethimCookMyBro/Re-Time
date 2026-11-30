"""Independent Galerkin and weak-source spectral checks; NumPy only."""

import argparse
import json

import numpy as np


def bump(x):
    return np.maximum(0.0, 1.0 - x*x)**4


def model(sites=79):
    h = 2.6 / (sites + 1)
    x = np.linspace(-1.3, 1.3, sites + 2)[1:-1]
    sec2 = np.cos(x)**-2
    lap = (2*np.eye(sites) - np.eye(sites, k=1) - np.eye(sites, k=-1)) / h**2

    def bottom(mass):
        ev, v = np.linalg.eigh(lap + np.diag(mass**2 * sec2))
        return np.sqrt(ev[0]), v[:, 0] * np.sign(sum(v[:, 0])) / np.sqrt(h)

    def kappa(w, f):
        dx = (np.r_[f[1:], 0.0] - np.r_[0.0, f[:-1]]) / (2*h)
        return -dx / np.sqrt(2*w) - 1j*np.sqrt(w/2)*f

    omega, u = bottom(.9)
    nu, z = bottom(6.0)
    b = bump((x + .55)/.08)
    g = 4*b
    alpha = h * np.sum(sec2*.9*g*z*u*u)
    beta = h * np.sum(sec2*g*g*z*z*u*u/2)
    quartic = h * np.sum(.125*z**4)
    weights = bump((x - .45)/.13)
    weights /= sum(weights)
    weights /= sec2

    def pulse(t):
        e = np.asarray(t)[..., None] - (x + .65)
        return np.where((e > 0) & (e < .9), np.sin(np.pi*e/.9)**4*np.cos(5.5*e), 0) @ (h*b*z)

    det = tuple((weights@abs(k)**2, weights@(k*k)) for k in (kappa(omega, u), kappa(nu, z)))
    return (omega, nu, alpha, beta, quartic), det, pulse


def band(diag, second=None, fourth=None):
    mat = np.diag(diag)
    for offset, entries in ((2, second), (4, fourth)):
        if entries is not None and len(entries):
            upper = np.diag(entries, offset)
            mat = mat + upper + upper.conj().T
    return mat


def operators(params, det, na, nb):
    omega, nu, alpha, beta, quartic = params
    a, b = np.arange(na), np.arange(nb)
    a2 = np.sqrt((a[:-2]+1)*(a[:-2]+2))
    b2 = np.sqrt((b[:-2]+1)*(b[:-2]+2))
    b4 = np.sqrt((b[:-4]+1)*(b[:-4]+2)*(b[:-4]+3)*(b[:-4]+4))
    # These are P X^k P, not (P X P)^k: coefficients include paths outside P.
    upper = np.diag(np.sqrt(b[1:] / (2*nu)), 1)
    x = upper + upper.T
    x2 = band(2*b+1, b2) / (2*nu)
    x4 = band(6*b*b+6*b+3, (4*b[:-2]+6)*b2, b4) / (2*nu)**2
    nq2 = band(2*a, a2) / (2*omega)
    ia, ib = np.eye(na), np.eye(nb)
    h = np.diag((omega*a[:, None]+nu*b).ravel())
    h += np.kron(nq2, alpha*x+beta*x2) + np.kron(ia, quartic*x4)
    oa = np.kron(band(2*a*det[0][0], a2*det[0][1]), ib)
    ob = np.kron(ia, band(2*b*det[1][0], b2*det[1][1]))
    return h, np.kron(ia, x), oa, ob


def integrate(params, det, pulse, na, nb, steps, amplitude):
    h, x, oa, ob = operators(params, det, na, nb)
    energies, basis = np.linalg.eigh(h)
    gaps = energies - energies[0]
    x, oa, ob = (basis.T @ op @ basis for op in (x, oa, ob))
    obs = np.array([oa, ob])
    t = np.linspace(0.0, 2.15, 2*steps+1)
    dt = t[2]
    j = pulse(t)
    phase = np.exp(1j*t[:, None]*gaps)
    weights = bump((t[::2]-1.52)/.135)
    weights /= sum(weights)
    # Dressed-ground Lehmann integral: first-order drive, not propagation of the wavefunction.
    integrand = j[:, None]*phase
    increments = (dt/6)*(integrand[:-2:2]+4*integrand[1::2]+integrand[2::2])
    prefix = np.vstack((np.zeros_like(gaps), np.cumsum(increments, axis=0)))
    kernel = (weights[:, None]*phase[::2].conj()*prefix).sum(axis=0)*x[:, 0]
    slopes = -2*np.imag(obs[:, 0] @ kernel)
    work2 = np.sum(gaps*abs(x[:, 0]*prefix[-1])**2)
    gate_phase = weights @ phase[::2]
    v = obs[:, :, 0]*gate_phase
    v[:, 0] = 0
    ground_cov = np.real(v.conj()@v.T)

    def rhs(i, state, a):
        return 1j*j[i] * phase[i, :, None]*(x @ (phase[i, :, None].conj()*state))*a

    def rk4(i, state, shift, a):
        signed_dt = shift*dt
        k1 = signed_dt*rhs(i, state, a)
        k2 = signed_dt*rhs(i+shift, state+k1/2, a)
        k3 = signed_dt*rhs(i+shift, state+k2/2, a)
        k4 = signed_dt*rhs(i+2*shift, state+k3, a)
        return state + (k1+2*k2+2*k3+k4)/6

    # Finite amplitude validation uses an interaction-frame RK4 state, independent of the Lehmann sum.
    amps = np.array([amplitude, -amplitude])
    c = np.zeros((len(gaps), 2), complex)
    c[0] = 1
    means = np.zeros((2, 2))
    work = np.zeros(2)
    resid = 0.0
    velocity = 1j*(gaps[:, None]-gaps)*x
    columns = {}
    for ii in range(steps+1):
        i = 2*ii
        state = phase[i, :, None].conj()*c
        if weights[ii] > 0:
            read = np.einsum('oij,jp->iop', obs, state)
            means += weights[ii]*np.einsum('ip,iop->op', state.conj(), read).real
            columns[ii] = weights[ii]*phase[i, :, None]*read.reshape(len(gaps), 4)
        dwork = j[i]*amps*np.einsum('ip,ij,jp->p', state.conj(), velocity, state).real
        if i:
            work += dt*(previous+dwork)/2
        previous = dwork
        de = gaps@abs(c)**2
        resid = max(resid, np.max(abs(de-work)))
        if i < 2*steps:
            c = rk4(i, c, 1, amps)

    # Backward columns give the full Heisenberg-smeared square, without assuming Gaussianity.
    covector = np.zeros((len(gaps), 4), complex)
    for ii in range(max(columns), -1, -1):
        if ii in columns:
            covector += columns[ii]
        if ii:
            covector = rk4(2*ii, covector, -1, np.tile(amps, 2))
    covector = covector.reshape(len(gaps), 2, 2)
    column_error = np.max(abs(covector[0]-means))
    covector[0] = 0
    branch_cov = np.einsum('iop,iqp->poq', covector.conj(), covector).real

    norm_error = np.max(abs(np.sum(abs(c)**2, axis=0)-1))
    return dict(dressed_ground=float(energies[0]), first_gaps=gaps[1:8].tolist(),
                reference_mean=obs[:, 0, 0].real.tolist(),
                ground_gate_covariance=ground_cov.tolist(), gate_slopes=slopes.tolist(),
                gate_central_slopes=((means[:, 0]-means[:, 1])/(2*amplitude)).tolist(),
                gate_mean_shifts=(means-obs[:, 0, 0, None].real).tolist(),
                branch_gate_covariance=branch_cov.tolist(), covariance_column_error=float(column_error),
                endpoint_energy=de.tolist(), endpoint_work=work.tolist(),
                exact_weak_work_coefficient=float(work2),
                endpoint_weak_work_coefficient=float(np.mean(de)/amplitude**2),
                max_work_residual=float(resid), norm_error=float(norm_error))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sites', type=int, default=79)
    p.add_argument('--na', type=int, default=8)
    p.add_argument('--nb', type=int, default=8)
    p.add_argument('--steps', type=int, default=1075)
    p.add_argument('--amplitude', type=float, default=.02)
    args = p.parse_args()
    assert min(args.na, args.nb) >= 4 and args.amplitude > 0
    params, det, pulse = model(args.sites)
    run = integrate(params, det, pulse, args.na, args.nb, args.steps, args.amplitude)
    half = integrate(params, det, pulse, args.na, args.nb, args.steps, args.amplitude/2)
    even = integrate((*params[:2], 0.0, *params[3:]), det, pulse, args.na, args.nb,
                     args.steps, args.amplitude)
    h, x, oa, ob = operators(params, det, args.na, args.nb)
    big = operators(params, det, args.na+2, args.nb+4)
    keep = np.arange((args.na+2)*(args.nb+4)).reshape(args.na+2, args.nb+4)[:args.na, :args.nb].ravel()
    projection_error = float(max(np.max(abs(s-b[np.ix_(keep, keep)])) for s, b in zip((h, x, oa, ob), big)))
    slope_error = np.max(abs(np.subtract(half['gate_slopes'], half['gate_central_slopes'])))
    work_error = abs(half['endpoint_weak_work_coefficient']/half['exact_weak_work_coefficient']-1)
    assert projection_error < 1e-12
    assert np.max(np.abs(even['gate_slopes'])) < 1e-12
    assert np.max(np.abs(even['gate_central_slopes'])) < 1e-12
    assert slope_error < 2e-8 and work_error < 1e-6
    assert max(half['endpoint_energy']) > 0 and half['norm_error'] < 1e-11
    assert half['max_work_residual'] < 2e-9
    assert run['covariance_column_error'] < 1e-11
    for covariance in (*run['branch_gate_covariance'], run['ground_gate_covariance']):
        assert np.min(np.linalg.eigvalsh(covariance)) >= 0
    assert np.max(np.abs(np.diff(even['branch_gate_covariance'], axis=0))) < 1e-11
    print(json.dumps(dict(status='PASS', sites=args.sites, cutoff=[args.na, args.nb], steps=args.steps,
                          coefficients=dict(zip(('omega', 'nu', 'alpha', 'beta', 'quartic'), params)),
                          amplitude=args.amplitude, finite_difference=run, half_amplitude=half,
                          alpha_zero=even, projection_error=projection_error), indent=2))


if __name__ == '__main__':
    main()
