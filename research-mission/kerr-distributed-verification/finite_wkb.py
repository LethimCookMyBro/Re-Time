#!/usr/bin/env python3
"""Finite-width circular-polarization check of vacuum null constraints, not a Kerr match."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(next(p / 'chronos/chronos_next_drive' for p in Path(__file__).resolve().parents
                           if (p / 'chronos/chronos_next_drive/kerr_null_shoot.py').is_file())))
from kerr_null_shoot import _bump


def compare(turns, nz, resolution, amplitude=.12, hand=1):
    """Resolve the m=3N ansatz on a smooth nonround reference for s=.2..1."""
    width, mu = .8, 3
    omega = hand * 2*np.pi/width
    dz = 2/nz
    z = -1 + dz*(np.arange(nz)+.5)
    q = 1-z*z
    h = q*(1+.25*q)
    lat = np.zeros_like(z)
    inside = abs(z)<.85
    lat[inside] = amplitude*np.exp(1-1/(1-(z[inside]/.85)**2))
    state = np.zeros((6, nz))
    state[0], state[1] = .2, 1.

    def dz_of(v):
        return np.gradient(v, dz, edge_order=2)

    def rhs(s, state):
        r, p, _, re, im, _ = state
        bump, dbump = _bump(s/width)
        f = bump*lat
        out = np.zeros_like(state)
        out[0] = p
        if not turns:
            out[1] = -r*(omega*f)**2/4
            out[2] = r*r*omega*mu*f*f/2
            out[5] = (mu*f)**2/(4*h)
            return out

        rho, drho = f/turns, dbump*lat/(turns*width)
        sh, ch = np.sinh(rho), np.cosh(rho)
        rate, m = -turns*omega, mu*turns
        out[1] = -r*(drho**2+(rate*sh)**2)/4
        a, b, d = .5*r*r*drho, .5*r*r*rate*sh*ch, -.5*r*r*rate*sh**2
        out[2] = m*d + dz_of(h*d)
        u = (dz_of(h*a)+m*a+1j*(dz_of(h*b)+m*b))*np.exp(1j*rate*s)
        out[3], out[4] = u.real, u.imag
        # Project out the phi-zero torsion before taking the inverse-metric norm.
        out[5] = ch*(re**2+im**2)/(h*r**4)
        return out

    steps = resolution*max(turns, 4)
    dt = width/steps
    for i in range(steps):
        s = i*dt
        a = rhs(s, state)
        b = rhs(s+dt/2, state+dt*a/2)
        c = rhs(s+dt/2, state+dt*b/2)
        d = rhs(s+dt, state+dt*c)
        state += dt*(a+2*b+2*c+d)/6
    r, p, axial, re, im, action = state
    if not np.isfinite(state).all() or p.min() <= 0 or r.min() <= 0:
        raise ValueError('non-expanding or non-finite branch')
    return dict(r=r, theta=2*p/r, axial=axial, action=4*np.pi*action.mean(),
                terminal_nonaxial_norm=float(np.sqrt(np.mean((re**2+im**2)/(h*r**4)))))


def rms(v):
    return float(np.sqrt(np.mean(v**2)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--turns', type=int, nargs='+', default=[4, 8, 16, 32])
    parser.add_argument('--nz', type=int, default=128)
    parser.add_argument('--steps-per-turn', type=int, default=48)
    args = parser.parse_args()
    if (len(args.turns)<2 or args.turns!=sorted(set(args.turns)) or args.turns[0]<4 or
            args.nz<32 or args.steps_per_turn<32):
        parser.error('require at least two increasing N >= 4, nz >= 32, steps per turn >= 32')
    limit = compare(0, args.nz, args.steps_per_turn)
    rows = []
    for n in args.turns:
        now = compare(n, args.nz, args.steps_per_turn)
        rows.append(dict(N=n, m=3*n, theta_min=float(now['theta'].min()),
                         J=float(now['axial'].mean()/2), Iosc=now['action'],
                         theta_rms_error=rms(now['theta']-limit['theta']),
                         axial_Z_rms_error=rms(now['axial']-limit['axial']),
                         Iosc_relative_error=abs(now['action']/limit['action']-1),
                         terminal_nonaxial_norm=now['terminal_nonaxial_norm']))
    n = args.turns[-1]
    refined = compare(n, 2*args.nz, 2*args.steps_per_turn)
    forward = compare(args.turns[0], args.nz, args.steps_per_turn)
    reverse = compare(args.turns[0], args.nz, args.steps_per_turn, hand=-1)
    zero = compare(args.turns[0], args.nz, args.steps_per_turn, amplitude=0)
    grid_error = abs(refined['action']/rows[-1]['Iosc']-1)
    errors = ('theta_rms_error', 'axial_Z_rms_error', 'Iosc_relative_error')
    checks = dict(expanding=all(row['theta_min']>0 for row in rows),
                  positive=all(row['J']>0 and row['Iosc']>0 for row in rows),
                  converges=all(all(b[k]<a[k] for a,b in zip(rows, rows[1:])) for k in errors),
                  action_grid_resolved=bool(grid_error < .1*rows[-1]['Iosc_relative_error']),
                  zero_shear_control=bool(np.allclose(zero['theta'], 2, rtol=0, atol=1e-12)
                                            and zero['action']==0 and not zero['axial'].any()),
                  flip_mean_spin=bool(np.isclose(forward['axial'].mean(), -reverse['axial'].mean(),
                                                  rtol=1e-10, atol=0)),
                  reflection_same_action=bool(np.isclose(forward['action'], reverse['action'],
                                                         rtol=1e-10, atol=0)))
    print(json.dumps(dict(fixture='fixed nonround diagonal h=(1-z^2)[1+.25(1-z^2)]; no Kerr jet fit',
                          limit=dict(theta_min=float(limit['theta'].min()),
                                     J=float(limit['axial'].mean()/2), Iosc=limit['action']),
                          finite=rows, action_grid_relative_error=grid_error, checks=checks), indent=2))
    return 0 if all(checks.values()) else 1


if __name__ == '__main__':
    sys.exit(main())
