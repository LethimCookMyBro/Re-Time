"""Replay the axisymmetric Kerr-cut connector sweep and weighted falsifier."""
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path[:0] = [
    str(path) for parent in Path(__file__).resolve().parents
    if (path := parent / 'chronos' / 'chronos_next_drive').is_dir()
]
from inner_cap_gate import InnerCut, first_mass_zero
from kerr_null_shoot import _analytic_kerr


def evaluate(cut, jobs, nz, nt):
    dz = 2 / nz
    z = -1 + (np.arange(nz) + .5) * dz
    x = cut.polar_label(z)
    A = cut.A(x)
    h, _, _, kerr_k, _ = _analytic_kerr(cut, z)
    u = x*x
    up = 2*x*cut.R2/np.sqrt(A)
    upp = 2*cut.R2**2*(A-cut.B*x*x)/A**2
    c, k, z0, lo, hi = (v[:, None] for v in np.asarray(jobs).T)
    d = c*(1-z**(2*k))*z*z/(z*z+z0*z0)

    def step(s):
        t = np.clip((s-lo)/(hi-lo), 0., 1.)
        return t**3*(10.+t*(-15.+6.*t)), 30.*t*t*(1.-t)**2/(hi-lo)

    s = np.linspace(.005, 1., nt+1)
    dt = s[1]-s[0]
    r = np.full((nt+1, len(jobs), nz), s[0])
    p = np.ones_like(r)
    for i, si in enumerate(s[:-1]):
        e0 = (step(si)[1]*d)**2/4
        em = (step(si+dt/2)[1]*d)**2/4
        e1 = (step(si+dt)[1]*d)**2/4
        ri, pi = r[i], p[i]
        a, b = pi, -ri*e0
        cc, dd = pi+dt*b/2, -(ri+dt*a/2)*em
        ee, ff = pi+dt*dd/2, -(ri+dt*cc/2)*em
        g, j = pi+dt*ff, -(ri+dt*ee)*e1
        r[i+1] = ri+dt*(a+2*cc+2*ee+g)/6
        p[i+1] = pi+dt*(b+2*dd+2*ff+j)/6
    scale = cut.R/r[-1]
    r *= scale
    p *= scale
    theta = 2*p[-1]/cut.R
    target = 2*np.pi*cut.R2*np.mean(u*u*kerr_k**2/theta, axis=-1)
    budget = 4*np.pi-2*np.pi*cut.R2*np.mean(kerr_k**2/theta, axis=-1)

    def dx(v):
        return np.gradient(v, dz, axis=-1, edge_order=2)

    Q = np.empty((nt+1, len(jobs)))
    action = np.empty_like(Q)
    square = np.empty_like(Q)
    Z = np.zeros_like(d)
    for i, si in enumerate(s):
        f, fp = step(si)
        H = h*np.exp((f-1)*d)
        rr, pp = r[i], p[i]
        Q[i] = 4*np.pi+4*np.pi*np.mean(H*(-u*upp+2*u*up*dx(np.log(rr))), axis=-1)
        source = -dx(H*rr**2*fp*d)/(2*H)-rr*dx(pp)+pp*dx(rr)
        if i:
            Z += dt*(source+previous)/2
        previous = source
        eta = Z/rr**2
        action[i] = 4*np.pi*np.mean(H*eta**2, axis=-1)
        square[i] = 4*np.pi*np.mean(H*(u*eta+up)**2, axis=-1)

    def average(v):
        return s[0]*v[0]+np.trapezoid(v, s, axis=0)

    Qavg, I, S = average(Q), average(action), average(square)
    collar = lo[:, 0]*square[0]
    polar = np.sqrt(4*np.pi*np.mean(h*(eta+dx(np.log(theta/kerr_k)))**2, axis=-1))
    return list(zip(jobs, theta.min(axis=-1), Qavg, target, I, budget,
                    S, collar, I-budget, S-Qavg+target, polar))


def main():
    cut = InnerCut(.05, (1+first_mass_zero(.05)['fraction'])/2)
    grid = list(product((.1,.2,.3,.4,.6,1.), (1,2,4), (.08,.18,.35),
                        (.01,.12,.25,.4), (.58,.78,.995)))
    coarse = []
    for start in range(0, len(grid), 48):
        coarse.extend(evaluate(cut, grid[start:start+48], 256, 144))
    positive = [row for row in coarse if row[1] > 0 and row[5] > 0
                and np.isfinite(row[1:]).all()]
    weak = [row for row in positive if row[2] >= row[3]]
    joint = sorted((row for row in weak if row[4] < row[5]), key=lambda row: row[4]/row[5])
    print('total positive_theta_and_budget weak_Q_pass weak_Q_and_action_pass:',
          len(grid), len(positive), len(weak), len(joint))
    assert (len(grid), len(positive), len(weak), len(joint)) == (648, 648, 57, 4)
    for nz, nt in ((256, 144), (512, 288), (1024, 576)):
        print(nz, nt, 'params theta_min Qavg Qtarget I budget weighted_square',
              'flat_square I_minus_budget weighted_residual polar_L2')
        rows = evaluate(cut, [row[0] for row in joint], nz, nt)
        for params, *values in rows:
            print(params, ' '.join(f'{value:.10f}' for value in values))
        assert all(row[9] > 28 for row in rows)


if __name__ == '__main__':
    main()
