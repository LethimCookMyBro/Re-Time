"""Independent quadrature of the dynamical controller identity (A_pi = 1)."""
import math
import numpy as np

from galileon_ramp_domain import A, DURATION, L

nodes, weights = np.polynomial.legendre.leggauss(24)


def force(t, x):
    u = t+x
    z = np.clip(t/DURATION,0.,1.)
    a = A*z**3*(10-15*z+6*z*z)
    d = 30*A*z*z*(1-z)**2/DURATION
    dd = 60*A*z*(1-z)*(1-2*z)/DURATION**2
    ddd = np.where((t>0.) & (t<DURATION),60*A*(1-6*z+6*z*z)/DURATION**3,0.)
    c,s = np.cos(u),np.sin(u)
    jx = -dd*s-2*d*c+2*(d*d-a*dd)*s*c
    jt = jx+ddd*c-2*dd*s+(d*dd+a*ddd)*c*c+2*d*dd*s*s
    return -.5*a*c*jt,-.5*a*c*jx


def quad(f, end, pieces=1):
    step = end/pieces
    points = (np.arange(pieces)[:,None]+(1+nodes)/2)*step
    return np.sum(f(points)*weights)*step/2


def mean(f, t, branch):
    return np.sum(f(np.asarray(t)[...,None],L*(1+nodes)/2)[branch]*weights,axis=-1)/2


def coeff(t, x):
    end = min(DURATION,max(0.,t))
    tt = quad(lambda q:force(q,x)[0],end,16)
    mt = mean(force,t,1)
    tx = quad(lambda q:mean(force,q,1),end,16)
    xx = quad(lambda v:mt-force(t,v)[1],x)
    return np.array([tt,tx,xx])


h = .0001
worst = 0.
samples = 0
for t in (-4.,.01,10.,40.,52.,79.99,92.):
    for x in np.linspace(0.,L,9):
        dt = (coeff(t+h,x)-coeff(t-h,x))/(2*h)
        dx = (coeff(t,x+h)-coeff(t,x-h))/(2*h)
        worst = max(worst,np.max(np.abs(dt[:2]-dx[1:]-force(t,x))))
        assert np.max(np.abs(coeff(t,x+L)-coeff(t,x)))<4e-8
        samples += 1

plateau = np.array([coeff(90.,x) for x in np.arange(32)*L/32]).mean(axis=0)
np.testing.assert_allclose(plateau[:2],A*A/4,rtol=0.,atol=1e-10)
assert worst < 4e-8, worst
d1,d2,d3=15*A/(8*DURATION),10*math.sqrt(3)*A/(3*DURATION**2),60*A/DURATION**3
jx=d2+2*d1+d1*d1+A*d2
jt=jx+(1+A)*d3+2*d2+3*d1*d2
tt_bound=DURATION*A*jt/2
tx_bound=A*A/4
xx_bound=L*A*(jx+d1)/2
kinetic_lower=64-2*max(tt_bound+tx_bound,xx_bound+tx_bound)
assert kinetic_lower > 3.5
print(f"Controller divergence and periodicity: {samples} sampled events; max residual {worst:.9g}")
print(f"Final average pump energy and momentum transfer: {2*plateau[0]:.12g}, {2*plateau[1]:.12g} (A_pi=1)")
print(f"Analytic target kinetic lower bound at K_Q=64: {kinetic_lower:.9g} (A_pi=1)")
