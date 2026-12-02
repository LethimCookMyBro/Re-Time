"""Continuum coefficient functions for a finite radial pump, in c=hbar=1 units."""
from math import asin, erf, exp, expm1, isfinite, pi, sqrt


def gaussian(x):
    return exp(-x*x/2)


def gaussian_prime(x):
    return -x*gaussian(x)


def bump(x):
    return exp(-1/(1-x*x)) if abs(x) < 1 else 0.


def bump_prime(x):
    return -2*x*bump(x)/(1-x*x)**2 if abs(x) < 1 else 0.


GAUSSIAN = gaussian, gaussian_prime
BUMP = bump, bump_prime


def _difference(f, a, b):
    if f is gaussian and abs(a-b)*(abs(a)+abs(b)) < 1.:
        return exp(-b*b/2)*expm1((b-a)*(b+a)/2)
    return f(a)-f(b)


def wave(t, r, profile=GAUSSIAN):
    """Unit-amplitude radial free wave, smooth across r=0 (width fixed to one)."""
    f, df = profile
    # shortcut: symmetric continuum limit at tiny r; use higher terms if resolving r^2 corrections here.
    return _difference(f,t-r,t+r)/r if abs(r)>1.e-7 else -2*df(t)


def cosine_kernel(t, r, tau, profile=GAUSSIAN):
    """cos(tau sqrt(-Delta)) applied to chi(t-tau)^2, exact spherical reduction."""
    f, df = profile
    if r == 0:
        a, b = t-2*tau, t
        diff = _difference(f,a,b)/tau
        return -diff**2-2*diff*(df(a)+df(b))
    u, v = t-r, t+r
    def part(a, b, rad):
        if abs(rad) < 1.e-13:
            return 0.
        return _difference(f,a,b)**2/rad
    return (part(u-2*tau,v,r+tau)+part(u,v-2*tau,r-tau))/(2*r)


def log_integrand(t, r, tau, mu, v0, profile=GAUSSIAN):
    """Subtracted radial kernel for log(-Box)_ret at one point, without -2 prefactor."""
    return ((cosine_kernel(t,r,tau,profile)-v0)-expm1(-mu*tau)*v0)/tau


def timelike_potential(omega, k, coupling, width, *, lorentzian=False):
    """Timelike part of Fourier(g chi^2), coupling=g*A^2, no spacelike extrapolation."""
    if not (all(map(isfinite,(omega,k,coupling,width))) and omega > k >= 0 and width > 0):
        raise ValueError("require a finite timelike momentum with k>=0 and positive pulse width")
    if lorentzian:
        return -2*pi**3*coupling*width**2*exp(-width*omega)
    x = width*k/2
    window = erf(x)/x if x != 0 else 2/sqrt(pi)
    return -2*pi**2.5*coupling*width**2*exp(-(width*omega)**2/4)*window


def energy(coupling, amplitude, width, *, lorentzian=False):
    """Incoming classical energy and leading produced energy, not final RSET."""
    if not (all(map(isfinite,(coupling,amplitude,width))) and width>0):
        raise ValueError("positive width and finite coupling/amplitude required")
    if lorentzian:
        return pi**2*amplitude**2/width, pi**2*coupling**2/(64*width)
    return 2*pi**1.5*amplitude**2/width, (sqrt(2*pi)/4)*asin(1/3)*coupling**2/width


def pump_sampled_null(center, width, amplitude):
    if not (width>0 and all(map(isfinite,(center,width,amplitude)))):
        raise ValueError("finite Gaussian time sample and amplitude required")
    d = 1+2*width**2
    mean, variance = center/d, width**2/d
    m2 = mean**2
    return (4*amplitude**2*exp(-center**2/d)/sqrt(d) *
            ((1-m2)**2+(6*m2-2)*variance+3*variance**2))


def vacuum_null_rms(width):
    if not (isfinite(width) and width>0):
        raise ValueError("finite positive Gaussian sample width required")
    return 1/(pi**2*sqrt(210)*width**4)



def gaussian_density(t, r, amplitude):
    # shortcut: center limit at small radius; raise to higher order to resolve r^2 there.
    if r < 1.e-7:
        dt, dr = 2*(1-t*t)*gaussian(t), 0.
    else:
        a, b = gaussian_prime(t-r), gaussian_prime(t+r)
        dt = (a-b)/r
        dr = -(a+b+wave(t,r))/r
    return amplitude**2*(dt*dt+dr*dr)/2


def weak_time_bounds(amplitude, coupling, width, gravity):
    # Gaussian bounds at O(G)+O(Gg), matched at mu*width=1.
    if not (amplitude != 0 and gravity > 0 and isfinite(gravity)):
        raise ValueError("nonzero amplitude and positive finite gravity required")
    e,_ = energy(coupling,amplitude,width)
    rho_max = 2.5*amplitude**2/width**4
    r = (3*e/(4*pi*rho_max))**(1/3)
    classical = 6*gravity*e/r
    quantum = (8*pi/6)*gravity*(116+4/exp(1))*abs(coupling)/(8*pi*pi*width**2)
    return classical, quantum
