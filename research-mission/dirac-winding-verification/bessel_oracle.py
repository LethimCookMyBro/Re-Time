"""Independent Poisson/Bessel check of the winding null sum and tail."""
import math

from dirac_winding import spectrum
from fkz_finite_core import quad


def k2(x):
    return quad(lambda v:math.exp(-x*math.cosh(v))*math.cosh(2*v),0.,12.,
                (.125,.25,.5,1.,2.,4.,8.))


def coeff(s):
    return sum(n**3*(-1)**(s//n+1) for n in range(1,s+1) if s%n==0)


for alpha in (2.,5.,10.,20.,40.):
    value = 4*alpha**2*sum(coeff(s)*k2(s*alpha) for s in range(1,50))
    model = -spectrum(alpha,0)["scaled_null"]
    assert math.isclose(value,model,rel_tol=2e-11)
    factor = value/(4*alpha**2*k2(alpha))
    q = math.exp(-alpha)
    # Stable evaluation of Li_-3(q)/q - 1.
    upper = 1.203*q*(8-5*q+4*q*q-q**3)/(1-q)**4
    assert -2e-14<=factor-1<=upper+2e-14
    print(f"Neutral AP alpha={alpha:g}: Bessel null sum={value:.12g}; first-bundle excess={factor-1:.6g}")

for alpha,flux,mR,phase in ((2.,8,.5,math.pi),(2.,8,.5,0.),(2.,8,.5,1.4),(10.,100,.5,math.pi)):
    def channel(x):
        return -x*x*sum(math.cos(k*phase)*k2(k*x) for k in range(1,60))
    # The flux zero modes have mass m here, not angular degeneracy times two.
    value = flux*channel(alpha*mR)+sum(2*(flux+2*n)*channel(alpha*math.hypot(mR,math.sqrt(n*(n+flux))))
                                         for n in range(1,19))
    built = -spectrum(alpha,flux,mR,phase)["scaled_null"]
    assert math.isclose(value,built,rel_tol=2e-11,abs_tol=1e-11)
    print(f"Flux/mass/phase {flux}/{mR:g}/{phase:.8f}: independent null sum={value:.12g}")
