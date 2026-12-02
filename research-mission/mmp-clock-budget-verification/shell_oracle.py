"""Independent optical length and high-precision relative clock phase."""
from decimal import Decimal as D,getcontext
import json
import math
from pathlib import Path

getcontext().prec=48
v=json.loads(Path(__file__).with_name("shell-results.json").read_bytes())

def simpson(f,a,b,n):
    h=(b-a)/n
    return h*(f(a)+f(b)+sum((4 if j%2 else 2)*f(a+h*j) for j in range(1,n)))/3

def phase(m,dm):
    def f(r):
        return 1-2*m/r+1/r**2
    def shape(u):
        return 6*u**5-15*u**4+10*u**3,30*u**2*(u-1)**2
    G=((f(D(30))-dm/15)/f(D(30))).sqrt()
    def value(s):
        ua=min(D(1),max(D(0),(s-200)/160))
        ub=min(D(1),max(D(0),(s-960)/160))
        a,av=shape(ua)
        b,bv=shape(ub)
        r=30-18*(a-b)
        v2=(18*(av-bv)/160)**2
        fm=f(r)
        fp=fm-2*dm/r
        return (fm+v2).sqrt()/(fm*G)-(fp+v2).sqrt()/fp
    return float(simpson(value,D(200),D(1120),1840))

for label in ("fine","tiny"):
    x=v[label]
    m,dm=(x[k] for k in ("inner_mass","shell_mass"))
    def f(r,mass):
        return 1-2*mass/r+1/r**2
    n=math.sqrt(f(45.,m+dm))
    G=math.sqrt(f(30.,m+dm)/f(30.,m))
    delay=2*n*(simpson(lambda r:1/f(r,m+dm),30.,45.,600)+
                  simpson(lambda r:1/f(r,m),5.,30.,1600)/G)
    pr=phase(D(str(m)),D(str(dm)))
    assert math.isclose(x["phase_after"],pr,rel_tol=2.e-10)
    assert abs(x["proper_echo_early"]-delay)<1.e-8 and abs(x["proper_echo_after"]-delay)<1.e-8
    assert x["minimum_arrival_slope"]>.99 and x["min_sigma_G"]>0 and x["max_abs_pressure_over_sigma"]<1
    print(f"{label}: independent decimal phase {pr:.12g}; static proper echo {delay:.12g}; order maintained.")
ratio=v["coarse"]["conservation_relative"]/v["fine"]["conservation_relative"]
assert 3.9<ratio<4.1
print(f"Conservation residual coarse/fine {ratio:.6f}; exact positive-lapse radar controls passed.")
