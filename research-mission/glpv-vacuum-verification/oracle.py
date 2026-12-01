# Cross-check against the existing independent rational/whitened MRV audit.
import math
from decimal import Decimal as D, localcontext
from bh_signal_gate import background, symbols
from glpv_vacuum import tail
max_F=max_delta=0.
for rho in (2,4,8,12,16,20):
    obj=tail(rho)
    _,p,_,_,_,df,_=background(rho)
    radial,ang,w=symbols(rho)
    max_F=max(max_F,abs(float(obj["F"])-1-df))
    max_delta=max(max_delta,abs(float(obj["delta"])-w/p**2))
    assert math.isclose(radial[1],float(obj["c_r2"]),abs_tol=1e-14)
assert max_F<2e-15 and max_delta<2e-15
print(f"Legacy MRV cross-check: max tensor difference={max_F:.4g}; scalar gap difference={max_delta:.4g}")
# Even the alternative printed 2G4_X prefactor cannot repair the limiting odd sign.
with localcontext() as ctx:
    ctx.prec=80
    t=tail(60)
    a0,a1,a2,c,e=t["coeff"]
    v=D(".5")/((-t["rho"]/3).exp())
    answers=[1+2*(a0+(1-2*a)*a1*v+((1-4*a)*a2+4*c)*v*v+4*e*v**3) for a in (1,2)]
    assert max(abs(x+D(".375")) for x in answers)<D("2e-8")
    print("Same H-limit with alpha=1,2 in radial ADM/TT cross-check:",*[float(x) for x in answers])
