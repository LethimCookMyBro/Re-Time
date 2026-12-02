"""Independent quadrature on one ramp plus exact constant-hold ray map."""
import json
import math
from pathlib import Path

r=json.loads(Path(__file__).with_name("results.json").read_bytes())
j=r["fine"]
def f(radius,m):
    return 1-2*m/radius
def S(radius,m):
    return radius+2*m*math.log(radius-2*m)
def integral(fn,n=2048):
    return (fn(0)+fn(1)+sum((4 if k%2 else 2)*fn(k/n) for k in range(1,n)))/(3*n)
def rates(z):
    R=30-18*(6*z**5-15*z**4+10*z**3)
    v=-18/160*(30*z*z*(1-z)**2)
    fm,fp=f(R,1.),f(R,1.15)
    return math.sqrt(fm+v*v)/fm,math.sqrt(fp+v*v)/fp
c=math.sqrt(f(45,1.15))
k=math.sqrt(f(30,1.15)/f(30,1.))
ramp=c*integral(lambda z:rates(z)[0]/k-rates(z)[1])*160
hold_rate=c*(1/(k*math.sqrt(f(12,1.)))-1/math.sqrt(f(12,1.15)))
floor=2*c*(S(45,1.15)-S(30,1.15)+(S(30,1.)-S(5,1.))/k)+10
local=c*((S(12,1.)-S(30,1.))/k-(S(12,1.15)-S(30,1.15)))
time0=200/math.sqrt(f(30,1.15))+160*integral(lambda z:rates(z)[1])
pred=floor+2*ramp+hold_rate*j["hold"]
assert abs(pred-j["final_loop"])<1.e-6
for key,target in (("radial_direct_tie",20.),("radial_null_equal",0.)):
    elapsed=(target-floor-ramp-local)/hold_rate
    assert 0<elapsed<j["hold"]
    t=c*(time0+elapsed/math.sqrt(f(12,1.15))+S(12,1.15)-S(45,1.15))
    assert abs(t-j[key]["emission_time"])<1.e-6
    print(f"{key}: independent hold formula gives external t={t:.10f}")
z=math.sqrt(f(12,1.15)/f(12,1.))/k
assert math.isclose(z*j["hold_radial_stress"]["E_out_over_in"],1.,rel_tol=1.e-14)
assert z**(-701)<1000<z**(-702)
assert j["hold_radial_stress"]["affine_ANEC_times_G"] < -j["hold_radial_stress"]["incoming_lower_cost"]
assert r["short"]["final_loop"]>0 and j["reflector_control"]>0
print(f"Independent settled return {pred:.12f}; held ray slope {z:.12f}.")
print("Both crossing times, affine gain, negative null cost and positive controls passed.")
