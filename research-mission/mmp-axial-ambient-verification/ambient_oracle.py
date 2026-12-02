"""Independent cylindrical integration and invariant checks, no line-chart import."""
import json
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

data=json.loads(Path(__file__).with_name("results.json").read_bytes())
def nu(r,z):
    x,y=z+.5,z-.5
    return x/np.hypot(r,x)-y/np.hypot(r,y)
def tor(r,z):
    y=1-nu(r,z)
    return (y-y**3)/2
def integral(n):
    x,w=leggauss(n)
    y=(x+1)/2
    a=y/(1-y)
    b=w/(2*(1-y)**2)
    r,z=a[None,:],a[:,None]
    weight=b[None,:]*b[:,None]
    p=nu(r,z)
    keep=(p>=2/data["q"])&(np.hypot(r,z-.5)>=1/math.sqrt(data["d"]))
    return float(2*np.sum(weight*np.where(keep,tor(r,z)**2/r,0.)))

vals=[integral(n) for n in (96,192,384)]
assert abs(vals[-1]-data["static_toroid_fine"])<3.e-4,vals
for r,z in ((.3,.7),(1.,.1),(.3,.15)):
    step=1.e-6
    value=nu(r,z)
    curl=np.array([-(tor(r,z+step)-tor(r,z-step))/(2*step*r),
                    (tor(r+step,z)-tor(r-step,z))/(2*step*r)])
    rp,rm=math.hypot(r,z-.5),math.hypot(r,z+.5)
    coeff=(3*(1-value)**2-1)/2
    rhs=coeff*np.array([r*(rp**-3-rm**-3),(z-.5)*rp**-3-(z+.5)*rm**-3])
    np.testing.assert_allclose(curl,rhs,rtol=1.e-7,atol=1.e-9)

x,y,z=data["tail"]
slope=(z["unclipped"]-y["unclipped"])/math.log(100)
assert abs(slope-data["tail_expected_log_slope"])<.005
assert z["cutoff"]<.75*z["unclipped"]
r,f,b=data["mouth_form"]
assert math.isclose(r,f+b,rel_tol=1.e-12)
assert data["raw_even_dc"]==0.<data["odd_dc"]
assert data["frozen_trials"][0]["root"]>data["frozen_trials"][1]["root"]>0
assert all(x["root"] is None for x in data["frozen_trials"][2:])
assert data["cut_loads"][1]["ratio_to_abs_throat"]>2.e6
assert data["orbit_to_frozen_root"]>600.
print(f"Direct cylindrical energy, 96/192/384 nodes: {vals}.")
print("Finite-difference Ampere check passed for three axisymmetric points.")
print(f"Tail logarithm coefficient {slope:.8f} versus analytic {data['tail_expected_log_slope']:.8f}.")
print("Opposite conormal, parity, and frozen-root discriminators passed.")
