"""Independent algebra/limit checks on the recorded transfer."""
import json
import math
from pathlib import Path

data=json.loads(Path(__file__).with_name("results.json").read_bytes())
p,r=data,data["refined"]
for x in (p,r,*data["tapers"]):
    assert x["encoded_common_power"]<1e-25
    assert x["no_prefront"] and x["same_clock_return_peak_d"]>x["local_return_earliest_d"]
    assert x["link_open_return_power"]==x["rn_opposite_port_power"]==0.
    assert x["encoded_recovered_power"]<1-x["encoded_common_power"]+1e-12
    assert abs(x["trace_error"])<1e-9

d=r["drift_common_power"]
order=math.log(d[2]/d[0],4)
assert 1.95<order<2.05
assert p["histogram_carrier_error"]/r["histogram_carrier_error"]>3.9
assert abs(p["encoded_recovered_power"]-r["encoded_recovered_power"])<8.e-5
assert abs(p["same_clock_return_peak_d"]-r["same_clock_return_peak_d"])<=p["dt_d"]
assert data["tapers"][0]["discard_power_bound"] > r["discard_power_bound"] > data["tapers"][1]["discard_power_bound"]
assert r["encoded_offband_power"]<2.1e-5
s=data["gap_scan"]
assert all(a["quadrupole_pole_residue"]>b["quadrupole_pole_residue"] for a,b in zip(s,s[1:]))
assert s[-1]["photon_gap_ratio"]<.2 and s[-1]["quadrupole_pole_residue"]<s[-1]["residue_ceiling_for_point2_gap"]

dly=(1.,3.,6.)
a=(1.,-1.,0.)
b=(0.,1.,-1.)
def h(v,w):
    return sum(z*complex(math.cos(w*t),math.sin(w*t)) for z,t in zip(v,dly))
w=.4
d0,d1=h(a,w),h(b,w)
n=abs(h(a,1.01*w)*d1-h(b,1.01*w)*d0)
assert abs(d0*d1-d1*d0)==0. and n>0.
print(f"Independent triplet algebra: stationary residual 0; 1% stretch magnitude={n:.10g}.")
print(f"Recorded drift power order={order:.6f}; coarse/fine carrier error ratio={p['histogram_carrier_error']/r['histogram_carrier_error']:.6f}.")
print(f"Reduced encoded recovery={r['encoded_recovered_power']:.10g}; late station peak {r['same_clock_return_peak_d']:.10g} d/c.")
print("All causal, rank, tail and gap-tradeoff checks passed.")
