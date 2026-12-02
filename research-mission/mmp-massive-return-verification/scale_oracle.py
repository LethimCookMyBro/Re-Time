"""Independent checks of the recorded scale scan and exact inequalities."""
import json
import math
from pathlib import Path

data = json.loads(Path(__file__).with_name("results.json").read_bytes())
masses = (.25,.5,.75)
for row in data["scale"]:
    l, s, ell = row["L"], row["S"], row["ell"]
    for m, scaled in zip(masses,row["scaled"]):
        e = scaled/ell**2
        lc = math.pi*ell/2
        lo = math.exp(-m*s)/(math.pi*l)
        hi = math.exp(-m*s+4*m*math.asinh(1))/lc
        assert lo < e < hi, (m,e,lo,hi)
for index,m in enumerate(masses):
    slopes = []
    for offset in (0,1):
        a,b = data["scale"][-4+offset],data["scale"][-2+offset]
        slope = math.log(b["scaled"][index]/a["scaled"][index])/math.log(b["ell"]/a["ell"])
        assert abs(slope-(1-2*m)) < .015
        slopes.append(slope)
    print(f"m r_e={m}: slopes of |E_w| ell^2 = {slopes}; predicted {1-2*m:+.2f}")
s = data["cases"][-1]
assert s["T"]>.999 and s["frac_AP"]<1.e-10
assert abs(s["T"]+s["R"]-1)<1.e-12
p,f=s["packet"],data["packet_refinement"]
assert max(p["max_before_a"],p["max_before_b"],f["max_before_a"],f["max_before_b"])==0
assert abs(p["peak_a"]-f["peak_a"])<=p["dx"]
assert data["cutoff_relative_diff"]<2.e-11
qhi=math.floor(256/(16*math.pi))
qlo=math.ceil((.35*256)**2-1-.08**2)
assert qhi==5 and qlo==8028
print(f"massive carrier above higher-mode threshold for all q <= {qhi}; subgap q >= {qlo}")
print("All 30 energy pairs satisfy both analytic bounds; packet timing and spectral cutoff checks passed.")
