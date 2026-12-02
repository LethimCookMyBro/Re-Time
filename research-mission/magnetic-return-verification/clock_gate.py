"""Conditional clock-offset test using the exterior's dynamically computed Euclidean return."""
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from magnetic_return import passive_length_floor


def ideal_required_shift(y,a):
    if y<=0 or a<0:raise ValueError("positive T/D and nonnegative d0/D required")
    need=1/y**2+3*a/y**3
    def ideal(v):return 2*((y+1-v)**-2+(y+1+v)**-2)
    if ideal(0)>=need:return 0.
    lo,hi=0.,y+1
    for _ in range(52):
        mid=(lo+hi)/2
        if ideal(mid)<need:lo=mid
        else:hi=mid
    return (lo+hi)/2


def shifts(row):
    T=row["T_over_d"];D=math.tanh(2.)
    k=np.array(row["k"]);v=np.array(row["transmission"])
    x,w=np.polynomial.legendre.leggauss(len(k))
    kmax=2*k[-1]/(1+x[-1]); weights=w*kmax/2
    assert np.max(abs(k-(1+x)*kmax/2))<1e-12
    assert np.all(v>0) and np.all(v<=np.exp(-k*D)+1e-10)
    out=[];idle=None
    for delta in (0.,.5,1.,2.,4.):
        def ch(L):
            t=v*np.exp(-k*L)
            return float(weights@(k*t/(1+t))/math.pi)
        i0,i1=ch(T-delta),ch(T+delta)
        if delta: assert i0>i1
        else:
            assert i0==i1
            idle=i0+i1
        assert 2*min(i0,i1)<=idle+1e-13
        # Units d=1, one Dirac channel. Exterior high-k passivity bounds omitted integral.
        l=T+D-delta
        tail=math.exp(-kmax*l)*(1+kmax*l)/(math.pi*l*l)
        out.append(dict(delta_over_d=delta,chiral_force_plus=i0,chiral_force_minus=i1,
                         net_local_optical_flux=i1-i0,
                         flux_relative_to_total_winding=(i1-i0)/(i0+i1),
                         uncompensated_winding_over_untwisted=(i0+i1)/idle,
                         max_nec_compensated_support_over_untwisted=2*min(i0,i1)/idle,
                         upper_tail_per_chirality=tail))
    return out


if __name__=='__main__':
    root=Path(__file__).resolve().parent
    j=json.loads((root/'exterior-results.json').read_bytes())
    data=dict(
        definition="Hypothetical clock offset Δ in fixed mirror-exterior AP chiral winding seam; not a calibrated mouth drive. The conformal anomaly is reflection even, and the numbers report only winding flux.",
        holdouts=[dict(y=y,d0_over_D=a,min_delta_over_D_ideal=ideal_required_shift(y,a))
                  for y in (.8,1.,1.4,2.) for a in (.1,1.)],
        necessary_T_over_D_with_NEC_compensator_at_fixed_leading_geometry=[
            dict(delta_over_D=v,d0_over_D=a,lower=(1+v)*passive_length_floor(a/(1+v)))
            for a in (.1,1.) for v in (0.,.5,1.,2.)],
        measured_exterior=[dict(m=r['m'],q=r['q'],rows=shifts(r)) for r in j["conditional_force_trials"][1::2]])
    p=root/'clock-results.json';p.write_bytes((json.dumps(data,indent=2,allow_nan=False)+'\n').encode())
    assert abs(data["measured_exterior"][1]["rows"][0]["net_local_optical_flux"])<1e-18
    for d in data['measured_exterior']:print(d['m'],d['rows'][3]['flux_relative_to_total_winding'])
