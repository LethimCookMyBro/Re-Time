"""Replay of actual Kerr cuts and analytic cap diagnostics; no evolution claim."""
import argparse
import json
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parents[1]/'chronos/chronos_next_drive')]
from inner_cap_gate import InnerCut, first_mass_zero
from kerr_packet_gate import Kerr
from kerr_shoulder_gate import (analytic_recut, boost_range_bounds, curvature_gate, equator_span, inner_neck,
                                natural_boost_gate, outgoing_recut, torsion_gate)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    k=Kerr(.05)
    z=first_mass_zero(k.a)['fraction']
    f=(1+z)/2
    rf=f*k.rm
    tests={}
    for j in [.9999,.99985,.999833,.9998]:
        tests[str(j)]={'analytic':analytic_recut(k,rf,j*k.rm),
                       'observed':[outgoing_recut(k,rf,j*k.rm,n,n//2) for n in (64,128,256)]}
    c=InnerCut(k.a,f)
    scans=[]
    for a in [.002,.005,.01,.02,.05,.1,.2,.4]:
        z=first_mass_zero(a)['fraction']
        v=InnerCut(a,(1+z)/2)
        t=torsion_gate(v,192)
        scans.append(dict(spin=a,T=t['action'],T_scaled=t['action']*a**3,
                          norm_slope=t['norm_slope_lower'],norm_slope_scaled=t['norm_slope_lower']*a**4.5,
                          curvature=curvature_gate(v,192)['kerr_functional']))
    p=dict(spin=k.a,anchor_fraction=f,anchor=outgoing_recut(k,rf,rf,256),
           actual_past_sections=tests,equatorial_span_to_999833=equator_span(k,.999833*k.rm,rf),
           weighted_cross_focusing=curvature_gate(c,192),coexact_torsion=torsion_gate(c,192),
           natural_constant_boost=natural_boost_gate(c,192),
           boost_range_brackets={str(R):boost_range_bounds(c,R) for R in [1.,1.34,1.36,2.]},frozen_Killing_neck_at_dv_01=inner_neck(k,.01),
           slow_spin=scans)
    args.output.write_text(json.dumps(p,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    print(f'Anchor: r/r_-={f:.12f}, m_H={p["anchor"]["mass"]:.12g} M.')
    for j,d in tests.items():
        print(f'r/r_-={j}: graph m_H={d["observed"][-1]["mass"]:.12g} M; analytic alpha >= {d["analytic"]["lower_alpha"]:.12g}; excluded by certificate={d["analytic"]["excluded"]}.')
    q=p['weighted_cross_focusing']; t=p['coexact_torsion']; b=p['natural_constant_boost']; n=p['frozen_Killing_neck_at_dv_01']
    print(f'Kerr weighted Q={q["kerr_functional"]:.12g}; min. affine average={q["minimum_average"]:.12g}; required difference={q["minimum_reshaping"]:.12g}.')
    print(f'Coexact endpoint action {t["action"]:.12g}, affine budget {t["affine_budget"]:.12g}, necessary norm slope {t["norm_slope_lower"]:.12g}.')
    print(f'BL natural constant boost: b s_f >= {b["affine_lower"]:.12g} M and b s_f <= {b["affine_upper"]:.12g} M.')
    print(f'Clipped angular boost range bracket: threshold in (1.34,1.36), Riemann ratios {p["boost_range_brackets"]["1.34"]} and {p["boost_range_brackets"]["1.36"]}.')
    print(f'Frozen inner horizon: kappa={n["kappa"]:.12g}/M, mismatch factor at delta_v=.01M: {n["gain"]:.12g}.')
    print(f'Slow spin j=.002: j^3 T={scans[0]["T_scaled"]:.12g} toward 2pi^2.')


if __name__=='__main__':
    main()
