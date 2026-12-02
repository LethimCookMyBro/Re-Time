"""Replay the Kerr incoming-sheet, null-charge and endpoint controls."""
import argparse
import json
from pathlib import Path
import sys

root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'chronos/chronos_next_drive')]
from incoming_kerr_gate import chiral_control, corner_run, komar_cap_fraction
from kerr_packet_gate import Kerr


def main():
    result=[]
    for a in (.02,.05,.8,.99,.999):
        k=Kerr(a)
        d=corner_run(k,steps=440,n=96)
        e=corner_run(k,steps=880,n=128)
        h=e['cuts'][6]; o=e['cuts'][-1]
        j=max(abs(t['angular_momentum']-a) for t in e['cuts'])
        ray=max(t['raychaudhuri_error'] for t in e['cuts'])
        refinement=abs(o['v_spread']-d['cuts'][-1]['v_spread'])
        b=e['outer_budget']
        print(f"a={a:g}: r_+ axial area ratio={h['axial_jacobi_area_ratio']:.12g}; "
              f"v spread at r=3={o['v_spread']:.12g}; diameter/R_A <= "
              f"{e['below_root_tilted_cut']['normalized_diameter_upper']:.12g}; "
              f"max |J-a|={j:.4g}; normalized Raychaudhuri error={ray:.4g}; refinement delta v={refinement:.4g}.")
        print(f"  Reject compressed half affine length at {b['rejected_half_lengths']}/{b['labels']} sampled labels.")
        result.append(dict(coarse=d,refined=e,delta_outer_v=refinement,
                           max_komar_abs_error=j,max_raychaudhuri_scaled_residual=ray))
    d=result[2]['refined']
    print("a=.8 at each decade below r_-: outgoing v="+", ".join(
        f"{p['outgoing_v']:.12g}" for p in d['outgoing_below_root'])+
        f"; ingoing horizon v={d['cuts'][4]['v_spread']:.12g}.")
    lo,hi=.14,.16
    for _ in range(27):
        m=(lo+hi)/2
        out=chiral_control(m,-1,steps=320,n=64)
        lo,hi=(m,hi) if out['charge_over_8pi']<.05 else (lo,m)
    m=(lo+hi)/2
    d=chiral_control(m,-1,steps=960,n=128)
    reverse=chiral_control(m,1,steps=960,n=128)
    blank=chiral_control(0.,1,steps=320,n=64)
    standing=chiral_control(m,0,steps=960,n=128)
    k=Kerr(.05)
    cap=komar_cap_fraction(k,.9*k.rm,3.)
    print(f"Chiral free sheet: epsilon={m:.12g}; C/(8pi)={d['charge_over_8pi']:.12g}; "
          f"reversed={reverse['charge_over_8pi']:.12g}; standing={standing['charge_over_8pi']:.12g}; "
          f"uniform affine radius lower={d['uniform_analytic_radius_lower']:.12g}.")
    print(f"Polar cap Komar fraction of exact exterior target at a=.05: {cap:.12g}; chiral seed cap torsion is zero.")
    print("Innermost sign-changing Komar density fractions: "+", ".join(
        f"a={p['refined']['spin']:g}: {p['refined']['target_polar_reversal']['negative_cap_fraction']:.12g}"
        for p in result)+".")
    return dict(kerr=result,chiral=dict(witness=d,reversed=reverse,standing=standing,blank=blank,
                exact_outer_target_polar_caps_komar_fraction=cap))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(main(),indent=2,allow_nan=False)+'\n',encoding='utf-8')
