"""Replay finite-width Kerr WKB action tests; no spacetime evolution claim."""
import argparse
import json
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parents[1]/'chronos/chronos_next_drive')]
from inner_cap_gate import InnerCut, first_mass_zero
from kerr_distributed_gate import candidates, evolve


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    arg=parser.parse_args()
    def half(a):return InnerCut(a,(1+first_mass_zero(a)['fraction'])/2)
    q=half(.05)
    bounds=candidates(q)
    trial=[evolve(q,nz=n,nt=n) for n in (192,384,768)]
    scan=[dict(spin=a,**candidates(half(a))) for a in (.02,.05,.1,.2,.4)]
    changed=[evolve(q,shape=h,shift=b,amplitude=a,nz=320,nt=320) for h,b,a in
             ((.65,0.,.19),(.92,.28,.22),(.38,-.28,.24))]
    arg.output.write_text(json.dumps(dict(spin=q.spin,fraction=q.fraction,
        bounds=bounds,moving_base_trial=trial,selected_shape_comparators=changed,spin_scan=scan),
        indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    print(f'Weighted net J floor {bounds["weighted_analytic_net_floor"]:.12g}; analytic Hawking-based ceiling {bounds["analytic_budget_upper"]:.12g}.')
    print(f'Equatorial belt floor {bounds["analytic_belt_floor"]:.12g}, including maximal meridional axial transfer.')
    print(f'Exact conformally axial last 0.00011: floor {bounds["exact_axisym_tail_analytic_floor"]:.12g}; no WKB assumption.')
    d=trial[-1]
    print(f'Distributed h,b moving-base trial: J={d["spin"]:.12g}, min theta_L={d["minimum_theta"]:.12g}; mean action {d["mean_action"]:.12g}, oscillatory action {d["oscillatory_action"]:.12g}, fitted budget {d["fitted_budget"]:.12g}.')
    print(f'Actual Kerr target integral theta_U={d["target_expansion"]:.12g}; trial integral {d["mean_expansion"]:.12g}; weighted deficit {d["weighted_residual"]:.12g}.')
    for x in scan:
        print(f'a={x["spin"]:g}: net floor={x["weighted_analytic_net_floor"]:.9g}, belt floor={x["analytic_belt_floor"]:.9g}, ceiling={x["analytic_budget_upper"]:.9g}.')


if __name__=='__main__':
    main()
