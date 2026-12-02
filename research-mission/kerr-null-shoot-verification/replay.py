"""Replay constraint matching in a closed chiral trial family; no spacetime construction."""
import argparse
import json
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parents[1]/'chronos/chronos_next_drive')]
from inner_cap_gate import InnerCut, first_mass_zero
from kerr_null_shoot import shoot, thin_limit_bounds


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',required=True,type=Path)
    a=p.parse_args()
    cut=InnerCut(.05,(1+first_mass_zero(.05)['fraction'])/2)
    limits=thin_limit_bounds(cut)
    # Separate latitude/radial quadrature refinement and duplicated phase periods.
    refined=[shoot(cut,1e-5,nz=n,nt=nt,nphi=m) for n,nt,m in
             [(160,96,16),(320,192,16),(640,384,24)]]
    scans=[shoot(cut,w,amp,nz=320,nt=192) for w,amp in
           [(.08,.28),(.005,.28),(.0001,.28),(1e-7,.28),(1e-5,.20),(1e-5,.33),(1e-5,.38)]]
    flat=shoot(cut,.01,0.,nz=160,nt=80,winding=1)
    a.output.write_text(json.dumps(dict(spin=cut.spin,fraction=cut.fraction,
         limits=limits,refined=refined,scans=scans,minkowski_control=flat),
         indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    d=refined[-1]
    print(f'Best-resolved trial at ell={d["width"]}: m={d["winding"]}, J={d["spin_torsion"]:.12g} M^2, min theta_L={d["min_theta"]:.12g}.')
    print(f'Full torsion action={d["integral_action"]:.12g}, conservative ceiling={d["coexact_budget"]:.12g}, actual fitted-boost ceiling={d["boost_specific_budget"]:.12g}.')
    print(f'Integral theta_U={d["integrated_theta_U"]:.12g}, target={d["integrated_kerr_theta_U"]:.12g}; axial profile relative error={d["target_phi_relative_error"]:.12g}.')
    print(f'Weighted angular average={d["weighted_angular_average"]:.12g}; floor={d["weighted_target_floor"]:.12g}; weighted balance defect={d["weighted_balance_error"]:.6g}.')
    print(f'Terminal trial outgoing shear=0, exact Kerr outgoing shear rms={d["kerr_outgoing_shear_rms"]:.12g}.')
    print(f'Split cross-focus balance error={d["split_curvature_balance_error"]:.6g}; raw latitude residual={d["raw_curvature_grid_residual"]:.6g}.')
    for x in scans:
        print(f'ell={x["width"]:g}, A={x["amplitude"]:.7g}, m={x["winding"]}, action={x["integral_action"]:.8g}; I/I_thin={x["integral_action"]/x["thin_leading_action"]:.8g}; fitted-boost budget={x["boost_specific_budget"]:.8g}.')
    print(f'Thin theorem: analytic net floor={limits["analytic_net_charge_floor"]:.12g}; net quadrature floor={limits["net_charge_floor"]:.12g}; full axial floor={limits["full_axial_floor"]:.12g}.')


if __name__=='__main__':
    main()
