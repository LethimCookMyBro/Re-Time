"""Replay the mass sign, signed inverse, and optical budgets for the Kerr cap."""
import argparse
import json
from math import asinh, pi, sqrt
from pathlib import Path
import sys

import numpy as np

root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'chronos/chronos_next_drive')]
from inner_cap_gate import (InnerCut, affine_cut_gate, cap_gates, closed_family_boost_limit, closed_family_mode_floor,
                            constant_frame_affine_zero, first_mass_zero, hawking_mass,
                            prescribed_round_inverse_ratio, reset_belt_test, signed_inverse)


def main():
    cut=InnerCut()
    gates=cap_gates(cut,256)
    rows=[]
    for a in (.4,.2,.1,.05,.02,.01,.005,.002):
        c=InnerCut(a)
        m=hawking_mass(c,256)
        coarse=hawking_mass(c,128)
        root=first_mass_zero(a,192)
        rows.append(dict(spin=a,mass=m,asymptotic_mass_scaled=m*a*a,quadrature_delta=abs(m-coarse),root=root))
        print(f"a={a:g}: m_H(.9r_-)={m:.12g} M; r_- - r_zero={root['radial_gap']:.12g} M; "
              f"gap/a^5={root['radial_gap_scaled']:.12g}; refinement |delta m|={abs(m-coarse):.5g}.")
    d=sqrt(.1/.9)
    c=.5*(1+sqrt(.9)*asinh(d)/d)
    coeff=pi*.1*sqrt(c)/(8*.9**2.5)
    f0=rows[3]['root']['fraction']
    shoulder=InnerCut(.05,(1+f0)/2)
    affine_zero=constant_frame_affine_zero(.05)
    print(f"m_H-positive half-shoulder: r_f/r_-={shoulder.fraction:.12g}, m_H={hawking_mass(shoulder):.12g} M, "
          f"equator slope p_f={shoulder.slope(0):.12g}.")
    shoulder_result=dict(fraction=shoulder.fraction,horizon_distance=shoulder.rm*(1-shoulder.fraction),
                         hawking_mass=hawking_mass(shoulder),equatorial_outgoing_slope=shoulder.slope(0),
                         constant_frame_affine_lengths=affine_cut_gate(shoulder),
                         prescribed_round_inverse_demand_over_capacity=prescribed_round_inverse_ratio(shoulder))
    lengths=gates['constant_frame_affine_lengths']
    print(f"Cross-focusing affine interval at .9r_-: bL >= {lengths['length_lower_times_boost']:.12g} M "
          f"but bL <= {lengths['length_upper_times_boost']:.12g} M; "
          f"constant-frame affine threshold gap={affine_zero['radial_gap']:.12g} M.")
    print(f"Half-shoulder prescribed inverse demand/capacity at equator={prescribed_round_inverse_ratio(shoulder):.12g}.")
    z=np.unique(np.r_[np.linspace(-1,1,257),-.11566,.11566])
    q=signed_inverse(cut,z,256)
    coarse=signed_inverse(cut,z,96)
    residual=max(abs(q['reduced_residual']))
    f=q['F']
    print(f"Signed axial inverse: F(0)={f[z==0][0]:.12g}, min F={min(f):.12g}, F(1)={f[-1]:.12g}, "
          f"max reduced residual={residual:.4g}; dual={gates['standard_temporal_sign']['weighted_target']:.12g}.")
    t=gates['reset_transport']
    b=closed_family_boost_limit(cut)
    mode=closed_family_mode_floor(cut)
    print(f"Belt x=.1: exact axial target {t['target_belt']:.12g} vs closed-family budget "
          f"{t['upper_any_closed_reference_sequence']:.12g}; round budget {t['upper_round_only']:.12g}.")
    print(f"Necessary constant relative boost b <= {b:.12g} from x=.6; "
          f"mode ceiling must be >= {mode:.12g} from x=.0276 if b=1.")
    print(f"Vacuum luminosity B*F >= {gates['cross_focusing_BF_lower']:.12g}; "
          f"flat collar R_i/R_f <= {gates['flat_collar_radius_ratio_upper']:.12g} in the fixed relative frame.")
    return dict(target=gates,spin_scan=rows,positive_mass_shoulder=shoulder_result,constant_frame_affine_zero=affine_zero,
                asymptotic_constants=dict(negative_mass_coefficient=coeff,radial_gap_coefficient=2/pi),
                axial_inverse=dict(area_labels=z.tolist(),**{k:v.tolist() for k,v in q.items()},
                                   max_delta_vs_coarse=float(max(abs(f-coarse['F'])))),
                controls=dict(constant_relative_boost_limit=b,azimuthal_mode_floor=mode,
                              x_point_6=reset_belt_test(cut,.6,160),
                              x_point_0276=reset_belt_test(cut,.0276,160)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(main(),indent=2,allow_nan=False)+'\n',encoding='utf-8')
