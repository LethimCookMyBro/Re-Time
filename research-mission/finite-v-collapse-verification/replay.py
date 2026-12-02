"""Deterministic reconstruction of the finite-v verification evidence."""
import argparse
import json
from math import exp
from pathlib import Path
import sys

import numpy as np

root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'chronos/chronos_next_drive')]

from kerr_packet_gate import Kerr, scatter
from kerr_retarded_gate import corner_sphere, kerr_run, optical_advance
from collapse_shell_gate import Shell, collar_wave, shell_cutoff, shell_geometry


def main():
    a=(.05,.1,.8,.98,.998)
    table=[]
    for s in a:
        baseline=kerr_run(s)
        refined=kerr_run(s,36,9600,28.)
        alt=optical_advance(Kerr(s),512)
        table.append(dict(baseline=baseline,refined=refined,
                          maximum_coordinate_advance_gauss512=alt,
                          log_gain_difference=abs(refined['log_gain']-baseline['log_gain'])))
        print(f"a={s}: kappa={refined['kappa']:.10g}, max coordinate decrease={alt:.10g} M, "
              f"Laplace radial gain={exp(refined['log_gain']):.10g}, "
              f"equator log10 |C|={refined['log10_abs_late_chi_coefficient']:.10g}.")
    corners=[]
    for a0 in (.1,.05,.025,.01):
        k=Kerr(a0)
        inner=corner_sphere(k,.9*k.rm)
        outside=corner_sphere(k,1.1*k.rm)
        corners.append(dict(a=a0,inner=inner,trapped=outside,fixed_radius=corner_sphere(k,.2)))
        print(f"a={a0}, R=.9r_-: unit-area equatorial K={inner['normalized_equatorial_curvature']:.10g}; "
              f"a^4 K_unit={a0**4*inner['normalized_equatorial_curvature']:.8g}.")
    k=Kerr(.8)
    w=np.array([.035,.055,.08,.12])
    T,B,_,_=scatter(k,w,28,7200)
    nb=abs(w*B*(exp(-k.kappa*1.25)-np.exp(1j*1.25*w)))
    wr=max(abs(k.S(k.rm)*(abs(T)**2-abs(B)**2)-k.S(k.rp)))
    print(f"Nonzero oscillatory reflected ground-mode factor after notch: min {min(nb):.12g}; Wronskian error {wr:.3g}.")
    shell=Shell()
    geo=shell_geometry(shell)
    print(f"Shell crosses r_- at v={geo['v_shell_cross']:.12g}; observer at v={geo['v_cross']:.12g}; "
          f"certified gap above shell causal reach={geo['right_of_shell_future_lower']:.12g} M.")
    thresholds=[shell_cutoff(shell,r) for r in (.399,.3985,.3982)]
    print("Threshold launch v for shell influence: "+", ".join(
        f"r={row['r_target']:.4f}: {row['drive_v_threshold']:.12g}" for row in thresholds)+".")
    waves=[]
    for n,t in ((300,80),(600,160),(1200,320),(2400,640)):
        a=collar_wave(shell,geo,n,t)
        waves.append(dict(intervals=n,**a))
        print(f"Shell {n}x{t}: Phi at local inner root={a['at_inner']:.12g}; "
              f"T(U,U)={a['at_inner_proper_density']:.12g}; proper exposure={a['proper_exposure']:.12g}.")
    blank=collar_wave(shell,geo,300,80,0.)
    print(f"No-drive proper exposure={blank['proper_exposure']:.12g}. No physical detector or metric response modeled.")
    return dict(kerr=table,kerr_corner=corners,oscillatory_reflection=dict(a=k.a,omega=w.tolist(),abs_B=abs(B).tolist(),
                abs_notched_multiplier_without_base_fft=nb.tolist(),wronskian_error=float(wr)),
                shell=dict(geometry=geo,thresholds=thresholds,driven_refinement=waves,blank=blank,
                           signed_control=collar_wave(shell,geo,300,80,-.1)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(main(),indent=2,allow_nan=False)+'\n',encoding='utf-8')
