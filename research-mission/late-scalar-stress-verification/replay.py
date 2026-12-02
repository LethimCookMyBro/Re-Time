"""Numerical replay of the continuum scalar controls and the exact Brill echo."""
import argparse
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from compact_work import compact_recoil, compact_work
from compact_horizon_station import horizons, log_fluid_null, one_wrap_limit, radial_echo
from late_scalar_stress import center_compact, diagonal_trace, first_order_bias


def run():
    radii=(0.,.35)
    orders=((17,12,17,16),(26,16,23,23),(36,22,32,28))
    jets=[{"orders":n,"W2_trace_W2tt":[diagonal_trace(2.,r,n) for r in radii]} for n in orders]
    trace,outer=jets[-1]["W2_trace_W2tt"][0][1],jets[-1]["W2_trace_W2tt"][1][1]
    center=center_compact(2.,132)
    att=center_compact(2.,132,mixed_time=True)
    rho=att-trace/2
    assert abs(center-jets[-1]["W2_trace_W2tt"][0][0])<1e-10
    assert abs(trace-3.2867630e-5)<2e-9 and abs(outer-3.8662e-5)<1e-9
    naive,proper=first_order_bias(2.,.35,66)
    assert naive<-.001 and abs(proper)<1e-11
    print("Late scalar: W1 improper/proper",naive,proper,"; canonical traces",trace,outer,flush=True)

    pair=[(cut,compact_work(cut).tolist()) for cut in (32,64,128)]
    print("Compact rates (lambda^2, lambda^2/L):",pair,flush=True)
    recoil=[(nu,nr,mu,float(compact_recoil(nu,nr,mu))) for nu,nr,mu in ((12,32,1.),(20,72,1.),(20,72,2.))]
    print("Retarded pump loss:",recoil,flush=True)
    energy=pair[-1][1][1]
    assert abs(recoil[-2][-1]/energy-1.)<1.e-6 and abs(recoil[-2][-1]-recoil[-1][-1])<1e-9

    m,n,q,rs,rm=0.,1.,.6,1.2,2.
    lo,hi=horizons(m,n,q)
    delay,lapse,offset=radial_echo(m,n,q,rs,rm)
    period=8*pi*n
    quad_delay=2*quad(lambda r:(r*r+n*n)/((r-lo)*(r-hi)),rs,rm,epsabs=1e-13,epsrel=1e-13)[0]
    lim=one_wrap_limit(m,n,q,rs)
    assert abs(quad_delay-delay)<2e-12 and 0<delay<period and offset<0
    assert abs(radial_echo(m,n,q,rs,lim)[2])<3e-14
    print(f"Brill test echo: delay {delay:.12g}, station offset {offset:.12g}, one-wrap limit {lim:.12g}.",flush=True)
    return {"scope":"Born coefficients on fixed flat background; exact electrovac geometry with test station only",
        "late_scalar":{"t_over_L":2.,"radii_over_L":radii,"regulator_coincidence_first_then_split_first":[naive,proper],
            "independent_diagonal":jets,"center":{"compact_W2":center,"mixed_Att":att,"rho":rho,"p":(rho+trace)/3.},
            "ricci_scalar_over_G_lambda_squared":[-8*pi*trace,-8*pi*outer],"weyl_sign_resolved":False,
            "pair_probability_energy_coefficients":pair,"recoil_loss_coefficients":recoil},
        "brill":{"parameters_m_n_q_rs_rm":[m,n,q,rs,rm],"horizons":[lo,hi],"period":period,
            "arrival_lift_trip":delay,"independent_quad":quad_delay,"station_lapse":lapse,
            "clock_lead":offset,"clock_event_t_R_S":[0.,period-delay],
            "critical_mirror_one_wrap":lim,"log_Tkk_unit_enthalpy_and_frequency":
            [[chi,log_fluid_null(1.,chi)] for chi in (0.,1.,5.,20.,500.)],
            "finite_positive_enthalpy_core_crossing_compatible_with_compact_NCC_horizon":False,
            "controlled_earlier_bit_observed":False}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8",newline="\n")
