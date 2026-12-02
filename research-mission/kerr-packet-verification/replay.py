"""Geometric control and independent-resolution scalar packet run."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"chronos"/"chronos_next_drive"))
from kerr_packet_gate import Kerr, exact_infall, finite_v_band, packet, scatter, steering, winding


def run():
    k=Kerr()
    i=exact_infall(k)
    d=exact_infall(k,144)
    assert abs(i["u_at_CH"]-d["u_at_CH"])<5e-10
    a=steering(k,i,160)
    b=steering(k,i,320)
    assert a["max_unit_residual"]<1e-8 and b["max_orthogonal_residual"]<1e-10
    assert abs(a["max_sampled_acceleration"]-b["max_sampled_acceleration"])/b["max_sampled_acceleration"]<.005
    w=winding(k)
    fv=finite_v_band(k)
    print(f"P±=[{i['P_plus']:.9g},{i['P_minus']:.9g}]; finite-u crossing u={i['u_at_CH']:.12g}; "+
          f"axis Q={i['axis_Q']:.9g} reaches r<0 at finite v.",flush=True)
    print(f"Steered test station at r={b['final_r']}; max sample accel={b['max_sampled_acceleration']:.9g}/M; "+
          f"test courier Δτ_station={w['station_read_minus_send']:.12g} M.",flush=True)
    print(f"Finite-v massive geodesic at r={fv['r']}, θ={fv['theta']}: gφφ={fv['g_phiphi']:.12g}, "+
          f"R bound={fv['R_lower_negative_interval']:.12g}.",flush=True)
    sc=[]
    for spin in (.8,.98,.998):
        kk=Kerr(spin)
        freq=np.array([.002,.035,.08,.12])
        T,B,L,Y=scatter(kk,freq,25.,4500,7)
        Tf,Bf,Lf,Yf=scatter(kk,freq,29.,8200,9)
        T0=(1+kk.S(kk.rp)/kk.S(kk.rm))/2
        BB=(1-kk.S(kk.rp)/kk.S(kk.rm))/2
        err=float(max(np.max(np.abs(T-Tf)),np.max(np.abs(B-Bf))))
        f=float(np.max(np.abs(abs(Tf)**2-abs(Bf)**2-kk.S(kk.rp)/kk.S(kk.rm))))
        assert err<4e-6 and f<1e-7
        assert abs(Tf[0].real-T0)<.002 and abs(Bf[0].real-BB)<.002
        re_im=lambda w:[[float(t.real),float(t.imag)] for t in w]
        sc.append(dict(spin=spin,kappa=float(kk.kappa),freq=freq.tolist(),T=re_im(Tf),B=re_im(Bf),
                       T0=float(T0),B0=float(BB),angular=L.tolist(),equatorial_mode=Y.tolist(),
                       wronskian_abs_defect=f,difference=err))
        print(f"a={spin}: T(0)={T0:.9g}, Wronskian error={f:.4g}, refinement difference={err:.4g}.",flush=True)
    p=packet(k,48,3600,24.)
    q=packet(k,70,6400,28.)
    error=float(max(np.max(np.abs(np.array(p[name])-q[name])) for name in
                    ("log10_transverse_norm","log10_reflected_norm_at_negative_u")))
    assert error<1e-5 and abs(p["T_flux_gain"]-q["T_flux_gain"])<3e-8
    print(f"Compact-frequency packet: Killing flux gain={q['T_flux_gain']:.12g}; "+
          f"log10 transverse norm at 240M={q['log10_transverse_norm'][-1]:.12g}; "+
          f"plain v norm over same interval={q['unweighted'][-1]:.12g}.",flush=True)
    print(f"Same eternal band packet, reflected: log10 transverse norm at u=-240M="
          f"{q['log10_reflected_norm_at_negative_u'][-1]:.12g}.",flush=True)
    print("Only the exact analytic continuation and linear characteristic packet were evaluated.",flush=True)
    return dict(exact_infall=i,steered_station=b,winding=w,finite_v_band=fv,scalar_transfer=sc,
                compact_frequency_packet=q,packet_log_refinement_difference=error,
                status="ideal Kerr geometry and linear spectral input only; physical continuation not verified")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
