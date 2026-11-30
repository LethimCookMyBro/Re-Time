"""Retarded commuting contacts and local pointer cost for the relative flavor code."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np

from lll_window import C, cut_energy_certificate, finite_separation
from shell_front import bisect


def first_half_overlap(T, delay):
    """Fixed sin² pointer gate on [0,T/2]; a compact source is not moved backward."""
    if not (T>0 and delay>=0):
        raise ValueError("need a positive width and causal nonnegative delay")
    if delay>=T/2:
        return 0.
    return (1+math.cos(2*math.pi*delay/T))**2/6


def contact_mean(T, delays, weights):
    """Commuting normalized mode contributions; no claim for rotated apertures."""
    d,w=np.asarray(delays),np.asarray(weights)
    if d.shape!=w.shape or not np.all(np.isfinite(w)&(w>=0)) or sum(w)>1+1e-12:
        raise ValueError("require nonnegative mode overlaps with total at most one")
    return float(sum(x*first_half_overlap(T,float(t)) for x,t in zip(w,d)))


def maximum_contact_gradient(T, delta):
    W=T/2
    x=math.pi*min(delta/W,1/3)
    return math.pi*(1+math.cos(x))*math.sin(x)/(3*W)


def pulse_moments(width, Pmin, modes=16384):
    """Upper current variance and coherent energy-variance/mean ratio on P>=Pmin."""
    if not 0<width<Pmin or modes*width/Pmin<2:
        raise ValueError("need compact gate and resolved high-frequency tail")
    omega=2*math.pi/Pmin*np.arange(1,modes+1)
    k=omega*width/(2*math.pi)
    p=width**2*(.5*np.sinc(k)+.25*(np.sinc(k-1)+np.sinc(k+1)))**2
    v=float(omega@p)/(2*Pmin)
    varE=2*float(omega**3@p)/Pmin
    # |fhat| <= K / omega³ once omega*width >= 4*pi.
    step=2*math.pi/Pmin
    K2=(16*math.pi**2/(3*width**2))**2
    vtail=K2/(2*Pmin*step**5*4*modes**4)
    Etail=2*K2/(Pmin*step**3*2*modes**2)
    # Mean-zero cylinder image kernel on the pulse support, both periods >= Pmin.
    M=math.pi/(12*(Pmin-width)**2)
    return {"reference_v":v,"v_upper":v+vtail+M*(width/2)**2,
            "energy_variance_per_energy_upper":(varE+Etail+16*M)/(C/width)}


def source_pair_variance_ratio(T, guard, Pmin, modes=16384):
    """Variance upper per one pulse energy, for either relative sign, on longer loops."""
    L=2*T+guard
    if not 0<T<L<Pmin or modes*T/Pmin<2:
        raise ValueError("both source pulses must fit without overlap or winding")
    step=2*math.pi/Pmin
    omega=step*np.arange(1,modes+1)
    k=omega*T/(2*math.pi)
    p=T*T*(.5*np.sinc(k)+.25*(np.sinc(k-1)+np.sinc(k+1)))**2
    z=2/Pmin*omega**3*p
    r=2*float(z.sum()+abs(z@np.cos(omega*(T+guard))))
    tail=4*(16*math.pi**2/(3*T*T))**2/(Pmin*step**3*modes**2)
    period_uncertainty=64*math.pi/(12*(Pmin-L)**2)
    return (r+tail+period_uncertainty)/(C/T)


def gaussian_pointer(T, response, vacuum_bound, source_pair_ratio, meter_ratio,
                     cross_fraction, error=.01):
    """Price the two-gate sign product, including both local switching doses."""
    if not (T>0 and response>0 and vacuum_bound>0 and min(source_pair_ratio,meter_ratio)>0
            and 0<=cross_fraction<=1 and 0<error<.5):
        raise ValueError("empty response or invalid local meter")
    z=NormalDist().inv_cdf(1-error/2)
    k=C*z*z/(T*response**2)
    d=(2*C/T)/16
    v_mean=math.sqrt(d/k)
    ae=k*vacuum_bound

    def cost(v):
        S,B=ae+k*v,d/v
        # The two emitted meter profiles are disjoint; their energy Gram matrix is diagonal.
        var=S*source_pair_ratio+2*B*meter_ratio+8*S*B*cross_fraction+4*B*B
        sig=math.sqrt(var)
        return {"imprecision_variance":v,"one_source_pulse_energy_times_ell":S,
                "one_meter_added_field_energy_times_ell":B,"total_field_energy_times_ell":2*(S+B),
                "oscillator_energy_sd_upper":sig,
                "sufficient_cap_times_ell_for_1pct_energy_tail":2*(S+B)+math.sqrt(99)*sig}
    A0=ae*source_pair_ratio+8*k*d*cross_fraction
    A1=k*source_pair_ratio
    A2=2*d*meter_ratio+8*ae*d*cross_fraction
    A3=4*d*d

    def derivative(x):
        v=v_mean*math.exp(x)
        var=A0+A1*v+A2/v+A3/v**2
        return 2*(k*v-d/v)+math.sqrt(99)*(A1*v-A2/v-2*A3/v**2)/(2*math.sqrt(var))
    opt=v_mean*math.exp(bisect(derivative,-20.,20.))
    return {"mean_optimal":cost(v_mean),"sufficient_cap_optimal":cost(opt),
            "ideal_measurement_two_source_only_energy_times_ell":2*ae}


def route_case(T,Pmin,delta,eta,q=65536,d_over_ell=.15,s=1.2,theta=.30,guard=.06):
    if min(delta,guard)<0 or not 0<eta<=1:
        raise ValueError("need physically ordered delays and nontrivial captured amplitude")
    if delta>guard:
        return {"state":"guard_shorter_than_delay_bound"}
    if 2*T+guard+delta>=Pmin:
        return {"state":"two_packet_support_cannot_be_screened_as_first_pass"}
    response=eta*first_half_overlap(T,delta)
    if response==0:
        return {"state":"no_nonzero_worst_case_mean_before_gate_end"}
    b=pulse_moments(T/2,Pmin)
    z=NormalDist().inv_cdf(.995)
    base_k=C*z*z/T
    pair_ratio=source_pair_variance_ratio(T,guard,Pmin)
    cross=min(1.,T*T*maximum_contact_gradient(T,delta)**2/(2*C*C))
    result=gaussian_pointer(T,response,b["v_upper"],pair_ratio,
                            b["energy_variance_per_energy_upper"],cross)
    cap_per_q=2*finite_separation(d_over_ell)[0]*cut_energy_certificate(s,.1)
    cap=q*cap_per_q
    out=result["sufficient_cap_optimal"]
    L=math.sqrt(base_k*2*C/T)
    response_min=(L+math.sqrt(L*L+8*cap*base_k*b["v_upper"]))/(2*cap)
    return {"state":"conditional_1D_contact_budget","delay_bound_over_ell":delta,
            "captured_amplitude_lower":eta,"expected_minimum_gate_response":response,
            "q":q,"cut_cap_times_ell":cap,"receiver_current_moments":b,
            "source_pair_variance_per_single_pulse_energy_upper":pair_ratio,
            "signal_meter_energy_cross_fraction_upper":cross,
            "minimum_response_for_mean_energy_cap_only":response_min,
            "from_choice_to_record_static_cut_over_ell":
                2*s+T+guard+T/2+2*theta*math.cos(s),
            "first_gate_separation_from_recurrence_over_ell":Pmin-(T+guard+T/2),
            "q_min_for_conservative_oscillator_energy_screen":math.ceil(out["sufficient_cap_times_ell_for_1pct_energy_tail"]/cap_per_q),
            "mean_inside_selected_cut_energy_cap":out["total_field_energy_times_ell"]<cap,
            "combined_1pct_energy_screen_certified":out["sufficient_cap_times_ell_for_1pct_energy_tail"]<=cap,
            **result}


def run():
    T,P=.5,math.pi+.15
    return {"scope":"explicit local 1+1 pointer with calibrated shear, passive commuting delays; no 4D apparatus or chronology proof",
            "baseline_inputs":{"T_over_ell":T,"Pmin_over_ell":P,"guard_over_ell":.06,
                               "equal_prior_bit_error_target":.01},
            "timing_and_capture":[route_case(T,P,d,e) for d,e in
                ((0.,1.),(.004043037942586547,1.),(.05,1.),(.05,.70),(.06,.35),(.08,1.))],
            "larger_charge_controls":[route_case(T,P,0.,1.,q=131072),
                                      route_case(T,P,0.,1.,q=262144),
                                      route_case(T,P,.05,.70,q=262144)]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    out=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(out,encoding="utf-8",newline="\n")
    print(out,end="")

