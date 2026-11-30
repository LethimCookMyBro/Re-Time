"""First-pass flavor-current readout with the corresponding mean JT area response."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np

from fermion_forcing import quadrature
from frozen_endpoint import line_lengths
from shell_front import bisect


C = math.pi**2/2  # integral of (d sin^2(pi*x)/dx)^2 on x in [0,1]


def meter(T, period, fraction, jmax=8, modes=16384, error=.01, period_floor=None):
    """Sufficient amplitude for a finite-support homodyne current, with a tail bound."""
    if not (0<fraction<=1 and 0<T<period and jmax>=1 and modes>=1 and 0<error<.5):
        raise ValueError("need a first-pass sample and nontrivial BER")
    W = fraction*T
    j = np.arange(1,jmax+1,dtype=float)
    omega = 2*math.pi/period*np.arange(1,modes+1)
    k = (omega*W)[:,None]
    d1,d2 = k-math.pi*j,k+math.pi*j
    fhat = W/(2j)*(np.exp(-.5j*d1)*np.sinc(d1/(2*math.pi))
                   -np.exp(-.5j*d2)*np.sinc(d2/(2*math.pi)))
    normalized = fhat*np.sqrt(omega/(2*period))[:,None]
    V = (normalized.conj().T@normalized).real
    if (modes+1)*W/period<jmax:
        raise ValueError("raise Fourier cutoff for the certified covariance tail")
    tail = 2*period**2*float(j@j)/(9*math.pi*W**2*modes**2)
    if period_floor is not None and not W<period_floor<=period:
        raise ValueError("loop periods must exceed the receiver gate")
    # Image-kernel bound, uniform for any mixture of independent longer loops.
    mismatch = 0. if period_floor is None else math.pi*W**2/(24*(period_floor-W)**2)
    # Direct integral of g_j f'; sinc uses sin(pi x)/(pi x).
    b = math.pi*fraction/2*(np.sinc(j-2*fraction)-np.sinc(j+2*fraction))
    weight = np.linalg.solve(V+(tail+mismatch)*np.eye(jmax),b)
    z = NormalDist().inv_cdf(1-error)
    return {"read_fraction":fraction,"Fourier_modes":modes,"basis_size":jmax,
            "energy_times_T_sufficient":C*z*z/float(b@weight),
            "energy_times_T_optimistic_cutoff":C*z*z/float(b@np.linalg.solve(V,b)),
            "covariance_tail_trace_upper":tail,"period_mismatch_covariance_upper":mismatch,
            "meter_weights":weight.tolist()}


def causal_profile(t,delay,period,T):
    """Derivative of a compact sin² source, translated only through retarded images."""
    if not (0<delay<period and 0<T<period):
        raise ValueError("need an oriented first path and a compact launched pulse")
    if t<delay:
        return 0.
    u = (t-delay)%period
    return math.pi/T*math.sin(2*math.pi*u/T) if u<T else 0.


def spectrum(T, period, E, q, modes=16384):
    """Discrete neutral oscillator energy, not a 4D transmission calculation."""
    n = np.arange(1,modes+1)
    omega = 2*math.pi*n/period
    y = omega*T/(2*math.pi)
    fhat_sq = T*T*(.5*np.sinc(y)+.25*(np.sinc(y-1)+np.sinc(y+1)))**2
    occupations = 2*(E*T/C)*omega*fhat_sq/period
    variance = float(np.dot(omega**2,occupations))
    if modes*T/period<2:
        raise ValueError("raise cutoff for stress energy spectral bounds")
    # |fhat| <= 16*pi^2/(3*T^2*omega^3) in the omitted band.
    prefactor = 2*(E*T/C)/period*(16*math.pi**2/(3*T*T))**2
    step = 2*math.pi/period
    variance_tail = prefactor/step**3/(2*modes**2)
    energy_tail = prefactor/step**4/(3*modes**3)
    gap = math.sqrt(q+1)
    above = float(np.dot(omega[omega>gap],occupations[omega>gap]))
    # Energy noise is 4 A^2 Var[J(f')]; ||f'||_1=2 for the compact source.
    variance_period_envelope = 16*(E*T/C)*math.pi/(12*(period-T)**2)
    return {"mean_occupation":float(sum(occupations)),"resolved_energy":float(omega@occupations),
            "spectral_energy_tail_upper":energy_tail,
            "energy_sd_upper":math.sqrt(variance+variance_tail),
            "energy_sd_upper_all_independent_periods_at_least_reference":
                math.sqrt(variance+variance_tail+variance_period_envelope),
            "center_gap_times_ell":gap,"energy_fraction_above_center_gap_upper":(above+energy_tail)/E}


def integrals(u,T):
    """Normalized chiral stress primitive and sine/cosine moments, retarded."""
    x = min(max(u,0.),T)
    k = 4*math.pi/T
    def I(freq):
        return x*np.exp(-.5j*freq*x)*np.sinc(freq*x/(2*math.pi))
    M = np.exp(1j*u)*(I(1)-.5*(I(1-k)+I(1+k)))/T
    return x/T-math.sin(k*x)/(k*T)-M.real, M.imag, M.real


def H(s):
    return 1+s*math.tan(s)


def Hp(s):
    return math.tan(s)+s/math.cos(s)**2


def cut_energy_certificate(s,delta):
    """Sufficient E*ell/C0 for two continuous, timelike fixed-area cuts."""
    if not 0<s-delta<s+delta<math.pi/2:
        raise ValueError("cut bracket must stay in the open throat")
    m,t = Hp(s-delta),math.tan(s+delta)
    return 2/math.pi*min(m*delta/(2*t+1),m/(2*(t+1)+2*(1+t*t)))


def cut(u,T,load,s,side,delta=.1):
    """Global spatial coordinate and local clock rate ds_loc/(r_e du)."""
    if side not in (-1,1) or not 0<=load<cut_energy_certificate(s,delta):
        raise ValueError("outside sufficient timelike-cut certificate; global fate unknown")
    a,b,c = integrals(u,T)
    k = math.pi*load/2
    x0 = side*s
    if u<=0 or k==0:
        return x0,1/math.cos(s)
    def level(x):
        return H(x)+k*(math.tan(x)*a-b)-H(s)
    x = bisect(level,x0-delta,x0+delta)
    dx = k*(c-math.tan(x)*b)/(Hp(x)+k*a/math.cos(x)**2)
    return x,math.sqrt(1+2*dx)/math.cos(x)


def clock(u,T,load,s,side,n=40):
    """Proper elapsed clock since the causal front, in units r_e."""
    if u<=0:
        return u/math.cos(s)
    nodes,weights = quadrature(n)
    ends = [(0.,min(u,T))]
    if u>T:
        ends.append((T,u))
    return sum((hi-lo)/2*sum(w*cut(lo+(hi-lo)*(x+1)/2,T,load,s,side)[1]
                            for x,w in zip(nodes,weights)) for lo,hi in ends)


def upper_probability(cap,energy,sd):
    if cap<=energy:
        return 1.
    return sd**2/(sd**2+(cap-energy)**2)


def finite_separation(d_over_ell,n=96):
    """MMP (5.44) at stationarity, yielding C0/N and |E_bind|*ell/N."""
    if d_over_ell<0:
        raise ValueError("negative mouth separation")
    x,w=quadrature(n)
    f=line_lengths(x+1,n)
    v=1/(1+d_over_ell*f/math.pi)
    C0=(float(w@(v*v))/2-.25)/12
    bind=float(w@v)/12-1/24-C0
    if min(C0,bind)<=0:
        raise ValueError("outside this stationary, bound branch")
    return C0,bind


def run():
    d_over_ell=.15
    T,P,s,g = .5,math.pi+d_over_ell,1.2,.1
    C0_over_N,binding_over_N=finite_separation(d_over_ell)
    fine_C0,fine_binding=finite_separation(d_over_ell,192)
    cert = cut_energy_certificate(s,.1)
    rows = [meter(T,P,d) for d in (.125,.25,.5,.75,1.)]
    selected = meter(T,P,.5,period_floor=P)
    E = selected["energy_times_T_sufficient"]/T
    scenarios=[]
    for q in (512,4096,8192,32768,65536):
        N=2*q
        E_bind=N*binding_over_N
        C0=N*C0_over_N
        re=math.sqrt(math.pi)*q/g
        ell=re**3/C0
        spec=spectrum(T,P,E,q)
        sd=spec["energy_sd_upper_all_independent_periods_at_least_reference"]
        scenarios.append({"magnetic_integer":q,"exact_degenerate_dirac_species":2,
                          "r_e_over_lP":re,"ell_over_lP":ell,"r_e_over_d":re/(d_over_ell*ell),
                          "orbital_adiabatic_proxy_Omega_ell":2*math.sqrt(re/ell)/(d_over_ell**1.5),
                          "binding_times_ell":E_bind,"C0":C0,"mean_load_E_ell_over_C0":E/C0,
                          "short_separation_mean_load_E_ell_over_C0":16*E/N,
                          "collective_singlet_center_gap_times_ell":g*math.sqrt(N)/(2*math.pi),
                          "selected_mode_spectrum":spec,
                          "energy_cantelli_upper_above_binding":upper_probability(E_bind,E,sd),
                          "energy_cantelli_upper_above_mean_JT_cut_certificate":
                              upper_probability(cert*C0,E,sd)})
    work = scenarios[-1]
    b=work["mean_load_E_ell_over_C0"]
    cap_radius_ratio = math.sqrt(1+(4/math.pi)*work["C0"]*H(s)/work["r_e_over_lP"]**2)
    gate=selected["read_fraction"]*T
    # A concrete causal great-circle collection route on the fixed-area receiver surface.
    right_gate=clock(gate,T,b,s,1)
    high=math.pi
    end = bisect(lambda u:clock(u,T,b,s,1)-right_gate-math.pi*cap_radius_ratio,gate,high)
    left_code=clock(T,T,b,s,-1)
    xr,_=cut(gate,T,b,s,1)
    xl,_=cut(gate,T,b,s,-1)
    xr_end,_=cut(end,T,b,s,1)
    initial_broadcast=math.pi*cap_radius_ratio*math.cos(s)
    return {"scope":"ideal retarded first-pass neutral flavor mode; Gaussian current meter; spherical mean JT. No 4D capture, source support or chronology solution.",
            "inputs":{"T_over_ell":T,"reference_circumference_over_ell":P,"d_over_ell":d_over_ell,
                      "sigma_cut":s,"g":g,"target_equal_prior_BER":.01},
            "static_finite_separation":{"C0_over_mode_count":C0_over_N,"binding_times_ell_over_mode_count":binding_over_N,
                                        "max_96_192_difference":max(abs(C0_over_N-fine_C0),abs(binding_over_N-fine_binding))},
            "receiver_sweep":rows,"selected_with_loop_period_envelope":selected,
            "selected_energy_times_ell":E,"sufficient_timelike_cut_load":cert,
            "charge_sweep":scenarios,
            "fixed_cut_mean_JT_example_q65536":{"front_common_time_from_emit_over_ell":2*s,
                "global_same_label_delay_at_deadline_over_ell":xr-xl-2*s,
                "receiver_proper_gate_after_front_over_r_e":right_gate,
                "receiver_static_proper_gate_over_r_e":gate/math.cos(s),
                "sender_proper_pulse_duration_over_r_e":left_code,
                "illustrative_great_circle_collection_proper_over_r_e":math.pi*cap_radius_ratio,
                "illustrative_sender_broadcast_global_over_ell":initial_broadcast,
                "from_bit_choice_to_collected_record_global_over_ell":end+xr_end+s+initial_broadcast,
                "collected_record_u_over_ell":end,
                "receiver_gate_refinement_40_to_80":abs(right_gate-clock(gate,T,b,s,1,80))}}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    out=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(out,encoding="utf-8",newline="\n")
    print(out,end="")

