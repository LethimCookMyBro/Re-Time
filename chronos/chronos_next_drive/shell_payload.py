"""Finite positive payload at an ordinary fixed-Q RN null junction."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fermion_forcing import rn_span
from retarded_receiver import bump
from shell_front import lapse


def cross(m, q, r, energy, incoming):
    """Transparent DTR cell; return behind-after mass and outgoing energy."""
    P = r*lapse(m,q,r)
    P_next = P-2*incoming
    if not (r>abs(q) and energy>=0 and P>0 and P_next>0):
        raise ValueError("crossing leaves the ordinary untrapped exterior")
    e_next = energy*P_next/P
    return m+incoming-e_next, e_next


def decoder_bound(error, received_geo_energy, station_lapse, antipodal=False):
    """Minimum proper duration / (G*hbar), under an ideal coherent mean-energy cap."""
    if not (0<error<.5 and received_geo_energy>0 and 0<station_lapse):
        raise ValueError("need a nontrivial error threshold, positive cap and timelike station")
    N = -math.log(4*error*(1-error))
    return math.pi*N*math.sqrt(station_lapse)/((4 if antipodal else 1)*received_geo_energy)


def weak_drive_cap(P_entry0, P_exit0, P_exit_actual, eta, drive_envelope):
    """Exact upper envelope; assumes f_actual <= (1+drive_envelope) f0 along the shell."""
    if not (0<P_entry0<=P_exit0 and P_exit_actual>0 and eta>0 and drive_envelope>=0):
        raise ValueError("need positive and ordered exterior lapses")
    return eta*P_exit_actual/2*(P_entry0/P_exit0)**(1/(1+drive_envelope))


def evolve(m=1.,q=.8,a=2.,b=8.,eps=.01,gc=.1,eta=.01,steps=1800,launch=0.):
    """Integrate across a smooth fixed-Q Vaidya flux with a pressure-free outgoing shell."""
    if not (m>=abs(q) and m>0 and 0<=gc and 0<eta<1 and abs(eps)<1/16 and steps>0):
        raise ValueError("invalid RN, state, or cap parameters")
    rp,rm = m+math.sqrt(m*m-q*q),m-math.sqrt(m*m-q*q)
    if not rp<a<b:
        raise ValueError("need exterior ordered radii")
    T,n0 = 2*rn_span(m,q,a,b), math.sqrt(lapse(m,q,b))
    lo,hi = .175*T,.75*T
    if not launch<lo:
        raise ValueError("same RN precursor only: launch must precede the pulse")
    gamma = gc/(24*math.pi)
    P0 = lambda r:(r-rp)*(r-rm)/r
    start_energy = eta*P0(a)/2
    spacing = math.log((b-rp)/(a-rp))/steps
    y = np.array((launch,0.,0.,0.,0.))  # v_out, integral of z^2, ln attenuation of chi, v_in, tau_B.
    def rhs(s,x):
        r = rp+(a-rp)*math.exp(s)
        v,S,D,*_ = x
        _,h1,h2 = bump(v,lo,hi)
        z = float(eps*h2/(1+eps*h1))
        mu = gamma*(-z+.5*S)
        P = P0(r)-2*mu
        fB = lapse(m+mu,q,b)
        if not (P>0 and fB>0):
            raise ValueError("radial parameter stopped being monotone; global fate undetermined")
        chi = eta*math.exp(-D)
        scale = 2*r*(r-rp)/P
        return scale*np.array((1.,z*z,(1-(q/r)**2)/(2*r),1/(1+chi),math.sqrt(fB)))
    for i in range(steps):
        s = i*spacing
        k1 = rhs(s,y)
        k2 = rhs(s+spacing/2,y+spacing*k1/2)
        k3 = rhs(s+spacing/2,y+spacing*k2/2)
        k4 = rhs(s+spacing,y+spacing*k3)
        y += spacing/6*(k1+2*k2+2*k3+k4)
    v,S,D,vi,tau=y
    if v<hi:
        raise ValueError("readout still inside incoming pulse, no static output-energy conversion")
    residue = gamma*S/2
    P_exit = P0(b)-2*residue
    if P_exit<=0:
        raise ValueError("final outer station is not static")
    R = P_exit/P0(a)*math.exp(-D)
    Z = 416*abs(eps)/((hi-lo)*(1-16*abs(eps)))
    drive_envelope = 2*gamma*(Z+.5*(hi-lo)*Z*Z)/P0(a)
    cap=weak_drive_cap(P0(a),P0(b),P_exit,eta,drive_envelope)
    exit_energy=start_energy*R
    return {"epsilon":eps,"rk4_steps":steps,"r_entry":a,"r_exit":b,
            "external_arrival_v":float(v),"inner_advanced_elapsed_label_at_B":float(vi),
            "exact_outer_station_echo_delta":float(tau-n0*T),
            "delta_m_outside":float(residue),"delta_m_inside":float(residue+start_energy-exit_energy),
            "entry_geo_energy_at_cap":start_energy,"exit_geo_energy_at_cap":float(exit_energy),
            "exit_to_entry_energy":float(R),"exit_station_f":float(P_exit/b),
            "max_payload_relative_lapse_jump":eta,"exit_payload_relative_lapse_jump":eta*math.exp(-D),
            "drive_relative_lapse_envelope":drive_envelope,"uniform_weak_drive_exit_cap":float(cap)}


def compact_example(n=128):
    """C1 zero-extended sin^2 profile, Fourier convention exp(-i*w*t)."""
    u=np.linspace(0.,float(n),n*64+1)
    power=(.5*np.sinc(u)+.25*(np.sinc(u-1)+np.sinc(u+1)))**2
    hbarN=4*math.pi*np.trapezoid(u*power,u)
    E_from_F=8*math.pi**2*np.trapezoid(u*u*power,u)
    return math.pi**2/(2*hbarN),float(E_from_F)


def run():
    m,q,b,eta=1.,.8,8.,.01
    target_error=.01
    static=[]
    for gap in (.4,.01,1e-4,1e-6,1e-8):
        a=1.6+gap
        P_a=gap*(a-.4)/a
        E=eta*P_a/2
        static.append({"r_entry_minus_outer_horizon":gap,"E_geo_static_cap":E,
                       "one_percent_OOK_proper_duration_over_G_hbar":decoder_bound(target_error,E,lapse(m,q,b)),
                       "uniform_envelope_E_cap_for_eta_drive_point02_and_zero_residue":
                           weak_drive_cap(P_a,b*lapse(m,q,b),b*lapse(m,q,b),eta,.02)})
    rows=[evolve(eps=e,steps=3600) for e in (0.,.01,.02,.05)]
    coarse=evolve(eps=.01)
    benchmark=rows[1]
    plus,minus=(evolve(launch=h,steps=1800)["external_arrival_v"] for h in (.01,-.01))
    E_B,f_B=benchmark["exit_geo_energy_at_cap"],benchmark["exit_station_f"]
    e_start=.0016
    _,e_mid=cross(m,q,2.1,e_start,-.01)
    _,e_end=cross(m-.01,q,3.,e_mid,.011)
    shape,fftE=compact_example()
    return {"scope":"exact spherical transparent junction; coherent decoder is a separate optimistic mean-energy envelope",
            "inputs":{"M":m,"Q":q,"r_entry_default":2.,"r_exit":b,"G_times_c_CFT_drive":.1,
                      "eta_payload":eta,"error_target":target_error},
            "smooth_drive":rows,
            "delta_rk4_refinement_1800_to_3600_in_energy_gain":abs(coarse["exit_to_entry_energy"]-benchmark["exit_to_entry_energy"]),
            "arrival_jacobian_test":{"inverse_energy_gain":1/benchmark["exit_to_entry_energy"],
                                     "arrival_difference_quotient":(plus-minus)/.02},
            "two_jump_check":{"r":[2.1,3.],"ingoing_mass_jumps":[-.01,.011],"exit_to_entry_energy":e_end/e_start},
            "conditional_decoder":{"min_OOK_proper_duration_over_G_hbar":decoder_bound(target_error,E_B,f_B),
                                   "min_antipodal_proper_duration_over_G_hbar":decoder_bound(target_error,E_B,f_B,True),
                                   "station_redshift_energy_over_Brown_York_jump":
                                       (1+math.sqrt(1+benchmark["exit_payload_relative_lapse_jump"]))/2,
                                   "compact_sin_squared_energy_duration_over_hbar_N":shape,
                                   "compact_sin_squared_spectral_energy_check":fftE,
                                   "compact_sin_squared_exact_energy":math.pi**2/2},
            "static_launch_sweep":static}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    out=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(out,encoding="utf-8",newline="\n")
    print(out,end="")

