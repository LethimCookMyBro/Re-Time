"""Projected monopole LLL aperture and nonspherical Einstein–Maxwell throat collar."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np

from frozen_endpoint import line_lengths
from lll_window import cut, clock, upper_probability, run as timed_window
from shell_front import bisect


def cap(q, a):
    """Eigenvalues of P 1_cap P in the spin (q-1)/2 representation."""
    if not (q>=1 and 0<=a<=1):
        raise ValueError("require a nonempty LLL and valid solid angle fraction")
    if a in (0,1):
        return np.full(q,float(a))
    k=int((q+1)*a)
    p=np.zeros(q+1)
    p[k]=1.
    for j in range(k,0,-1):
        p[j-1]=p[j]*(j/(q-j+1))*((1-a)/a)
    for j in range(k,q):
        p[j+1]=p[j]*((q-j)/(j+1))*(a/(1-a))
    return np.cumsum(p[:0:-1])[::-1]/p.sum()


def taper(q, a, inner=.75):
    """C1 cubic angular mask: return projected w, exact Tr(Pw²P)."""
    if not 0<a<=.5 or not 0<=inner<=1:
        raise ValueError("use a disk at most a hemisphere and a valid inner fraction")
    if inner==1:
        return cap(q,a),q*a
    ai=a*inner
    width=a-ai
    k=np.arange(1,q+1,dtype=float)
    shifted=np.polynomial.Polynomial((-ai/width,1.))
    coeff=(1-3*shifted**2+2*shifted**3).coef
    out=cap(q,ai)
    factor=np.ones(q)
    for p,c in enumerate(coeff):
        if p:
            factor *= (k+p-1)/((q+p)*width)
        out += c*factor*(cap(q+p,a)[p:]-cap(q+p,ai)[p:])
    if min(out)<-2e-10 or max(out)>1+2e-10:
        raise ArithmeticError("ill-conditioned angular taper moments")
    return np.clip(out,0.,1.),q*(ai+width*13/35)


def shape(q, a, inner):
    coeff,trace_w2=taper(q,a,inner)
    prob=coeff**2
    S=float(prob.sum())
    prob/=S
    harm=np.r_[0.,np.cumsum(1/np.arange(1,q+1,dtype=float))]
    k=np.arange(1,q,dtype=float)
    comm=float(np.dot(k*(q-k),np.diff(coeff)**2))/(2*((q+1)/2)**2*S)
    return {"aperture_fraction":a,"core_fraction_of_aperture":inner,
            "trace":float(coeff.sum()),"trace_projected_squared":S,
            "discarded_matrix_element_weight":trace_w2-S,
            "discarded_fraction_of_angular_operator_strength":(trace_w2-S)/trace_w2,
            "transverse_dipole_relative_commutator":math.sqrt(comm),
            "peak_to_mean_common_flux":q*float(prob[0]),
            "poisson_north":float(np.dot(prob,harm[-1]-1-harm[:-1])),
            "poisson_south":float(np.dot(prob,harm[-1]-1-harm[-2::-1]))}


def lens(a, b, separation):
    """Classical intersection / 4pi of two caps no larger than hemispheres."""
    ra,rb=2*np.arcsin(np.sqrt(a)),2*np.arcsin(np.sqrt(b))
    if separation==0:
        return np.minimum(a,b)
    sb,cb=math.sin(separation),math.cos(separation)
    ha,hb=np.cos(ra),np.cos(rb)
    sa,sr=np.sin(ra),np.sin(rb)
    with np.errstate(divide="ignore",invalid="ignore"):
        A=np.arccos(np.clip((hb-ha*cb)/(sa*sb),-1,1))
        B=np.arccos(np.clip((ha-hb*cb)/(sr*sb),-1,1))
        G=np.arccos(np.clip((cb-ha*hb)/(sa*sr),-1,1))
        middle=(math.pi-G-A*ha-B*hb)/(2*math.pi)
    return np.where(separation>=ra+rb,0.,np.where(separation<=abs(ra-rb),np.minimum(a,b),middle))


def angular_overlap(q, model, sep, cells=64):
    """Lower/upper HS overlap from layer-cake and the discarded strength bound."""
    a,core=model["aperture_fraction"],model["core_fraction_of_aperture"]
    S,D=model["trace_projected_squared"],model["discarded_matrix_element_weight"]
    if not 0<=sep<math.pi:
        raise ValueError("axes require an angle in [0,pi)")
    if sep==0:
        return 1.,1.
    if core==1:
        low=high=float(lens(a,a,sep))
    else:
        t=np.linspace(0.,1.,cells+1)
        p=np.diff(t*t*(3-2*t))
        edges=a*(core+(1-core)*t)
        low=float(p@lens(edges[:-1,None],edges[None,:-1],sep)@p)
        high=float(p@lens(edges[1:,None],edges[None,1:],sep)@p)
    upper=min(1.,(q*high+D)/S)
    gap=sep-4*math.asin(math.sqrt(a))
    if gap>0:
        upper=min(upper,q*q*a*a*math.cos(gap/2)**(2*(q-1))/S)
    return max(0.,(q*low-D)/S),upper


def crossing_angles(q,model,threshold):
    """Sufficient and exclusion thresholds for the central mean-overlap screen."""
    return [bisect(lambda b:angular_overlap(q,model,b)[i]-threshold,0.,math.pi-.01)
            for i in (0,1)]


def remaining(u,T):
    if u<=0:
        return 1.
    if u>=T:
        return 0.
    r=(T-u)/T
    return r-math.sin(4*math.pi*r)/(4*math.pi)


def return_shift(psi, E_times_ell, radius_over_lP, s, start, T, steps=128):
    """Axis shifts: global time and one-clock proper time in units r_e*sec(s)."""
    if start>=T:
        return 0.,0.
    # Integrate only the small deviation from the exact background ray.
    ds=(T-start)/steps
    hnorm=4*E_times_ell*psi/radius_over_lP**2
    cs2=math.cos(s)**2
    if not 0<=start<T or T-start>=4*s-abs(hnorm) or 2*abs(hnorm)*cs2>=T:
        raise ValueError("comparison requires timelike fixed cuts and a pulse ending before return")
    def rhs(u,delta):
        flux=(1-math.cos(4*math.pi*u/T))/T if 0<u<T else 0.
        h=hnorm*flux
        c2=math.cos(s-.5*(u-start)+delta[0])**2
        return np.array((.5*c2*h,h*(c2-cs2/(1+math.sqrt(1-h*cs2)))))
    d=np.zeros(2)
    for i in range(steps):
        u=start+i*ds
        k1=rhs(u,d)
        k2=rhs(u+ds/2,d+ds*k1/2)
        k3=rhs(u+ds/2,d+ds*k2/2)
        k4=rhs(u+ds,d+ds*k3)
        d+=ds*(k1+2*k2+2*k3+k4)/6
    return float(2*d[0]),float(d[1])


def coaxial_overlap(q,source_theta,receiver_theta):
    """Unlike rotated caps, both projected operators are diagonal and commute."""
    w=[cap(q,math.sin(t/2)**2) for t in (source_theta,receiver_theta)]
    return float(w[0]@w[1]/math.sqrt((w[0]@w[0])*(w[1]@w[1])))


def relative_code_budget(one_pulse_energy, one_pulse_sd, cut_cap, ber=.01):
    """Two disjoint ideal current gates; no shared absolute flavor sign."""
    if not (0<ber<.5 and min(one_pulse_energy,one_pulse_sd,cut_cap)>0):
        raise ValueError("positive resources and BER below guessing required")
    normal=NormalDist()
    ratio=normal.inv_cdf(1-ber/2)/normal.inv_cdf(1-ber)
    E=2*ratio**2*one_pulse_energy
    sd=2*ratio*one_pulse_sd
    return {"conditional_total_energy_times_ell":E,"total_oscillator_sd_upper":sd,
            "cantelli_upper_at_original_cut_cap":upper_probability(cut_cap,E,sd),
            "cantelli_upper_at_twice_original_cut_cap":upper_probability(2*cut_cap,E,sd)}


def run():
    basis=timed_window()
    ref=basis["charge_sweep"][-1]
    E=basis["selected_energy_times_ell"]
    sd=ref["selected_mode_spectrum"]["energy_sd_upper_all_independent_periods_at_least_reference"]
    T,s,q=.5,1.2,ref["magnetic_integer"]
    mass=ref["C0"]
    energy_cap=basis["sufficient_timelike_cut_load"]*mass
    mean_threshold=math.sqrt(E/energy_cap)
    c=math.sqrt(99)*sd
    fluct_threshold=(c+math.sqrt(c*c+4*energy_cap*E))/(2*energy_cap)
    aperture_rows=[]
    for theta in (.10,.20,.30,.50):
        a=math.sin(theta/2)**2
        for inner in (1.,.75):
            out=shape(q,a,inner)
            out.update(theta=theta,
                       mean_overlap_crossing_angle_rad=crossing_angles(q,out,mean_threshold),
                       energy_tail_overlap_crossing_angle_rad=crossing_angles(q,out,fluct_threshold))
            aperture_rows.append(out)
    hard,work=aperture_rows[4:6]
    aligned=.30
    radius=ref["r_e_over_lP"]
    cap_radius_ratio=math.sqrt(1+(4/math.pi)*mass*(1+s*math.tan(s))/radius**2)
    load=E/mass
    gate=T/2
    start=bisect(lambda u:clock(u,T,load,s,1)-clock(gate,T,load,s,1)-aligned*cap_radius_ratio,gate,math.pi)
    exit_s=cut(start,T,load,s,1)[0]
    # The shifts themselves keep both cuts at their undeformed coordinate s.
    angular_budget=4*E/radius**2
    theta_common=aligned-.30/2
    south,south_clock=return_shift(work["poisson_south"],E,radius,s,start,T)
    north,north_clock=return_shift(work["poisson_north"],E,radius,s,start,T)
    half_gain=return_shift(work["poisson_south"],E,radius,s,start,T,256)[0]
    coaxial=[{"receiver_theta":theta,"overlap":eta,"conditional_mean_load":E/(mass*eta**2)}
             for theta in (.05,.09,.10,.20,math.pi)
             for eta in [coaxial_overlap(q,.3,theta)]]
    return {"scope":"projected LLL aperture and separate exact angular collar; no 4D exterior scattering",
            "reference_q":q,"energy_times_ell":E,
            "frozen_noise_mismatch_screen_only":{"central_mean_threshold_for_mean_cut_cap":mean_threshold,
                "central_mean_threshold_for_conditional_1pct_oscillator_energy_tail":fluct_threshold},
            "apertures":aperture_rows,
            "commuting_coaxial_receiver_checks":coaxial,
            "minimum_flavor_reference_trace_distance_for_1pct_BER_under_symmetric_readout":.98,
            "exchange_even_two_window_relative_code":relative_code_budget(E,sd,energy_cap),
            "facing_cap_classical_fieldline_proxy":{"theta_rad":aligned,
                "min_nu":1+math.cos(aligned),
                "external_leg_length_spread_over_ell":basis["inputs"]["d_over_ell"]*
                    (float(line_lengths([1+math.cos(aligned)],96)[0])-1)},
            "aligned_subaperture_example":{"axis_mismatch_rad":.30,"common_cap_radius_rad":theta_common,
                "matched_common_smooth_cap":shape(q,math.sin(theta_common/2)**2,.75)},
            "aligned_theta_point30_route":{"angular_collection_u_over_ell":start,
                "from_bit_choice_to_collected_record_over_ell":start+exit_s+s+aligned*cap_radius_ratio*math.cos(s),
                "universal_angular_only_advance_bound_full_pulse_over_ell":angular_budget,
                "universal_angular_only_advance_bound_after_collection_over_ell":angular_budget*remaining(start,T),
                "south_axis_angular_only_fixed_cuts_shift_over_ell":south,
                "north_axis_angular_only_fixed_cuts_shift_over_ell":north,
                "south_same_A_clock_shift_over_r_e_sec_s_equal_B_proper_wait":south_clock,
                "north_same_A_clock_shift_over_r_e_sec_s_equal_B_proper_wait":north_clock,
                "axis_refinement_128_to_256_over_ell":abs(south-half_gain),
                "maximum_negative_h_magnitude_for_temporal_tau_test":
                    -work["poisson_south"]*angular_budget*2/T,
                "full_sphere_collection_angular_only_return_shift_over_ell":return_shift(
                    hard["poisson_south"],E,radius,s,basis["fixed_cut_mean_JT_example_q65536"]["collected_record_u_over_ell"],T)[0]}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    out=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(out,encoding="utf-8",newline="\n")
    print(out,end="")

