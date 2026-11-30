"""Earliest edge influence in a regular polarized core and nonlinear Milne controls."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from polarized_annular_core import plateau_measure
from ori_ltb import quadrature
from shell_front import bisect
from smooth_null_overlap import bump, during_pulse


F0 = .01
ANNULUS = (.8,2.,1.,.4)  # width, inner radius, radial perturbation, inner quadrupole


def optical_certificate():
    """Analytic derivative bounds for the entire cone to the central clock."""
    gap = .5-F0-.42
    h = .4/2
    a1_hi = 1/(1-h)
    beta_lo = .4*(1-h)
    a_hi = a1_hi + .4*a1_hi/beta_lo
    g_l1 = .42/2+(2*math.sqrt(.42)/math.pi)*(2*math.log(a_hi)-math.log(1-.42))

    def bound(n):
        return math.factorial(n)*(6/.2**n+2*g_l1/(2**n*gap**(n+1)))

    m2,m3 = bound(2),bound(3)
    w_max = 3*m2*m2*F0**4/8
    c = math.exp(w_max/2)*(F0**2*m3*m3+2*F0*m2*m3+m2*m2)/8
    off_axis_bound = c*F0**4
    if off_axis_bound >= 4:
        raise ArithmeticError("analytic diagonal-optimality certificate failed")
    return dict(F0=F0,minimum_kernel_gap=gap,L1_measure_bound=g_l1,
                angular_penalty_C_times_F0_fourth=off_axis_bound)


def edge_arrivals(steps=1024,nodes=64):
    s,weight = plateau_measure(steps,nodes)
    gap2 = (.5-s)**2
    gauss,gw = quadrature(24)

    def profile(F):
        f = np.asarray(F)
        root = np.sqrt(.25-f*f/4)
        d = gap2-f[...,None]**2/4
        value = np.log(1+2*root)+2*(d**(-.5)@weight)
        deriv = -f/(4*root*(.5+root))+.5*f*(d**(-1.5)@weight)
        return value,deriv

    def W(f):
        t = np.asarray(f)[...,None]*gauss
        return np.asarray(f)*((.5*t*profile(t)[1]**2)@gw)

    def T(f):
        t = f*gauss
        return f*(np.exp(.5*(W(t)-profile(t)[0]+profile(0.)[0]))@gw)

    rows = []
    t0 = T(F0)
    for radius in (.5,1.,2.,4.):
        # Integrate in log-radius time to avoid concentrating nodes at the horizon.
        def aperture(s):
            f = F0*np.exp(-s*gauss)
            return s*(np.exp(W(f)/2)@gw)
        z = bisect(lambda s: aperture(s)-radius,0.,radius*1.01)
        f_hit = F0*math.exp(-z)
        fraction = float(T(f_hit)/t0)
        rows.append(dict(edge_rapidity=radius,F_hit=f_hit,remaining_proper_clock_fraction=fraction,
                         elapsed_proper_clock_fraction=1-fraction,
                         relative_correction_to_flat=math.expm1(math.log(fraction)+radius)))
    return dict(certificate=optical_certificate(),specified_edge_at_X_and_z_zero=True,rows=rows)


def radial_bump(r):
    """Return g, Δ_perp g and positive taper for g=exp[-2/(s(1-s))]."""
    width,R,_,_ = ANNULUS
    s = (r-R)/width
    value = bump(s)
    if not value:
        return 0.,0.,0.
    d = 1/(s*(1-s))
    dp = (2*s-1)*d*d
    ddp = 2*d*d+2*(2*s-1)**2*d**3
    g = value*value
    return g,g*((4*dp*dp-2*ddp)/width**2-2*dp/(r*width)),value


def annular_coefficients():
    width,R,eta,h = ANNULUS
    gauss,gw = quadrature(96)
    radii = R+width*gauss
    table = np.array([radial_bump(r) for r in radii])
    M = width*(table[:,2]/radii)@gw
    bound = math.exp(-4)*(1344/width**2+32/(R*width))
    udensity = h/(4*math.pi*M)
    mean_density = udensity + eta*bound/(16*math.pi)+1
    return radii,gw,table,udensity,mean_density,M


def matched_annuli():
    """Two exact pp-data extensions: same core, same exterior field, different Ricci in shell."""
    width,_,eta,_ = ANNULUS
    radii,gw,table,udensity,mean_density,M = annular_coefficients()
    live = table[:,2] > 0
    measured_floor = mean_density-udensity-eta*np.max(abs(table[live,1]/table[live,2]))/(16*math.pi)
    q = 2.4
    g,lap,b = radial_bump(q)
    coeff = -eta*lap/(16*math.pi)
    dx = 1e-4
    plus,minus = radial_bump(q+dx)[0],radial_bump(q-dx)[0]
    lap_check = (plus-2*g+minus)/dx**2+(plus-minus)/(2*q*dx)
    return dict(analytic_density_floor_relative_to_taper=1.,
                numeric_density_floor_relative_to_taper=float(measured_floor),
                same_inner_lens=4*math.pi*udensity*M,
                numeric_monopole_difference=float(-eta/4*width*((radii*table[:,1])@gw)),
                incoming_Ruu_difference_at_shell_center=-eta*lap,
                shell_center_density_plus=mean_density*b+coeff,
                shell_center_density_minus=mean_density*b-coeff,
                laplacian_fd_error=abs(lap-lap_check),
                outside_hollow_and_shell_metric_difference_zero=True,
                nonlinear_annular_overlap="NOT_EVOLVED")


def milne_side_streams(steps=1024):
    """Common prepared flat Milne core, one regular side stream or two focusing streams."""
    F_prep, radius, inset = 1.,2.,.8
    front = inset*F_prep*math.exp(-radius)
    width = .8*front
    two = during_pulse(steps=steps)
    contact = F_prep-front
    terminal = contact+width*two["proper_time_from_first_contact"]
    # h<1 for this shape. Covers the full arms back to F=F_prep, not only to null cuts.
    lower_null = front-width
    aperture = (width*two["aperture_upper_from_analytic_bounds"]+
                math.sqrt(2*width*(F_prep**2/lower_null-front))+F_prep)
    if not (0 < lower_null and terminal < F_prep and aperture < 5*F_prep):
        raise ArithmeticError("prepared-clock or finite-aperture certificate failed")
    return dict(common_prepared_bore_rapidity=radius,actual_front_rapidity=-math.log(front/F_prep),
                pulse_contact_elapsed=contact,pulse_width=width,
                one_stream_regular_at_reference_clock=F_prep,
                two_stream_terminal_elapsed=terminal,
                two_stream_terminal_margin_before_reference=F_prep-terminal,
                both_streams_nonzero_at_terminal=two["both_incident_profiles_nonzero_at_focus"],
                two_stream_limit_K_times_area_cubed=two["limit_kretschmann_times_area_cubed"]/width**4,
                preparation_aperture_upper=aperture,witness_flat_top_radius=5.,
                background="UNQUOTIENTED_FLAT_MILNE_CONTROL_NOT_ANNULAR_COLLISION")


def report():
    return dict(polarized_edge_arrival=edge_arrivals(),matched_incoming_annuli=matched_annuli(),
                milne_side_control=milne_side_streams(),physical_earlier_bit="NOT_DEMONSTRATED")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    data = report()
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    edge, ann, mill = data["polarized_edge_arrival"],data["matched_incoming_annuli"],data["milne_side_control"]
    print(f"Edge radius 2: remaining proper fraction={edge['rows'][2]['remaining_proper_clock_fraction']:.12f}; "
          f"annular delta Ruu={ann['incoming_Ruu_difference_at_shell_center']:.9f}; "
          f"Milne terminal={mill['two_stream_terminal_elapsed']:.9f} vs regular reference=1; "
          "nonlinear annular overlap NOT_EVOLVED")
