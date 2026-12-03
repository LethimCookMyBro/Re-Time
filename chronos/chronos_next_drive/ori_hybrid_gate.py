"""Invariant seams, pure-trace dust bottlenecks, and the Ori pp-core past cut."""
from math import exp, isfinite, log1p, pi, sqrt, tanh


def printed_handoff(period=1., axial_coefficient=20., rw_width=.5, ld_width=7.8):
    """Appendix A and Fig. 2 in the units/coordinates explicitly printed."""
    if not all(isfinite(a) and a>0 for a in (period,axial_coefficient,rw_width,ld_width)):
        raise ValueError("positive finite period, axis coefficient and layer widths required")
    rho,w=.5,.0601
    r1,r2,fc,lam=2.7,3.7,.8498,.5
    x=r1-w
    q=x/lam
    F=rho+w+x-fc*x*x/(2*(1+q))
    slope=1-fc*x*(2+q)/(2*(1+q)**2)
    axial_radius=period*axial_coefficient/(2*pi)
    s3_floor=rw_width+ld_width
    return dict(F_at_2p7=F, Fprime_at_2p7=slope,
                F_at_3p7=F+slope*(r2-r1),
                period=period, coordinate_L_star=axial_coefficient,
                axial_circumference=period*axial_coefficient,
                ori_circumference_if_same_coefficient=2*pi*axial_coefficient,
                physical_axial_radius=axial_radius,
                Ldeform_end_minor_radius_strict_floor=s3_floor,
                final_inner_orbit_signed_radius_strict_ceiling=axial_radius-s3_floor,
                period_strict_floor_for_fig2_widths=2*pi*s3_floor/axial_coefficient)


def pure_trace_bound(major,inner,outer,sphere):
    """Conditional lower compactness for the exact cosine L-deformation family.

    K=-H(s)h (H>0), future contracting; carry H(outer) unchanged to the sphere.
    Enforce full initial dust current gate in the band, not just energy density.
    """
    if not all(map(isfinite,(major,inner,outer,sphere))) or not (0<inner<outer<major and sphere>major+outer):
        raise ValueError("regular polar band and circumscribed first sphere required")
    w=outer-inner
    inv_h_cap=(major+outer)/4+1.5*w
    inv_h_const_cap=sqrt(1.5*w*(major+(outer+inner)/2))
    return dict(L0=major,s2=inner,s3=outer,R1=sphere,width=w,
                inverse_final_H_upper=inv_h_cap,
                min_variable_compactness=(sphere/inv_h_cap)**2,
                min_constant_compactness=(sphere/inv_h_const_cap)**2,
                universal_constant_compactness_strict_floor=16/9)


def outer_mass_floor(H):
    """Geometric length; for constant pure trace and nondecreasing M outside R1."""
    if not isfinite(H) or H<=0:
        raise ValueError("use the positive contraction magnitude")
    return 32/(27*H)


def _core(area,rho,a):
    if not all(map(isfinite,(area,rho,a))) or not (rho>0 and 0<=a<.125 and area>a*rho*rho/2):
        raise ValueError("need a regular spacelike umbilical graph in the defocusing range")
    nu=sqrt(1-8*a)/4
    d=rho*rho*nu/2
    return nu,d


def side_exit_peak(area=1.,rho=.5601,a=.02):
    """Sharp largest epsilon for past core-edge access before U=-area."""
    nu,d=_core(area,rho,a)
    # Solve for delta = coth(nu*ell)-1, avoiding cancellation for a shallow graph.
    excess=area+rho*rho*a/(1+4*nu)
    linear=d*(1+4*nu)
    delta=2*excess/(linear+sqrt(linear*linear+8*d*nu*excess))
    ell=log1p(2/delta)/(2*nu)
    factor=2*nu*(2+delta)
    eps=exp(-ell/2)*excess*(factor/(1+factor))
    return dict(initial_area=area,edge_radius=rho,a=a,
                epsilon_star=eps,longitudinal_distance_at_star=ell,
                center_slice_to_N_failure_fraction=eps/area)


def exit_U(epsilon,ell,area=1.,rho=.5601,a=.02):
    """Maximum boundary U=T+rho²/4 at the stated past-traversal z-length."""
    nu,d=_core(area,rho,a)
    if not (isfinite(epsilon) and isfinite(ell) and epsilon>=0 and ell>0):
        raise ValueError("positive longitudinal distance and nonnegative epsilon required")
    return -epsilon*exp(ell/2)+rho*rho/8-d/tanh(nu*ell)
