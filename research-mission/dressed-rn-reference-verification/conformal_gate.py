"""Independent throat and complete half-space conformal-scalar trace gates, M=1."""
import json
import math
from pathlib import Path

import numpy as np


def control(p, M, rule):
    # x=1/z increases from spatial infinity to the throat; dy=R d(log z).
    x,w = rule
    xp = x**p
    omega = np.exp(np.log1p(xp)/p)
    g = xp/(1+xp)
    P = 1/(1+x)-g           # (log R)_t = R_y, t=log(z)
    V = x/(1+x)-g           # (log N)_t
    Pt = p*g*(1-g)+x/(1+x)**2
    Vt = p*g*(1-g)-x/(1+x)**2
    # The independent curvature quadrature uses R^2 times the four
    # sectional curvatures (ty,t-angle,y-angle,angular).
    a0 = -(Vt+V*V-V*P)
    a1,a2,a3 = -V*P,-Pt,(x/(1+x)+g)*(1+P)
    ric = [a0+2*a1,a0+2*a2,a1+a2+a3]
    scal = ric[0]+ric[1]+2*ric[2]
    ri2 = ric[0]**2+ric[1]**2+2*ric[2]**2
    kretsch = 4*(a0**2+2*a1**2+2*a2**2+a3**2)
    measure = 1/(M*(1+x)**2)  # N R^2 |dy/dx| / R^4
    weyl = float(w@(measure*(kretsch-2*ri2+scal**2/3)))
    euler = float(w@(measure*(kretsch-4*ri2+scal**2)))
    anomaly_geom = float(w@(measure*(kretsch-ri2)))
    lhs = -float(w@(M*omega**2*scal/x**2))
    I = float(w@((omega*g/x)**2))   # integral z^2*(dOmega/dz)^2 dz
    c = 2**(1/p)
    a = 2*M*c
    from_parts = 3*M*c*c-6*M*I
    eps = lhs/(8*math.pi*a*a*anomaly_geom/(2880*math.pi**2))
    assert abs(lhs-from_parts)<1e-9*M
    assert abs(weyl*M-.8)<1e-10 and abs(euler*M)<1e-10
    assert abs(anomaly_geom*M-1.2)<1e-10
    assert abs(eps-225*math.pi*(1-2*I/c**2)) < 1e-7
    charge_sq = (M/a)**2
    res = [(1-p)/2-charge_sq,charge_sq-1,p/2-charge_sq]
    trace, null = -res[0]+res[1]+2*res[2],res[0]+res[1]
    assert abs(trace+3*null+3)<1e-12 and eps>=135*math.pi
    return dict(p=p,M=M,a=a,charge_over_a_squared=charge_sq,throat_Einstein_minus_Maxwell=res,
                throat_trace=trace,throat_radial_null=null,integrated_Weyl2=weyl,
                integrated_Euler=euler,integrated_K_minus_Ricci2=anomaly_geom,
                dirichlet_energy=I,integrated_minus_R=lhs,integrated_minus_R_by_parts=from_parts,
                required_epsilon=eps,p_dependent_integrated_lower_bound=225*math.pi*(1-2/((2*p-1)*c*c)))


def main():
    def rule(n):
        x,w=np.polynomial.legendre.leggauss(n)
        return (1+x)/2,w/2
    coarse,fine=rule(192),rule(320)
    rows=[]
    for p in (3,4,6,12,30,100,300):
        b=control(p,1,fine)
        c=control(p,1,coarse)
        b["epsilon_refinement_delta"]=abs(b["required_epsilon"]-c["required_epsilon"])
        assert b["epsilon_refinement_delta"]<1e-6
        assert abs(control(p,2,fine)["required_epsilon"]-b["required_epsilon"])<1e-9
        print(f"p={p}: trace + 3 null = {b['throat_trace']+3*b['throat_radial_null']:.1f}, epsilon = {b['required_epsilon']:.9f}")
        rows.append(b)
    # Stable small-x far-field check.  The conformal scalar curvature follows
    # from R4=-6*Omega^-3*Box_RN Omega; no difference of two small curvatures.
    far=[]
    for p in (3,3.5,4,5,12):
        x=1e-7/p
        g=x**p/(1+x**p)
        P,V=1/(1+x)-g,x/(1+x)-g
        h=x/(1+x)**2
        kt=-(p*g*(1-g)-h+V*V-V*P)
        kn,ks,ka=-V*P,-p*g*(1-g)-h,(x/(1+x)+g)*(1+P)
        ric=(kt+2*kn,kt+2*ks,kn+ks+ka)
        k_minus_ric=4*(kt**2+2*kn**2+2*ks**2+ka**2)-ric[0]**2-ric[1]**2-2*ric[2]**2
        scaled_anomaly=k_minus_ric*((1+x**p)**(1/p)*(1+x)/x)**2
        scaled_lhs=6*(p-1)*(1+x)**p/(1+x**p)
        assert abs(scaled_anomaly-48)<2e-5 and abs(scaled_lhs/(6*(p-1))-1)<2e-7
        far.append(dict(p=p,x=x,minus_R_times_areal_radius_p_plus_2_over_M_p=scaled_lhs,
                        K_minus_Ricci2_times_areal_radius_6_over_M2=scaled_anomaly))
    eps_far=135*math.pi/(4*math.sqrt(2))
    assert eps_far<135*math.pi
    result=dict(metric="(1+z^-p)^(2/p) g_ERN, a=2 M 2^(1/p), z=r_RN/M-1, p>=3; asymptotic RN fixes |Q|=M when no additional 1/r^4 source",
                throat_convention="a^2 times orthonormal Einstein-minus-Maxwell, order (energy, radial pressure, tangential pressure); trace and radial null use the same units",
                complete_halfspace="integrals use N R^2 dy per solid angle and Killing time; conformal trace anomaly 1/(2880*pi^2) [K-Ricci^2+scheme-dependent BoxR], no cosmological constant, vanishing BoxR flux",
                source="Ottewill & Taylor (4.18)-(4.19), https://arxiv.org/pdf/1209.6080",
                identity="for arbitrary smooth reflection-symmetric static Omega with RN falloff, a^2(-R_scalar+3 G_kk)=-3 at throat; integral Weyl^2=4/(5M) and integral Euler=0",
                required_epsilon="n G hbar/a^2 = 225*pi*(1-2*I/Omega(1)^2) on frozen geometry, I=int_1^infty z^2 Omega_z^2 dz",
                uniform_p_ge_3_lower=135*math.pi,limit_p_infinity=225*math.pi,
                asymptotic_trace=dict(leading_minus_R="6(p-1) M^p / R^(p+2)",leading_rhs="2 n G hbar M^2 /(15*pi*R^6); BoxR subleading",
                               only_matching_power=4,p4_required_epsilon_at_infinity=eps_far,
                               p4_required_epsilon_integral=rows[1]["required_epsilon"],scaled_curvature_checks=far),
                scope="No exact prescribed p>=3 member can meet both the local far trace and the complete half-space trace at positive finite coupling. Does not exclude different conformal factors or deformed metrics.",
                runs=rows)
    Path(__file__).with_name("conformal-results.json").write_bytes((json.dumps(result,indent=2,allow_nan=False)+"\n").encode())


if __name__=="__main__":
    main()
