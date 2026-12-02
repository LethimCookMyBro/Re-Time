"""Half-space trace gate for three prescribed, smooth BR/RN backgrounds, a=|Q|=1."""
import json
import math
from pathlib import Path

import numpy as np


def run(alpha, theta, family, rule):
    matched = family == "matched"
    S = theta/alpha if matched else math.sin(theta)/alpha - (family == "extremal_minus_one")
    assert S > 0
    M = math.sqrt(1-alpha**2) if matched else 1.
    u, weights = rule  # u=s/S between zero and 1/2
    z = 2*u
    logit = 1/(1-z)-1/z
    e = np.exp(-np.abs(logit))
    chi = np.where(logit>=0, 1, e)/(1+e)
    g = 2*((1-z)**-2+z**-2)
    gp = 8*((1-z)**-3-z**-3)
    chip = e*g/(1+e)**2
    chipp = e*((1-2*chi)*g*g+gp)/(1+e)**2
    A = alpha*S
    phase = theta-A*u
    br = A/np.sin(phase)  # b=S*B
    bp = br*A/np.tan(phase)
    bpp = br*(br**2+(A/np.tan(phase))**2)
    if matched:
        b, bu, buu = br, bp, bpp
        rn_dr = -alpha**2/(1+M)+alpha/np.tan(phase)
        rn_b, rn_bu = b, bu
        r_end = M+alpha/math.tan(theta/2)
    else:
        rn_b = 1/(1-u)
        rn_bu = rn_b**2
        rn_dr = rn_b/S
        b = br+chi*(rn_b-br)
        bu = bp+chip*(rn_b-br)+chi*(rn_bu-bp)
        buu = bpp+chipp*(rn_b-br)+2*chip*(rn_bu-bp)+chi*(2*rn_b**3-bpp)
        r_end = 1+2/S
    r = 1+chi*rn_dr
    ru = chip*rn_dr+chi*rn_b**2/S
    ruu = chipp*rn_dr+2*chip*rn_b**2/S+2*chi*rn_b*rn_bu/S
    B1, p1 = bu/b, ru/r
    B2, p2 = buu/b-B1**2, ruu/r-p1**2
    W = (b*r)**2
    # Four sectional curvatures: (t,y), (t,angle), (y,angle), (angle,angle).
    k0 = -(B2-p2-2*p1*(B1-p1))/W
    k1 = -(B1-p1)*p1/W
    k2 = -(p2-B1*p1)/W
    k3 = (b*b-p1*p1)/W
    ric = (k0+2*k1,k0+2*k2,k1+k2+k3)
    R = ric[0]+ric[1]+2*ric[2]
    ric2 = ric[0]**2+ric[1]**2+2*ric[2]**2
    K = 4*(k0**2+2*k1**2+2*k2**2+k3**2)
    lhs = -float(weights@(W*R))/S
    # Direct curvature integral checked against its one-derivative parts form.
    out_B1 = A/math.tan(theta/2) if matched else 2.
    out_b = A/math.sin(theta/2) if matched else 2.
    lhs_parts = 2/S*(out_B1+out_b**2/(S*r_end)-A/math.tan(theta)
                     -weights@(b*b+2*B1*p1-p1*p1))
    assert abs(lhs-lhs_parts) < 2e-12*max(1,1/S)
    # Contributions below are the integrated scalar trace divided by hbar;
    # static boundary fluxes Nr^2 d_y<phi^2> and Nr^2 d_y R vanish by assumption.
    coeff = 1/(16*math.pi**2)
    core = coeff*4/180*alpha/math.tan(theta)
    collar = coeff*float(weights@(W*((K-ric2)/180+R**2/72)))/S
    # RN: Nr^2 dy=r^2 dr; Kretschmann minus Ricci^2 =
    # 48M^2/r^6 -96M/r^7 +52/r^8; R=0 in core and tail.
    tail = coeff*(16*M**2/r_end**3-24*M/r_end**4+10.4/r_end**5)/180
    rhs = 8*math.pi*(core+collar+tail)
    assert rhs > 0
    return dict(family=family,alpha=alpha,theta=theta,S=S,
                minus_integrated_R=lhs,parts_check=lhs_parts,
                anomaly_core=core,anomaly_collar=collar,anomaly_RN_tail=tail,
                rhs_per_epsilon=rhs,required_epsilon=lhs/rhs)


def main():
    def rule(n):
        x,w = np.polynomial.legendre.leggauss(n)
        return (1+x)/4,w/4
    coarse, fine = rule(80), rule(128)
    u,w = fine
    v,z = 1-u,2*u
    logit = 1/(1-z)-1/z
    e = np.exp(-np.abs(logit))
    chi = np.where(logit>=0,1,e)/(1+e)
    chi_u = 2*e*(z**-2+(1-z)**-2)/(1+e)**2
    f,fu = chi/v,chi_u/v+chi/v**2
    I = float(w@(chi/v**3))
    A = .5+float(w@((1-chi)*(v**-3-1)))/3
    B,C = -4+2*I,8-float(w@(fu**2+2*f**2/v**2))
    assert A > 0 and B < 0 and C < 0
    rows = []
    for name in ("extremal","extremal_minus_one","matched"):
        for power in (2,3,4):
            for theta in (.25,.125,.0625,.03125,.015625):
                args = (theta**power,theta,name)
                result = run(*args,fine)
                other = run(*args,coarse)
                result.update(power=power,refine_abs_epsilon=abs(result["required_epsilon"]-other["required_epsilon"]))
                assert result["refine_abs_epsilon"] < 1e-9
                rows.append(result)
    # In the divergent phase-defect branch, the actual s-wave equals the free
    # shortened strip plus a nonnegative, uniformly bounded integrated kick.
    # The error bound follows by cutting the positive trial mode at 1<t<2.
    large_defect = []
    for name in ("extremal","extremal_minus_one"):
        for theta in (.0625,.03125,.015625,.0078125):
            alpha = theta**5
            a = run(alpha,theta,name,fine)
            S = a["S"]
            Dj = math.pi/(2*alpha)
            gap = (theta-math.sin(theta))/alpha+(name=="extremal_minus_one")
            T = Dj-gap
            J = (math.pi/2-theta+math.sin(2*theta)/2)/2
            assert 2 < S < T/2
            strip = 4*math.pi*J/(192*alpha**3)*gap*(Dj+T)/(Dj*T)**2
            extra_upper = J/(2*math.pi*alpha**3)*(32/T**3+20*math.pi**2*S**2/T**5)
            eps = a["required_epsilon"]
            limits = [eps*x/theta**4 for x in (strip, strip+extra_upper)]
            large_defect.append(dict(family=name,theta=theta,alpha=alpha,
                              eps_over_alpha_theta=eps/(alpha*theta),
                              predicted_eps_over_alpha_theta=300*math.pi*A,
                              trace_times_actual_swave_over_theta4_bounds=limits))
        assert abs(limits[0]/(25*A/6)-1)<.01 and abs(limits[1]/(25*A/6)-1)<.05
    doc = dict(source="Ottewill and Taylor, Eqs. (4.18)-(4.19), https://arxiv.org/pdf/1209.6080",
               normalization="per unit Killing time and solid angle; Einstein trace -int N r^2 R dy = epsilon * rhs_per_epsilon",
               assumptions="real massless minimal scalar, symmetric center, no scalar monopole flux in the renormalized Wick square at infinity, zero cosmological constant, renormalized Newton constant; curvature-counterterm traces are total derivatives",
               quadrature="analytic metric derivatives; 80/128 Gauss-Legendre nodes on the collar, exact core and RN integrals",
               asymptotic=dict(eta="1/S",I=I,A=A,B=B,C=C,
                     expressions="minus integrated R: extremal = 2 eta(A theta^2 + B eta) + o(eta theta^2 + eta^2); offset -1 = 2 eta(A theta^2 + C eta^2) + o(eta theta^2 + eta^3); matched = 2 B eta^2 + o(eta^2)",
                     rhs_per_epsilon_limit=1/(150*math.pi),
                     trace_times_actual_swave_over_theta4_limit=25*A/6,
                     hypothesis="Fixed switch, both extremal offsets, theta^3/alpha -> infinity, theta -> 0. Trace is only a necessary frozen-background gate.",
                     large_defect_checks=large_defect),
               rows=rows)
    Path(__file__).with_name("trace-results.json").write_bytes((json.dumps(doc,indent=2,allow_nan=False)+"\n").encode())
    print(f"{len(rows)} cases; strongest refinement delta {max(r['refine_abs_epsilon'] for r in rows):.4g}")
    for row in rows:
        if row["theta"] in (.25,.015625):
            print(row["family"],row["power"],row["theta"],f"{row['required_epsilon']:.10g}")


if __name__ == "__main__":
    main()
