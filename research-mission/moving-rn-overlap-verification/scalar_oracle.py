"""Independent actual s-wave load and signed half-core radial budget, a=hbar=1.

Tkk is only the s-wave contribution to an open-minus-fast-BR state difference.
This does not subtract the collar RSET, calculate other partial waves, or solve
the semiclassical equations on the perturbed metric.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np


def switch(v):
    b = np.exp(-1/np.maximum(v,1e-40))
    c = np.exp(-1/np.maximum(1-v,1e-40))
    return b/(b+c)


def deficit(w, S, curvature, n, start):
    """b(Y)=Y-atanh(w*phi/phi_Y)/w, Y=S-s.

    The decaying solution has logarithmic derivative w/Y^2+(1+2*M*w)/Y+O(1).
    Move this starting condition by varying start. This is not an enclosure.
    """
    y0 = w/start
    dl = np.log(S/y0)/n
    def rhs(y,b):
        chi = switch(2-2*y/S)
        if curvature:
            mminus = -curvature**2/(1+math.sqrt(1-curvature**2))
            dr = chi*(mminus+curvature/np.tan(curvature*y))
        else:
            dr = chi/y
        dr4 = dr*(4+dr*(6+dr*(4+dr)))
        return y*dr4*np.sinh(w*(y-b))**2
    # The leading exponential alone misses the RN logarithmic phase.
    M = math.sqrt(1-curvature**2)
    b = y0-np.arctanh(w*y0*y0/(w+(1+2*M*w)*y0))/w
    mult = np.exp(dl/2)
    for j in range(n):
        y = y0*np.exp(j*dl)
        a = rhs(y,b)
        u = rhs(y*mult,b+dl*a/2)
        v = rhs(y*mult,b+dl*u/2)
        z = rhs(y*mult*mult,b+dl*v)
        b += dl*(a+2*u+2*v+z)/6
    assert np.all(np.isfinite(b)) and np.all(b>0) and np.all(b<S)
    return b


def theta_minus_sin(t):
    return t**3/6*(1-t**2/20*(1-t**2/42*(1-t**2/72*(1-t**2/110))))


def evaluate(alpha,theta,matched=False,n=1200,order=12,K=6.,start=14.):
    assert 0<alpha<theta<.5 and K>3
    u=math.pi/2-theta
    S = theta/alpha if matched else math.sin(theta)/alpha-1
    gap = 0. if matched else 1+theta_minus_sin(theta)/alpha
    grid,weights = np.polynomial.legendre.leggauss(order)
    edges=[0.,.15,.5,1.2,3.,K]
    k=np.concatenate([(a+b+(b-a)*grid)/2 for a,b in zip(edges,edges[1:])])
    wt=np.concatenate([weights*(b-a)/2 for a,b in zip(edges,edges[1:])])
    w=alpha*k
    b=deficit(w,S,alpha if matched else 0.,n,start)
    # Stable difference of the Bose denominators for the two half strips,
    # using the actual frequency-dependent Dirichlet-equivalent length.
    z=2*math.pi*k
    def coord(delta):
        h=4*w*delta
        return -float(np.sum(wt*k*np.exp(-z)*(np.expm1(h)/alpha)/
                             (np.expm1(-z+h)*np.expm1(-z))))/(2*math.pi**2)
    t=coord(gap+b)  # divided by alpha^3
    strip= -gap*(math.pi-alpha*gap)/(192*(math.pi/2)**2*(math.pi/2-alpha*gap)**2)
    core=-2*math.pi*(u+math.sin(2*theta)/2)
    # Effective-radius increment sourced on the undeformed core with zero
    # initial radius and slope perturbations at the center.
    dr = -2*math.pi*t*alpha*u/math.tan(theta)
    control=float(np.max(abs((coord(gap) if gap else 0.)-strip)))
    assert control<2e-8*max(gap,1.)
    return dict(alpha=alpha,theta=theta,harmonic_S=S, gap_d_minus_S=gap,
                center_Tkk_swave=t*alpha, coord_Tkk_swave=t*alpha**3,
                half_core_budget_per_epsilon=core*t, strip_budget_per_epsilon=core*strip,
                extra_budget_per_epsilon=core*(t-strip),radius_gain_per_epsilon=dr,
                normalized_radius_gain=dr*theta/alpha, strip_integral_control=control,
                effective_length_deficit_at_k1=float(deficit(np.array([alpha]),S,
                                          alpha if matched else 0.,n,start)[0]))


def main():
    # Distinguish all three orderings of the static phase defect theta^3/alpha.
    ranges={"small_static_defect":2.,"finite_static_defect":3.,"large_static_defect":4.}
    out={}
    for name,power in ranges.items():
        out[name]=[evaluate(theta**power,theta) for theta in (.25,.125,.0625,.03125)]
    out["phase_matched"]=[evaluate(theta**2,theta,True) for theta in (.25,.125,.0625,.03125,.015625)]
    # Resolve an interior and an endpoint-dominated case separately.
    out["phase_matched_other_powers"]=[evaluate(.0625**p,.0625,True) for p in (1.5,3.,4.)]
    out["refinements"]=[dict(n=n,order=order,K=K,start=start,
                              original=evaluate(.125**3,.125,False,n,order,K,start),
                              matched=evaluate(.125**3,.125,True,n,order,K,start))
                        for n,order,K,start in ((800,8,5.,10.),(1200,12,6.,14.),(2200,16,8.,22.))]
    for key in ("original","matched"):
        v=[r[key]["half_core_budget_per_epsilon"] for r in out["refinements"]]
        assert abs(v[-1]/v[-2]-1)<1e-7
    nodes,weights=np.polynomial.legendre.leggauss(80)
    v=(1+nodes)/2
    cchi=2*float(np.sum(weights*v*switch(2-2*v)))
    return dict(units="a=1, one real scalar; epsilon=n*G*hbar/a^2; physical unit k=e_t+e_y",
                assumptions="actual dispersive s-wave load, open-minus-fast-Dirichlet global BR in shared core; no scalar collar renormalization, other modes, or backreaction solve",
                original="extremal RN: r=1+chi/Y, Y=S-s, S=sin(theta)/alpha-1",
                phase_matched="superextremal RN exterior only: M=sqrt(1-alpha^2), |Q|=1; r=1+chi*(M-1+alpha*cot(alpha*Y)); S=theta/alpha",
                dispersion_prediction=dict(switch_weight= cchi,mean_k=3*1.202056903159594/(2*math.pi*(math.pi**2/6)),mean_k_squared=.2,
                    per_epsilon_prefactor=1/(12*math.pi),
                    expression="leading extra budget=(mean_k*alpha + switch_weight*mean_k_squared*(alpha*S)^2)/(12*pi)"),
                cases=out)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path)
    opt=cli.parse_args()
    data=json.dumps(main(),indent=2,allow_nan=False)+"\n"
    if opt.output:
        opt.output.write_bytes(data.encode())
    else:
        print(data,end="")
