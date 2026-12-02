"""Full-half static trace integral of a two-function charged seed, a=M=1."""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np


def jet(terms, u, w):
    """Terms are c*u^p*w^q, w=1-u; differentiate w.r.t. u."""
    value, first, second = (np.zeros_like(u) for _ in range(3))
    for c, p, q in terms:
        value += c*u**p*w**q
        if p:
            first += c*p*u**(p-1)*w**q
        if q:
            first -= c*q*u**p*w**(q-1)
        if p > 1:
            second += c*p*(p-1)*u**(p-2)*w**q
        if q > 1:
            second += c*q*(q-1)*u**p*w**(q-2)
        if p and q:
            second -= 2*c*p*q*u**(p-1)*w**(q-1)
    return value, first, second


@lru_cache(maxsize=None)
def mesh(n, eta, compact):
    # u=v^2 removes the throat square-root endpoint; panels resolve u~eta.
    x, weights = np.polynomial.legendre.leggauss(n)
    edges = [0.0, math.sqrt(eta)]
    while edges[-1] < 1:
        edges.append(min(4*edges[-1], 1.0))
    if compact:
        edges = sorted(set(edges+[.5, math.sqrt(.75)]))
    v = np.concatenate([(a+b+(b-a)*x)/2 for a,b in zip(edges,edges[1:])])
    dw = np.concatenate([weights*(b-a)/2 for a,b in zip(edges,edges[1:])])
    return v**2, (1-v)*(1+v), 2*v*dw


def sectionals(eps, eta, t, nu, u, w, compact):
    delta, b = eps/(360*math.pi), eps/(30*math.pi)
    alpha = eta
    h = u**2*(3-2*u)
    base = [(1,2,0),(3*delta,2,2),(-2*delta,3,2)]
    ft = base+[(2*eta,1,4),(-6*b,2,3),(4*b,3,3)]
    at = base+[(alpha**2,0,4),(alpha**2*(4+2*(1+nu)/eta),1,4),
               (-4*b,2,3),(8*b/3,3,3)]
    if not compact:
        at.append((t,2,4))
    F, Fu, _ = jet(ft,u,w)
    A, Au, Auu = jet(at,u,w)
    if compact:
        # C-infinity bump with support [1/4,3/4]; do not evaluate its singular
        # endpoint formula outside the support, including during complex steps.
        x = 4*u-2
        inside = abs(x.real)<1
        d = np.where(inside,1-x*x,1)
        chi = np.where(inside,np.exp(1-1/d),0)
        E1 = -8*x/d**2
        E2 = -32/d**2-128*x*x/d**3
        g,g1,g2 = jet([(t,2,4)],u,w)
        A,Au,Auu = (A+g*chi,Au+chi*(g1+g*E1),
                    Auu+chi*(g2+2*g1*E1+g*(E1*E1+E2)))
    # Four independent orthonormal sectionals divided by w^3. d/dR=w^2*d/du.
    X = F*(Au/A-w*Auu/(2*A)+w*(Au/A)**2/4)-w*Fu*Au/(4*A)
    Y, Z = -F*Au/(2*A), -Fu/2
    W = 1+u-2*eta*u*w**3-h*(delta*w-2*b*w**2)
    return X,Y,Z,W,A,Au,F,Fu


def scalar(u,eps,eta,t,nu,compact):
    u = np.asarray(u)
    X,Y,Z,W,*_ = sectionals(eps,eta,t,nu,u,1-u,compact)
    return 2*(1-u)**3*(X+2*Y+2*Z+W)


def pointwise(u,eps,eta,t,nu,step,compact):
    u = np.asarray(float(u))
    X,Y,Z,W,A,Au,F,Fu = sectionals(eps,eta,t,nu,u,1-u,compact)
    ri2 = (X+2*Y)**2+(X+2*Z)**2+2*(Y+Z+W)**2
    kretsch = 4*(X**2+2*Y**2+2*Z**2+W**2)
    S = scalar(u,eps,eta,t,nu,compact)
    # Complex step differentiates the rational scalar (no complex conjugation).
    ds = scalar(u+1j*1e-26,eps,eta,t,nu,compact).imag/1e-26
    dds = 0.
    if u != 0:  # F vanishes exactly on the throat; only dS/du is needed there.
        dds = sum(c*scalar(u+j*step,eps,eta,t,nu,compact) for j,c in
                  [(-2,-1),(-1,16),(0,-30),(1,16),(2,-1)])/(12*step**2)
    box = (1-u)**4*(F*dds+(Fu+F*Au/A)*ds/2)
    curv = (1-u)**6*(kretsch-ri2)
    rhs = eps*(curv+box)/(360*math.pi)
    return dict(u=float(u),minus_R=float(-S),K_minus_Ricci2=float(curv),
                BoxR=float(box),rhs=float(rhs),residual=float(-S-rhs))


def fit_nu(eps,eta,t,compact):
    nu = eps/(180*math.pi)-2*eta
    for _ in range(4):  # leading derivative of the throat trace residual is 2
        nu -= pointwise(0,eps,eta,t,nu,0,compact)["residual"]/2
    assert nu>-1 and abs(pointwise(0,eps,eta,t,nu,0,compact)["residual"])<1e-14
    return nu


def integrate(eps, eta, t, n, nu,compact):
    u, w, du = mesh(n, eta, compact)
    X,Y,Z,W,A,Au,F,Fu = sectionals(eps,eta,t,nu,u,w,compact)
    assert np.all(F>0) and np.all(A>0)
    scalar_scaled = 2*(X+2*Y+2*Z+W)
    ri2 = (X+2*Y)**2+(X+2*Z)**2+2*(Y+Z+W)**2
    kretsch = 4*(X**2+2*Y**2+2*Z**2+W**2)
    weight = du*np.sqrt(A/F)
    L = -np.dot(weight,scalar_scaled/w)
    L_by_parts = 2-2*np.dot(weight,(W-Fu)/w)
    H = np.dot(weight*w**2, kretsch-ri2)
    E = 8*np.dot(weight*w**2, X*W+2*Y*Z)
    C = (4/3)*np.dot(weight*w**2, (X-Y-Z+W)**2)
    trace_rhs = eps*H/(360*math.pi)
    return dict(t=t, nu=nu, nodes=len(u), integrated_minus_R=float(L),
                independent_komar_by_parts=float(L_by_parts),
                Weyl2=float(C), Euler=float(E), K_minus_Ricci2=float(H),
                trace_rhs=float(trace_rhs),residual=float(L-trace_rhs))


def solve(eps, eta, compact=False):
    # Global positivity follows from 1-|t|-3*(|delta|+2b)>0, nu>-1.
    lo, hi = -.25, .25
    assert 1-hi-3*(eps/(360*math.pi)+2*eps/(30*math.pi))>0
    nominal_nu = eps/(180*math.pi)-2*eta
    original = integrate(eps,eta,0.,48,nominal_nu,compact)
    def residual(t):
        return integrate(eps,eta,t,96 if compact else 48,fit_nu(eps,eta,t,compact),compact)["residual"]
    ends = [residual(t) for t in (lo,hi)]
    assert ends[0]>0>ends[1]
    for _ in range(47):
        mid = (lo+hi)/2
        if residual(mid)>0:
            lo = mid
        else:
            hi = mid
    t = (lo+hi)/2
    nu = fit_nu(eps,eta,t,compact)
    check = [integrate(eps,eta,t,n,nu,compact) for n in ((72,96,128,160) if compact else (24,48,96,160))]
    held = [pointwise(.5,eps,eta,t,nu,1/d,compact) for d in (512,1024,2048)]
    assert abs(held[-1]["residual"]-held[-2]["residual"]) < 1e-11
    assert abs(held[-1]["residual"])>1e-7
    for r in [original]+check:
        assert abs(r["integrated_minus_R"]-r["independent_komar_by_parts"])<2e-11
        assert abs(r["Euler"])<2e-10
        assert abs(r["K_minus_Ricci2"]-1.5*r["Weyl2"])<2e-10
    assert max(abs(r["residual"]) for r in check)<2e-11
    assert abs(original["residual"])>1e-7
    return dict(compact_bump=compact,epsilon=eps,eta=eta,alpha=eta,delta=eps/(360*math.pi),
                nominal_nu=nominal_nu,nu_root=nu,b=eps/(30*math.pi),
                original=original,bracket_t=[-.25,.25],bracket_residual=ends,
                t_root=t,root_refinement=check,
                original_throat=pointwise(0,eps,eta,0.,nominal_nu,0,compact),
                nominal_nu_at_fitted_t=pointwise(0,eps,eta,t,nominal_nu,0,compact),
                fitted_throat=pointwise(0,eps,eta,t,nu,0,compact),held_out_R_over_a_2=held)


if __name__ == "__main__":
    rows = [solve(math.pi/d,1000/(32768*d)) for d in (250,1000,4000)]
    result = dict(metric="a=M=1; ds^2=-A dt^2+dR^2/F+R^2 dOmega^2, u=1-1/R, w=1-u, h=u^2(3-2u).",
                  F="u^2+2 eta u w^4+h(delta w^2-2 b w^3)",
                  A="u^2+alpha^2 w^4+alpha^2(4+2(1+nu)/eta)u w^4+h(delta w^2-4 b w^3/3)+t u^2 w^4",
                  compact_option="Only for compact_bump=true multiply t term by chi=exp(1-1/(1-x^2)) when |x|<1, else 0; x=4u-2. Support 4/3<=R/a<=4; all throat/end jets unchanged by t.",
                  measure="N R^2 dy per solid angle and Killing time, whole half from smooth throat to infinity.",
                  trace="int(-R) = epsilon/(360*pi)*int(K-Ricci^2), n real conformal scalars; integrated BoxR vanishes at both boundaries.",
                  surface="Euler density is -8 d[N_y(1-R_y^2)]/dy/(NR^2); flux zero at both ends. Volume K-Ricci^2 = 1.5 Weyl^2 - 0.5 Euler.",
                  scheme="Pointwise anomaly includes +BoxR (no extra finite R^2 term in this convention); globally BoxR flux vanishes. Both nu and t are adjusted, not the state.",
                  caution="The throat trace and one global integral passed a two-parameter fit. A held-out bulk point FAILS the trace. No independent state RSET or backreacted solution is certified.",
                  cases=rows,literal_compact_support_check=solve(math.pi/1000,1/32768,True))
    out = Path(__file__).with_name("seed-results.json")
    out.write_bytes((json.dumps(result,indent=2,allow_nan=False)+"\n").encode())
    assert json.loads(out.read_bytes()) == result
    for r in rows+[result["literal_compact_support_check"]]:
        print(f"compact={r['compact_bump']} eps={r['epsilon']:.9g} initial={r['original']['residual']:.9g} "
              f"root={r['t_root']:.12g} final={r['root_refinement'][-1]['residual']:.3g}")
