"""Independent center Tkk on the fixed symmetric massless minimally coupled fixture.

Run with --output PATH. No production solver imports, only NumPy.
Cutoff and convergence changes are empirical tests, not rigorous error bounds.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

D, L = 8., 4.
H = 2*D/math.pi
X = (L+D)/2


def br_load(ell, w):
    """Fast solution at L: (cos y)^(l+1) 2F1(A,A*,l+3/2;cos^2 y)."""
    y = L/H
    t = math.cos(y)**2
    term = np.ones((len(ell), len(w)))
    f, moment = term.copy(), np.zeros_like(term)
    for k in range(1, 600):
        term *= t*((k-1+(ell+1)/2)**2+(w*H/2)**2)/((k+ell+.5)*k)
        f += term
        moment += k*term
        if np.max(k*term/f) < 3e-16:
            break
    else:
        raise ArithmeticError("BR hypergeometric series did not converge")
    return ((ell+1)*math.tan(y)+2*math.tan(y)*moment/f)/H


def br_center(ell, w):
    """Independent Darboux factorization at the symmetric center."""
    h = np.empty((len(ell), len(w)))
    h[0] = np.divide(w, np.tanh(w*D), out=np.full_like(w, 1/D), where=w!=0)
    for j in range(1, len(ell)):
        h[j] = (w*w+(j/H)**2)/h[j-1]
    return h


def geometry(x):
    """Sample the potential at RK4 nodes, integrate r by Simpson on half-steps."""
    z = np.maximum(x-L, 0.)
    def slope(t):
        return np.where(t>0, np.exp(-1/np.where(t>0,t,1.)**4), 0.)
    v = slope(z)
    r = 1+np.r_[0., np.cumsum(np.diff(x)*(v[:-1]+4*slope(np.maximum((x[:-1]+x[1:])/2-L,0.))+v[1:])/6)]
    a = np.where(z>0, 4*v/np.where(z>0,z,1.)**5, 0.)/r
    n = np.ones_like(x)
    local = x<X
    u = np.clip((x[local]-L)/(X-L),0,1)
    b = np.exp(-1/np.maximum(u,1e-12))
    c = np.exp(-1/np.maximum(1-u,1e-12))
    n[local] = (1/(H*np.cos(x[local]/H)))**(c/(b+c))
    return a, (n/r)**2, r


def inward(i, h, step, radial, angular, ll, w2):
    """Inward Riccati: dh/ds=w^2+V-h^2, s increases toward x=0."""
    f0 = w2+radial[i]+angular[i]*ll
    fm = w2+radial[i-1]+angular[i-1]*ll
    f1 = w2+radial[i-2]+angular[i-2]*ll
    a = f0-h*h
    h2 = h+.5*step*a
    b = fm-h2*h2
    h3 = h+.5*step*b
    c = fm-h3*h3
    h4 = h+step*c
    d = f1-h4*h4
    return h+step*(a+2*b+2*c+d)/6, (h+2*h2+2*h3+h4)/6


def modes(ell, w, step, radius):
    """Match flat centrifugal asymptotics at z=radius, with residual finite-radius error."""
    x = np.arange(round(2*(L+radius)/step)+1)*step/2
    radial, angular, r = geometry(x)
    ll = ell*(ell+1)
    op = np.empty((len(ell), len(w)))
    op[0] = w
    for j in range(1, len(ell)):
        op[j] = j/r[-1]+w*w/(op[j-1]+j/r[-1])
    w2 = w*w
    join = round(2*L/step)
    for i in range(len(x)-1,join,-2):
        op, _ = inward(i,op,step,radial,angular,ll,w2)
    zero_load = float(op[0,0])
    ref = br_load(ell,w)
    delta = op-ref
    for i in range(join,0,-2):
        op, u = inward(i,op,step,radial,angular,ll,w2)
        ref, v = inward(i,ref,step,radial,angular,ll,w2)
        delta *= np.exp(-step*(u+v))
    exact = br_center(ell,w)
    reference_err = float(np.max(abs(ref/exact-1)))
    # g(0,0)=1/(2h), and the separated mixed derivative equals -h/2.
    integrand = -.5*delta*(1-w2/(op*ref))
    dg = -.5*delta/(op*ref)
    # The same H^2 in evaluate() multiplies all three kernels; tangential
    # refers to the sum over both orthonormal angular gradient components.
    gradients = (-w2*dg,-.5*delta,ll*dg/H**2)
    return integrand, gradients, reference_err, zero_load


def evaluate(last, frequency, order, step, radius):
    edges = [0.,.08,.25,.65,1.2]+[v for v in (2.,4.) if v<frequency]+[frequency]
    x, wt = np.polynomial.legendre.leggauss(order)
    w = np.r_[0.,np.concatenate([(a+b+(b-a)*x)/2 for a,b in zip(edges,edges[1:])])]
    weights = np.concatenate([(b-a)*wt/2 for a,b in zip(edges,edges[1:])])
    ell = np.arange(last+1)[:,None]
    f, gradients, ref_error, zero_load = modes(ell,w,step,radius)
    vals = H**2/(4*math.pi**2)*(2*ell[:,0]+1)*np.sum(f[:,1:]*weights,axis=1)
    measure = H**2/(4*math.pi**2)*(2*ell+1)*weights
    t,x,ang = [float(np.sum(measure*g[:,1:])) for g in gradients]
    br = 1/(2880*math.pi**2)  # Ottewill & Taylor, Eq. (4.30), global fast state.
    rho, pr, pt = -br+(t+x+ang)/2, br+(t+x-ang)/2, br+(t-x)/2
    # Coefficients per epsilon = n*G*hbar/a^2, evaluated only at the center.
    flare = -4*math.pi*(rho+pr)
    charge = 8*math.pi*pr
    lapse = 8*math.pi*(pr+pt)-flare
    tensor = dict(rho=rho,pr=pr,pt=pt,br_mixed_constant=br,
                  gradient_difference=dict(time=t,radial=x,both_angular=ang),
                  trace=-rho+pr+2*pt)
    jets = dict(Q_squared_over_a_squared_minus_one=charge, a_r_yy=flare,
                a_squared_N_yy_over_N_minus_one=lapse, fixed_Q_radius_fraction=-charge/2)
    assert abs(rho+pr-np.sum(vals))<2e-16
    # Reinsert into all orthonormal Einstein equations after removing the
    # classical BR contribution and the common first-order epsilon factor.
    assert np.allclose([-2*flare,0.,lapse+flare],
                       [charge+8*math.pi*rho,-charge+8*math.pi*pr,charge+8*math.pi*pt],
                       rtol=0,atol=2e-15)
    assert np.all(np.isfinite(vals)) and ref_error<2e-5
    return dict(ell_max=last, frequency_max=frequency, nodes_per_panel=order,
                step=step, outer_z=radius, br_center_max_relative_error=ref_error,
                monopole_open_join_zero_load=zero_load, partials=vals.tolist(),
                total=float(np.sum(vals)), higher_modes_total=float(np.sum(vals[1:])),
                absolute_center_tensor=tensor, center_jet_per_epsilon=jets)


def main():
    rows = {name:evaluate(*cfg) for name,cfg in [
        ("baseline",(10,4.,8,1/16,16.)),
        ("mesh",(10,4.,8,1/32,16.)),
        ("outer",(10,4.,8,1/32,32.)),
        ("frequency_quadrature",(10,4.,16,1/32,32.)),
        ("frequency_cutoff",(10,6.,16,1/32,32.)),
        ("angular_cutoff",(16,6.,16,1/32,32.)),
        ("fine",(16,6.,16,1/64,48.)),
    ]}
    q = rows["fine"]
    # Exact static monopole and earlier independently bracketed s-wave control.
    assert 2.10873 < 1/q["monopole_open_join_zero_load"] < 2.11251
    assert -.0019 < q["partials"][0] < -.0013
    assert q["br_center_max_relative_error"] < 1e-7
    assert abs(q["total"]-rows["angular_cutoff"]["total"])<3e-7
    return dict(method="independent RK4 Riccati, BR fast hypergeometric at join, exact center Darboux checks; empirical refinements, no directed error bound",
                units="a=d=1; hbar/a^4, unit-frame k=e_t+e_x; D=8,L=4",
                reference_tensor="Ottewill-Taylor Eq. (4.30), https://arxiv.org/pdf/1209.6080#page=9 ; renormalized G,Lambda fixed",
                jet_convention="geometric Maxwell charge Q: 8*pi*G*rho_EM=Q^2/r^4; proper distance y; symmetric point r=a,r_y=N_y=0; one-loop first-order coefficients per epsilon=n*G*hbar/a^2; Q^2/a^2 and a^2 N_yy/N have zeroth-order value 1",
                rows=rows)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path)
    args = cli.parse_args()
    report = json.dumps(main(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_bytes(report.encode())
    else:
        print(report,end="")
