"""Moving BR/RN overlap source tests. c=a=hbar=1, Q=1; no dynamic drive."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from compensated_smooth_source import switch


def chi(u):
    u=np.asarray(u,dtype=float)
    # The analytic switch has constant extensions outside its open definition.
    s = np.zeros_like(u)
    use=(u>0)&(u<1)
    s[use]=switch(u[use])[0]
    return np.where(u>=1,1.,s)


def envelope(cells=4096):
    """Upper Riemann sum of the shape constant for the phase-matched higher modes."""
    if not isinstance(cells,int) or cells<8: raise ValueError("too few quadrature cells")
    y=np.linspace(1.,64.,cells+1)
    w=(1-1/y)*(.5+2*(y-1)/3+(y-1)**2/4)
    s=chi(2/y)
    # chi decreases; w increases. For y>=64 use exp(2-y/2).
    tail=math.exp(2-32)*(1+4*65/3+(.5*64**2+2*64+4)+4/3)
    return [float(sum(np.diff(y)*w[:-1]*s[1:])),
            float(sum(np.diff(y)*w[1:]*s[:-1]))+tail]


def angular_bound(d,S,cells=4096):
    """Integrated l>=1 upper bound for an ordered extremal end; excludes the collar."""
    K=d-S
    U=2*(K+1)
    c=2*d/S
    if K<0 or c>8/3 or d<8*U: raise ValueError("wall estimate not resolved at these parameters")
    y=np.linspace(1.,64.,cells+1); v=1-1/y
    f=chi(c/y[:-1])
    w1=v*(.5+2*(y-1)/3+(y-1)**2/4)
    w2=1.5*v+v*v*y+v**3*y*y/4
    # For the omitted y interval both transformed integrands are <=4*y^2*exp(2-y/c).
    tail=4*math.exp(2-64/c)*c*(64**2+128*c+2*c*c)
    I1=float(np.diff(y)@(f*w1[1:]))+tail
    I2=float(np.diff(y)@(f*(1/y[:-1]+w2[1:])))+tail
    cut=384*U**3/(d*d*(1-(4*U/d)**2)**2)
    return (cut+180*I1+192*K*I2)/math.pi


def experiment(alpha,theta,lam=0.,offset=0.,nodes=96):
    if not (math.isfinite(theta) and .002<=theta<=.25 and 1e-15<=alpha<=theta/8
            and 0<=lam<=1.5 and offset in (0.,1.) and isinstance(nodes,int) and nodes>=8):
        raise ValueError("outside the checked overlap")
    b=math.pi/2; l=b-theta; g=lam*alpha
    m=math.sqrt(1-g*g); m1=-g*g/(1+m)
    foot=(math.asin(lam*math.sin(theta))/lam if lam else math.sin(theta))
    S=foot/alpha-offset
    h=foot-alpha*offset
    gap=(theta-foot)/alpha+offset
    if lam==1: gap=offset  # asin(sin(theta))=theta here
    d=theta/alpha
    t0=alpha*alpha
    # Bounds relative to the Dirichlet strip ending at b'=l+h even for S>d.
    bp=l+h
    I=l/2+math.sin(2*l)/4
    strip=math.pi*I/48*gap*(b+bp)/(bp*b)**2
    J=(2*alpha*(h*h-t0*t0)+6*alpha**2*(h-t0)+4*alpha**3*math.log(h/t0)
       +alpha**4*(1/t0-1/h))
    extra=I/(2*math.pi*alpha)*(math.pi**2*t0/(6*(bp-t0)**3)
                              +math.pi**4*J/(30*(bp-t0-h)**5))
    impacts=[strip,strip+extra]
    # Komar mass minus electromagnetic contribution, using an analytic exterior.
    v,w=np.polynomial.legendre.leggauss(nodes)
    s=S*(1+v)/4
    Y=S-s
    def RN(y):
        if not g:return 1/y,1/y
        return g/np.tan(g*y),g/np.sin(g*y)
    q,be=RN(Y)
    mix=chi(2*s/S)
    r=1+mix*(m1+q)
    B=(1-mix)*alpha/np.sin(theta-alpha*s)+mix*be
    qo,_=RN(S/2);R=m+qo
    komar=(m*qo-g*g)/R-alpha/math.tan(theta)-float(w@((B/r)**2))*S/4
    ret=dict(alpha=alpha,theta=theta,lam=lam,offset=offset,mass_minus_charge=m1,
             end=S,d=d,static_gap=gap,proper_gap_proxy=alpha/math.sin(theta),
             swave_kick_per_epsilon=impacts,causal_crossing_minimum=2*l/alpha,
             required_active_Komar_mass=komar,required_moment_over_alpha2=1-lam*lam,
             source_model="neutral, real, massless minimal ground state on frozen metric")
    if lam==1 and offset==0:
        # Wall cost for l>=1 on [1,2] + distributed potential on the exact matched end.
        upper=envelope()[1]
        high=(180*upper+768/(2*d*d*(1-(4/d)**2)**2))/math.pi
        ret.update(all_mode_kick_upper_per_epsilon=high+impacts[1],
                   komar_analytic_upper=-(alpha**2+(alpha/math.tan(theta))**2)/(m+alpha/math.tan(theta)))
    if lam==0 and S>=.75*d and d>=16*(gap+1):
        ret.update(all_mode_kick_upper_per_epsilon=impacts[1]+angular_bound(d,S))
    return ret


def dressed_reference():
    """First-order center data per epsilon at fixed Q; not an ADM mass prediction."""
    b=1/(2880*math.pi**2)
    sphere,ads=-4*math.pi*b,-12*math.pi*b
    return dict(sphere_radius_fraction=sphere,ads2_radius_fraction=ads,
                scalar_curvature_times_charge2=4*(ads-sphere),
                integrated_RN_trace_rhs=1/(150*math.pi))


def run():
    return dict(units="a=1; kick is change in proper r_y/N on the half core; time in a/c",
                quadrature="binary64, analytic inequalities not directed-rounded",
                shape_integral=envelope(),dressed_reference_per_epsilon=dressed_reference(),
                rows=[experiment(th**p,th,lam,off)
                      for th in (.125,.0625,.03125,.015625)
                      for p in (2,3,4) for lam,off in ((0.,1.),(0.,0.),(1.,0.),(1.25,0.))])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path)
    path=cli.parse_args().output
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if path: path.write_bytes(data.encode())
    else: print(data,end="")
