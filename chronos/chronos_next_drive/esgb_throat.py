"""Static spherical Einstein–scalar–Gauss–Bonnet source and tensor gate."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from fgm_precursor_gate import rk4


def reduced_action(y, matter):
    """After removing total radial derivatives, in proper radial gauge."""
    r,N,phi,p,v,u=y
    f,_,V,_=matter(phi)
    return 2*N*(1+p*p)+4*r*p*v-N*r*r*(u*u/2+V)+8*f*u*v*(1-p*p)


def fields(y, dd, matter):
    """R-lapse constraint and three independent static residuals."""
    r,N,phi,p,v,u=y
    q,h,up=dd
    f,fp,V,Vp=matter(phi)
    a=v/N
    h=h/N
    w=f*u
    w1=fp*u*u+f*up
    t=r*r*(u*u/4+V/2)
    F,G,H=1-4*w1,1-4*a*w,1-4*p*w/r
    C=p*p-1+2*r*p*a+r*r*(V/2-u*u/4)+4*a*w*(1-3*p*p)
    time=1-p*p-2*r*q-t-4*w1*(1-p*p)+8*w*p*q
    angle=(r-4*w*p)*h+a*p+G*q-4*a*p*w1+t/r
    scalar=up+(a+2*p/r)*u-Vp-8*f*(h*(1-p*p)-2*a*p*q)/r**2
    return np.array([C,time,angle,scalar]), np.array([F,G,H])


def normal_system(y, matter):
    b=fields(y,(0.,0.,0.),matter)[0][1:]
    A=np.column_stack([fields(y,x,matter)[0][1:]-b for x in np.eye(3)])
    return A,b


def solve_jet(y, matter):
    if min(y[:2])<=0 or not np.all(np.isfinite(y)):
        raise ValueError("requires regular positive radius and lapse")
    A,b=normal_system(y,matter)
    return np.linalg.solve(A,-b)


def mixing_identity(y, dd, matter):
    """Exact on-shell ODE z'−A z=−r u² L/(4N); report residual off shell."""
    r,N,phi,p,v,u=y
    q,_,up=dd
    f,fp,_,_=matter(phi)
    a=v/N
    w=f*u
    wp=fp*u*u+f*up
    B=2*(1-p*p)*w/r
    Bp=2*((1-p*p)*wp-2*p*q*w)/r-B*p/r
    U=p+B
    z=U/N
    zp=(q+Bp-a*U)/N
    G=1-4*a*w
    coeff=(G*(U-2*B)-p)/r
    bracket=1-16*G*(f*(1-p*p)/r**2)**2
    predicted=-r*u*u*bracket/(4*N)
    return dict(z=z,bracket=bracket,lhs=zp-coeff*z,rhs=predicted)


def example(f=.5, V=.6):
    """Linear GB coupling, nonnegative quadratic V with a zero minimum."""
    r,N,phi,u=1.,1.,0.,.4
    G=r*r*(V/2-u*u/4)
    a=(1-G)/(4*f*u)
    q=.12 if V else 1.
    h=-G*q/r-(u*u/4+V/2)
    F=2*r*q+r*r*(u*u/4+V/2)
    up=(1-F)/(4*f)
    Vp=up+a*u-8*f*h/r**2
    if V:
        def matter(phi):
            w=1+Vp*phi/(2*V)
            return f,0.,V*w*w,Vp*w
    else:
        assert abs(Vp)<1e-12
        def matter(phi):
            return f,0.,0.,0.
    return np.array([r,N,phi,0.,a*N,u]),matter


def local_replay(y, matter, width=.06, steps=48):
    def rhs(_,s):
        return np.r_[s[3:],solve_jet(s,matter)]

    largest=0.
    min_fgh=np.full(3,np.inf)
    ends=[]
    for direction in (-1,1):
        s=y.copy()
        dx=direction*width/steps
        for i in range(steps+1):
            res,fgh=fields(s,solve_jet(s,matter),matter)
            largest=max(largest,float(np.max(abs(res))))
            min_fgh=np.minimum(min_fgh,fgh)
            if i<steps:
                s=rk4(rhs,i*dx,s,dx)
        ends.append(s.tolist())
    return dict(max_residual=largest,minimum_odd_coefficients=min_fgh.tolist(),ends=ends)


def run():
    data={}
    for name,f,V,width in (("vacuum",.7,0.,.01),("potential_below_mixing_gate",.3,.6,.06),
                           ("potential_above_mixing_gate",.9,.6,.06)):
        y,matter=example(f,V)
        jet=solve_jet(y,matter)
        residual,(F,G,H)=fields(y,jet,matter)
        coarse=local_replay(y,matter,width,12)
        fine=local_replay(y,matter,width,48)
        det=float(np.linalg.det(normal_system(y,matter)[0]))
        result=dict(f_phi=f,V=V,V_phi=matter(0.)[-1],jet=jet.tolist(),odd=[F,G,H],
                    speeds_squared=[G/F,G/H],mixing=mixing_identity(y,jet,matter),
                    static_normal_determinant=det,width_each_side=width,
                    point_residual=residual.tolist(),coarse=coarse,fine=fine)
        data[name]=result
        print(f"{name}: r''={jet[0]:.9g}; (F,G,H)=({F:.9g},{G:.9g},{H:.9g}); "
              f"c²=({G/F:.9g},{G/H:.9g}); L={result['mixing']['bracket']:+.9g}; det={det:+.9g}; "
              f"local defects={coarse['max_residual']:.4g},{fine['max_residual']:.4g}")
    return dict(scope="static jets and two-sided local patches only; no global bridge, full stability, or earlier bit",
                examples=data)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
