"""Radially compactified, retarded even-parity l=2 RN Einstein–Maxwell master fields."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_angular_collar import A, ALPHA, EV, K, L, Q, moments, profile, rt, taps
from fgm_precursor_gate import rk4

LAM = 2.


def coefficients(x,q):
    """Burton–Osburn (B8–B10), (3.25–3.26) for a neutral radial null stream."""
    l=LAM
    d=l+3*x-2*q*q*x*x
    d2=d*d
    mat=np.array([[3.,8*q],[l*q,-3.]])
    U=(-q*q*x*x*(39*x*x+32*l*x+4*(l-1)*l)+9*x**3+9*(2*l+1)*x*x+
       3*l*(3*l+2)*x+2*l*l*(l+1)+4*q**4*x**4*(8*x+3*l)-8*q**6*x**6)/d2
    W=-x*(-3*x*x+q*q*x**3+3*x+l*(l+2))/d2
    src=np.array([6-8*q*q*x,q*(l+2*q*q*x*x)])/((l+1)*d2)
    return U[...,None,None]*np.eye(2)+W[...,None,None]*mat,src.T


def rt_master(v,x,coeff,rate=False):
    """Manufactured case from RT metric/potential via inverse definitions B2–B3."""
    y,dy=rt(v,coeff)
    p,m=dy if rate else y
    d=LAM+3*x-2*Q*Q*x*x
    return np.array([(m-6*p+4*Q*Q*p*x)/((LAM+1)*d),
                     -Q*(2*LAM*p+m*x)/(2*(LAM+1)*d)]).T


def solve(coeff,points=321,q=Q,manufactured=False,end=9.,reconstruct=False):
    if not (33<=points<=4001 and abs(q)<1 and math.isfinite(end) and A<end<=20
            and (not (manufactured or reconstruct) or q==Q)):
        raise ValueError("invalid compactified finite evolution")
    rp=1+math.sqrt(1-q*q)
    z=np.linspace(0,1,points)
    dz=z[1]
    x=(1-z)/rp
    f=(1-rp*x)*(1-(2-rp)*x)
    speed=.5*f*(1-z)**2/rp
    V,source=coefficients(x,q)
    V/=rp  # Jacobian dr/dz=r²/rp already includes r² in coefficients()
    source*=2*ALPHA/rp

    def rhs(v,y):
        d=np.zeros_like(y)
        d[1]=(y[1]-y[0])/dz
        d[2:]=(3*y[2:]-4*y[1:-1]+y[:-2])/(2*dz)
        # At fixed v, zero incident free radiation means Ψ(v,z=1)=0.
        integrand=np.einsum("ijk,ik->ij",V,y)+source*profile(v,coeff)
        inte=np.vstack((np.cumsum((integrand[:-1]+integrand[1:])[::-1],axis=0)[::-1]*dz/2,
                         np.zeros((1,2))))
        boundary=rt_master(v,0.,coeff,True) if manufactured else 0.
        return -speed[:,None]*d-.5*inte+boundary

    n=math.ceil((end-A)/(2*dz))
    t=np.linspace(A,end,n+1)
    y=np.zeros((points,2))
    hist=np.empty((n+1,2))
    hist[0]=y[0]
    angular=np.zeros(n+1)
    maxdef=0.
    for i in range(n):
        y=rk4(rhs,t[i],y,t[i+1]-t[i])
        hist[i+1]=y[0]
        if manufactured and (i+1)%max(1,n//60)==0:
            maxdef=max(maxdef,float(np.max(abs(rt_master(t[i+1],x,coeff)-y))))
        if reconstruct:
            den=rp*(3+LAM*rp)-2*Q*Q
            angular[i+1]=(rhs(t[i+1],y)[0,0]+(LAM+1)*y[0,0]/rp
                          -2*rp**2*ALPHA*profile(t[i+1],coeff)/((LAM+1)*den))
    return t,hist,y,maxdef,finite_cut_history(t,hist[:,0],angular,rp,coeff) if reconstruct else None


def finite_cut_history(t,h,angular,rp,coeff):
    # Take the regular horizon limit of (3.17) and inverse (B2); no f division.
    den=rp*(3+LAM*rp)-2*Q*Q
    kv=np.gradient(angular,t,edge_order=2)
    jump=(LAM+1)*den/rp**4*h-den/rp**3*angular
    H=rp*(kv+jump)
    boundary=np.exp(-K*t)*jump
    integrand=np.exp(-K*t)*H*(K/rp+L/(2*rp**2))
    total=np.r_[0.,np.cumsum(np.diff(t)*(integrand[:-1]+integrand[1:])/2)]
    result=[]
    for v in (3.5,6.,8.):
        bulk=float(np.interp(v,t,total))
        B=float(np.interp(v,t,boundary))
        src=2*ALPHA/rp**2*moments(v,coeff,[K])[0]
        result.append(dict(v=v,source=float(src),bulk=bulk,boundary=B,error=float(bulk+B-src),
                           metric_vv=float(np.interp(v,t,H)),angular_k=float(np.interp(v,t,angular))))
    return result


def run():
    coeff=taps([0.,K,*EV])
    result=[]
    for n in (161,321,641):
        t,h,y,_,cuts=solve(coeff,n,reconstruct=True)
        _,_,_,defect,_=solve(coeff,n,manufactured=True,end=6.)
        samples=np.array([np.interp(v,t,h[:,k]) for v in (3.,5.,6.,8.,9.) for k in (0,1)]).reshape(-1,2)
        row=dict(points=n,sample_v=[3.,5.,6.,8.,9.],horizon=samples.tolist(),
                 peak_horizon=np.max(abs(h),axis=0).tolist(),
                 infinity_max=float(np.max(abs(y[-1]))),
                 before_source_max=float(np.max(abs(h[t<2.18]))),
                 manufactured_error=defect,finite_cuts=cuts)
        print(f"grid={n}: v=6 horizon={samples[2]}, v=9 horizon={samples[-1]}, "
              f"zero-incoming residual={row['infinity_max']:.3g}, RT manufactured error={defect:.9g}, "
              f"cut errors={[c['error'] for c in cuts]}",flush=True)
        result.append(row)
    t,h,_,_,_=solve(coeff,161,q=0.)
    assert np.max(abs(h[:,1]))==0
    assert result[-1]["before_source_max"]==0 and result[-1]["infinity_max"]==0
    assert result[-1]["manufactured_error"]<result[0]["manufactured_error"]/8
    assert np.max(abs(np.array(result[-1]["horizon"])-result[-2]["horizon"]))<2e-5
    assert max(abs(c["error"]) for c in result[-1]["finite_cuts"])<1e-5
    assert max(map(abs,result[-1]["horizon"][2]))>1e-5
    return dict(scope="physical retarded master fields of single RN exterior; no reconstructed FGM seam",
                rows=result,neutral_q_zero_electromagnetic_max=float(np.max(abs(h[:,1]))))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n","utf-8")
