"""Axisymmetric scalar Fermi-mode audit with a converged exterior transfer residue."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fermi_null import PUBLISHED, WIDE, scalar_mode_bracket
from ori_ltb import quadrature


def coefficient(r,z,params):
    if params is None:
        return r+0*z,1.+0*r+0*z
    a,b=params
    x=np.clip((.8-np.hypot(r-1.,z))/.2,0.,1.)
    y=1-x
    X=x**4*(35*y**3+21*x*y*y+7*x*x*y+x**3)
    u=1-X
    d=r*u*u+a*b*X*X
    return d,(r*r*u*u-a*a*X*X)/(d*d)


def faces(n,box):
    if not (n>=8 and 2.4<=box<=32):
        raise ValueError("need a resolved grid and exterior boundary past the detector")
    inner=np.linspace(0.,2.2,n+1)
    growth=1.12
    cells=math.ceil(math.log1p((box-2.2)*(growth-1)/(2.2/n))/math.log(growth))
    shell=np.expm1(np.arange(1,cells+1)*math.log(growth))
    return np.r_[inner,2.2+(box-2.2)*shell/shell[-1]]


def dot(x,y):
    return float(np.sum(x*y))


class Grid:
    def __init__(self,n,box,params):
        self.n,self.box,self.params=n,box,params
        e=faces(n,box)
        width=np.diff(e)
        r=(e[1:]+e[:-1])/2
        self.r,self.z=r[:,None],r[None,:]
        area=4*math.pi*width[:,None]*width[None,:]
        d,w=coefficient(self.r,self.z,params)
        self.mass=d*area
        self.signed=self.mass*w
        self.plus=np.maximum(self.signed,0)
        self.minus=np.maximum(-self.signed,0)
        gap=np.diff(r)
        self.rc=coefficient(e[1:-1,None],self.z,params)[0]*4*math.pi*width[None,:]/gap[:,None]
        self.zc=coefficient(self.r,e[None,1:-1],params)[0]*4*math.pi*width[:,None]/gap[None,:]
        self.diag=np.zeros_like(self.mass)
        self.diag[:-1]+=self.rc
        self.diag[1:]+=self.rc
        self.diag[:,:-1]+=self.zc
        self.diag[:,1:]+=self.zc
        # At r=0 the weighted flux vanishes; at z=0 the even mode reflects.
        self.diag[-1]+=4*math.pi*box*width/(box-r[-1])
        self.diag[:,-1]+=4*math.pi*r*width/(box-r[-1])
        self.red=np.indices(self.mass.shape).sum(axis=0)%2==0

    def neighbors(self,x):
        y=np.zeros_like(x)
        y[:-1]+=self.rc*x[1:]
        y[1:]+=self.rc*x[:-1]
        y[:,:-1]+=self.zc*x[:,1:]
        y[:,1:]+=self.zc*x[:,:-1]
        return y

    def solve(self,k,rhs,x0=None,full=False):
        # Symmetric red/black Gauss-Seidel plus conjugate gradients.
        g=1/(self.diag+k*k*(self.signed if full else self.plus))
        def apply(x):
            return x/g-self.neighbors(x)
        def pre(r):
            red=np.where(self.red,r*g,0.)
            black=np.where(self.red,0.,(r+self.neighbors(red))*g)
            return red+black+np.where(self.red,self.neighbors(black)*g,0.)
        x=np.zeros_like(rhs) if x0 is None else x0.copy()
        r=rhs-apply(x)
        eps2=4e-21*dot(rhs,rhs)
        if dot(r,r)<=eps2:
            return x,0
        d=pre(r)
        norm=dot(r,d)
        for it in range(1,1601):
            ad=apply(d)
            denom=dot(d,ad)
            if denom<=0:
                raise ArithmeticError("CG not positive below the first discrete pole")
            step=norm/denom
            x+=step*d
            r-=step*ad
            if dot(r,r)<=eps2:
                return x,it
            z=pre(r)
            nxt=dot(r,z)
            d=z+(nxt/norm)*d
            norm=nxt
        raise ArithmeticError("elliptic residual did not converge")

    def leading(self,k,q=None,u=None):
        # T = k² B_-^(1/2) (A + k² B_+)^-1 B_-^(1/2).
        b=np.sqrt(self.minus)
        if q is None:
            q=b/math.sqrt(dot(b,b))
        for n in range(160):
            u,it=self.solve(k,b*q,u)
            y=(k*k)*b*u
            eig=dot(q,y)
            err=math.sqrt(dot(y-eig*q,y-eig*q))
            if err<2e-9:
                return eig,q,u,err
            q=y/math.sqrt(dot(y,y))
        raise ArithmeticError("compact positive transfer eigenvector did not converge")

    def profile(self,r0,z0,radius):
        d=((self.r-r0)**2+(self.z-z0)**2)/radius**2
        p=np.exp(np.where(d<1.,-1/np.maximum(1-d,1e-9),-np.inf))
        norm=dot(self.mass,p*p)
        if not norm>0:
            raise ValueError("unresolved compact exterior source")
        return p/math.sqrt(norm)

    def crossing(self,verify_transfer=False):
        if self.params is None:
            return {"state":"FLAT_NO_NEGATIVE_W","compact_negative_cells":int(np.count_nonzero(self.minus))}
        lim=scalar_mode_bracket(self.params)
        lo=.9*lim["hardy_lower_kappa_R"]
        hi=1.1*lim["core_trial_upper_kappa_R"]
        low,q,u,_=self.leading(lo)
        high,_,_,_=self.leading(hi)
        if not low<1<high:
            raise ArithmeticError("first mode not bracketed")
        for _ in range(32):
            k=(lo+hi)/2
            lam,q,u,err=self.leading(k,q,u)
            if lam>1:
                hi=k
            else:
                lo=k
            if hi-lo<3e-8*lo:
                break
        k=(lo+hi)/2
        lam,q,u,err=self.leading(k,q,u)
        u=u/math.sqrt(dot(self.mass,u*u))
        slope=2*k*dot(self.signed,u*u)
        energ=k*k*self.signed*u
        res=(self.diag*u-self.neighbors(u))+energ
        s=self.profile(1.99,0.,.11)
        d=self.profile(1.99,.22,.11)
        src,det=dot(self.mass,s*u),dot(self.mass,d*u)
        out={"state":"FINITE_BOX_FIRST_CROSSING","n_inside_2p2":self.n,"box_R":self.box,
             "axis_halfplane_shape":list(u.shape),"kappa_R_over_c":k,"growth_time_c_over_R":1/k,
             "bracket":[lo,hi],"compact_operator_residual":err,
             "eigen_eq_rel_residual":math.sqrt(dot(res,res)/dot(energ,energ)),
             "mode_norm_L2_weight":dot(self.mass,u*u),"dH_dk_mode":slope,
             "source_mode_overlap":src,"detector_mode_overlap":det,
             "response_residue":-src*det/slope}
        if verify_transfer:
            traces=[]
            scales=(.99,.999,.9999,.99998) if self.params==WIDE else (.98,.99,.995)
            for scale in scales:
                s0=k*scale
                x,it=self.solve(s0,-self.mass*s,full=True)
                traces.append({"laplace_s":s0,"pole_scaled_transfer":(s0-k)*dot(self.mass,d*x),
                               "cg_iterations":it})
            out["forced_probe_below_first_pole"]=traces
        return out


def projected_pulses(k,overlap,times):
    """Exact projected mode via compact C-infinity pulse quadrature.
    Each recorded entry is plus-pulse minus minus-pulse, not full detector.
    """
    if k<=0:
        raise ValueError("need positive pole rate")
    u,w=quadrature(96)
    p=np.exp(-1/(u*(1-u)))
    norm=dot(w,p)
    out=[]
    for t in times:
        bounded=overlap/k*dot(w,p*np.exp(-k*np.abs(t-u)))/norm
        L=max(0,min(t,1))
        raw=L*u
        retarded=-2*L*overlap/k*dot(w,np.exp(-1/(np.maximum(raw*(1-raw),1e-200)))*
                                   np.sinh(k*(t-raw)))/norm if L else 0.
        out.append({"T":t,"future_and_past_bounded_delta_Q":bounded,
                    "zero_before_source_delta_Q":retarded})
    return out


def run():
    configs={}
    for name,params in (("wide",WIDE),("published",PUBLISHED)):
        cfg=[(40,4.),(80,6.),(140,6.),(140,10.)] if name=="wide" else [(60,4.),(100,4.),(180,4.)]
        runs=[Grid(n,b,params).crossing(i==len(cfg)-1) for i,(n,b) in enumerate(cfg)]
        fine=runs[-1]
        configs[name]={"a_b":params,"spectrum":runs,
                       "projected_pulse_differences":projected_pulses(
                           fine["kappa_R_over_c"],fine["source_mode_overlap"],(-4.,-1.,-.25,1.,2.,4.))}
    return {"model_scope":"axisymmetric test scalar, even in z, finite boxes, not full matter/receiver",
            "outer_smears":{"source_center_r_z":[1.99,0],"detector_center_r_abs_z":[1.99,.22],
                           "radius":.11,"profile_normalizations":"L2(w d3x) norm 1 each"},
            "flat_control":Grid(16,3.,None).crossing(),"fermi":configs}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(data,encoding="utf-8",newline="\n")
    print(data,end="")

