"""Axisymmetric Weyl exterior in bispherical coordinates, with open ports and far absorption."""
import argparse
import json
import math
from pathlib import Path

import numpy as np


def merge_octaves(limit,segments,far,extent):
    x=np.linspace(0,limit,segments+1)
    if far:
        j=max(3,math.ceil(math.log2(8*extent)))
        extra=[np.linspace(2.**(-k-1),2.**(-k),far+1) for k in range(2,j+1)]
        extra.append(np.linspace(0,2.**(-j-1),far+1))
        # Avoid almost coincident interfaces from round-off in the shared grids.
        x=np.unique(np.round(np.r_[x,*extra],14))
    return x


def geometry(x,theta):
    """d=1; h is the spatial conformal scale, R is distance from midpoint."""
    D=2*(np.sinh(x/2)**2+np.sin(theta/2)**2)
    return .5/D, .5*np.sqrt(np.maximum(0.,(np.cosh(x)+np.cos(theta))/D))


def primitive(x,theta,q,m):
    """Integral of (m-A_phi)/sin(theta), where A_phi(π)=q and A_phi(0)=0."""
    c=np.cos(theta/2); a=np.cosh(x/2)
    return m*np.log(np.tan(theta/2))+q*np.log(c/(a+np.hypot(np.sinh(x/2),np.sin(theta/2))))


def links(x,theta,h,q,m):
    # Exponential fitting implements exactly the transverse zero mode, including at the two polar endpoints.
    f=primitive(x,theta,q,m);G=np.diff(f,axis=-1);u=abs(G)
    p=np.divide(u,-np.expm1(-u),out=np.ones_like(u),where=u>0)/h
    a=p*np.exp(-np.maximum(G,0));b=p*np.exp(np.minimum(G,0))
    return -b,a


def prepare(q,m,n=48,nx=192,b=4.,r_cap=6.,absorb=2.,far=0):
    if not math.isfinite(m) or not (q==int(q) and q>=1 and .5<=m<=q-.5 and m%1==.5):
        raise ValueError("integer q with 1/2 ≤ half-integer m ≤ q−1/2 required")
    if not (n>=8 and nx>=12 and nx%2==0 and b>=2 and r_cap>1 and absorb>=0 and far>=0):
        raise ValueError("invalid resolution, ports or far absorber")
    theta_edges=merge_octaves(math.pi,n,far,r_cap)
    theta=(theta_edges[:-1]+theta_edges[1:])/2
    theta_v=theta_edges[1:-1];hu=np.diff(theta_edges);hv=np.diff(theta)
    n=len(theta)
    xp=merge_octaves(b,nx//2,far,r_cap); x_faces=np.r_[-xp[:0:-1],xp]
    nx=len(x_faces)-1; dx=np.diff(x_faces)[:,None]
    x=((x_faces[:-1]+x_faces[1:])/2)[:,None]
    weights=(np.sqrt(hv/hu[:-1]),np.sqrt(hv/hu[1:]))
    def mat(x):return tuple(v*w for v,w in zip(links(x,theta,hv,q,m),weights))
    a,c=mat(x)
    Q=np.zeros((n-1,n));i=np.arange(n-1)
    Q[i,i],Q[i,i+1]=mat(b)
    u,g,vt=np.linalg.svd(Q,full_matrices=True)
    z=vt[-1].copy()
    # Align the real chiral bases identically at both mouths (not a loop-holonomy choice).
    f=primitive(b,theta,q,m)
    z*=np.sign(z @ np.exp(f-np.max(f)))
    V=vt[:-1]
    theta_both=np.r_[theta,theta_v]
    hfield,R=geometry(x,theta_both)
    cap=absorb/r_cap*np.maximum(R/r_cap-1,0)**2
    return dict(q=q,m=m,n=n,nx=nx,b=b,r_cap=r_cap,absorb=absorb,far=far,dx=dx,
                coupling=(a,c),u=u,V=V,g=g,z=z,hfield=hfield,cap=cap,h_lead=math.exp(-b),
                min_gap=math.tanh(b/2),lead_links=mat(b),theta_edges=theta_edges)


def solve(p,E,uniform=False,ports=None):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu

    if not np.isfinite(E) or complex(E).imag<0: raise ValueError("require upper-half-plane or real energy")
    n,nx=p['n'],p['nx'];D=2*n-1; dx=p['dx'];g=p['g'];u,V,z=p['u'],p['V'],p['z']
    if ports is None:
        threshold=float(g.min()/p['h_lead'])
        if abs(complex(E).real*p['h_lead'])>=g.min():raise ValueError("tested only below first higher-mode port threshold")
        # Higher modes decay into constant single-slice collars. The upper chiral channel is one-way.
        w=E*p['h_lead']; root=np.sqrt((g*g-w*w).astype(complex))
        ratio_left=(root-1j*w)/g; ratio_right=(-root-1j*w)/g
    else:
        if uniform:raise ValueError("uniform control requires its own constant ports")
        u,V,z,reflection,through,threshold=ports
    h,cap=p['hfield'],p['cap'];a,c=p['coupling']
    if uniform:
        # Independent exact one-channel propagation control on a translationally invariant guide.
        a,c=p['lead_links']
        a=np.broadcast_to(a,(nx,n-1));c=np.broadcast_to(c,(nx,n-1))
        h=np.full_like(h,p['h_lead']);cap=np.zeros_like(cap)
    diagonal=1j*dx/2*(E+1j*cap)*h*np.r_[np.ones(n),-np.ones(n-1)]
    base=np.arange(nx)[:,None]*D
    inds=base+np.arange(D)
    br=[];bc=[];bv=[]
    def add(r,c,v):
        rr,cc,vv=np.broadcast_arrays(r,c,v)
        br.append(rr.ravel()); bc.append(cc.ravel()); bv.append(vv.ravel())
    add(inds,inds,-1-diagonal);add(inds,inds+D,1-diagonal)
    upper=base+np.arange(n-1); lower=upper+n
    for off,vals in [(upper,a),(upper+1,c)]:
        for shift in (0,D):
            add(off,lower+shift,-dx/2*vals);add(lower,off+shift,-dx/2*vals)
    end=nx*D
    source=np.c_[z[None,:],np.zeros((1,n-1))]
    if ports is None:
        B_left=np.r_[source,np.c_[-ratio_left[:,None]*V,u.T]]
        B_right=np.c_[-ratio_right[:,None]*V,u.T]
    else:
        # Collar orientation is right-mouth -> left-mouth, reverse of the exterior coordinate.
        B_left=np.r_[source,np.c_[V,-reflection[:,None]*u.T]]
        B_right=np.c_[reflection[:,None]*V,u.T]
        add(end+1+np.arange(n-1)[:,None],end+np.arange(n),-through[:,None]*V)
        add(end+n+np.arange(n-1)[:,None],n+np.arange(n-1),-through[:,None]*u.T)
    add(end+np.arange(n)[:,None],np.arange(D),B_left)
    add(end+n+np.arange(n-1)[:,None],end+np.arange(D),B_right)
    matrix=coo_matrix((np.concatenate(bv),(np.concatenate(br),np.concatenate(bc))),shape=(end+D,end+D)).tocsc()
    rhs=np.zeros(end+D,dtype=complex);rhs[end]=1.
    vals=splu(matrix).solve(rhs)
    err=float(np.max(abs(matrix@vals-rhs)))
    v=vals.reshape(nx+1,D)
    power=lambda x: np.sum(abs(x[:n])**2)-np.sum(abs(x[n:])**2)
    l,r=map(float,(power(v[0]),power(v[-1])))
    t=v[-1,:n]@z
    mid=abs((v[:-1]+v[1:])/2)**2
    removed=float(2*np.sum(dx*cap*h*mid))
    bulk_dwell=float(np.sum(dx*h*mid))
    gram=v[nx//2]@v[nx//2]
    details={}
    if ports is not None:
        # Bilinear reflector identity including higher-mode paths through the collar.
        gram-=through@((V@v[-1,:n])**2+(u.T@v[0,n:])**2)
        sink=(r-abs(t)**2)-(l-1)
        if sink < -2e-6 or (not complex(E).imag and abs(sink)>2e-6):
            raise ArithmeticError("finite collar current balance failed")
        details['collar_off_lll_absorption']=float(sink)
    mismatch=l-r-removed-2*complex(E).imag*bulk_dwell
    if err>2e-7 or abs(mismatch)>2e-6 or abs(t-gram)>2e-6:raise ArithmeticError("linear, reflection Gram or current-balance check failed")
    return dict(E=[float(complex(E).real),float(complex(E).imag)],amplitude=[float(t.real),float(t.imag)],
                returned=float(abs(t)**2),left_flux=l,right_flux=r,far_absorption=removed,
                bulk_dwell=bulk_dwell,flux_error=mismatch,linear_residual=err,
                threshold=threshold,euclidean_distance=p['min_gap'],
                midplane_gram_error=float(abs(t-gram)),
                boundary_evanescent_norm=[float(np.sum(abs(v[0])**2)-1),float(np.sum(abs(v[-1])**2)-abs(t)**2)],**details)


def passive_length_floor(d0_over_D):
    """Stationary T/D floor in the passive chiral seam with the MMP anomaly retained."""
    if not math.isfinite(d0_over_D) or d0_over_D<0:raise ValueError("nonnegative d0/D required")
    a,b=1.,3.+d0_over_D
    threshold=3*d0_over_D
    def f(y):return y*(4*(y/(y+1))**2-1)
    # f is strictly increasing for y>=1; b exceeds the required root.
    for _ in range(64):
        y=(a+b)/2
        if f(y)<threshold:a=y
        else:b=y
    return b


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k,t,d in [('q',int,16),('m',float,8.5),('n',int,48),('nx',int,192),('b',float,4.),
                  ('r-cap',float,6.),('absorb',float,2.),('far',int,0),('energy',complex,.35)]:
        p.add_argument('--'+k,type=t,default=d)
    p.add_argument('--output',type=Path);args=p.parse_args()
    geom={k:getattr(args,k) for k in ('q','m','n','nx','b','r_cap','absorb','far')}
    out=dict(inputs=geom,result=solve(prepare(**geom),args.energy))
    data=json.dumps(out,indent=2,allow_nan=False)+'\n'
    if args.output:args.output.write_bytes(data.encode())
    else:print(data,end='')
