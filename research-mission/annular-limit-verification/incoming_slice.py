"""Exact common spacelike slicing before the two pp packets overlap."""
from functools import lru_cache
from pathlib import Path
import json
import math
import sys

import numpy as np

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/"chronos/chronos_next_drive"))
sys.path.insert(0,str(here.parent/"annular-ricci-verification"))
from annular_gh import ANNULUS, annular_coefficients, fields, quadrature
from annular_2pm import pulse
from direct_ref import pulse_jet

w,R,eta0,_=ANNULUS
_,_,_,m2,m0,_=annular_coefficients()
upper=math.exp(-4)*((R+w)**2-R**2)/2
A=16*math.pi*m0*upper
base=4*math.pi*m2*upper+abs(eta0)*math.exp(-8)
nodes,weights=quadrature(96)


@lru_cache(maxsize=4096)
def primitive(s):
    if s<=0: return 0.
    if s>=1: return 1.
    return float(s*(pulse(s*nodes)@weights))


def lam(x,y,eps):
    L=max(R,eps*A)
    r2=x*x+y*y
    l=eps*(A*math.log(L/R)+base)+.5*eps*A*math.log1p(r2/(L*L))
    return l,eps*A*np.array([x,y])/(L*L+r2)


def forward(u,l): return u+l*primitive(u)


def invert(s,l):
    if s<=0: return s
    if s>=1+l: return s-l
    a,b=max(0.,s-l),min(1.,s)
    u=.5*(a+b)
    for _ in range(80):
        err=forward(u,l)-s
        if abs(err)<4e-15*(1+s): return u
        if err>0: b=u
        else: a=u
        trial=u-err/(1+l*pulse(u))
        u=trial if a<trial<b else .5*(a+b)
    raise RuntimeError("monotone null map did not invert")


@lru_cache(maxsize=4096)
def state(X,eps,sign,jet=False):
    T,Z,x,y=X
    l,dl=lam(x,y,eps)
    u,v=(invert(s,l) for s in ((T-Z)/2,(T+Z)/2))
    assert min(u,v)<=0, "outside exact single-packet region"
    f,g=float(pulse(u)),float(pulse(v))
    p=fields(np.asarray(x),np.asarray(y),sign)
    assert l+eps*p[0]>=0
    H,K=eps*p[0]*np.array([f,g])
    metric=np.array([[H,-.5,0.,0.],[-.5,K,0.,0.],[0.,0.,1.,0.],[0.,0.,0.,1.]])
    J=np.eye(4)
    J[0]=np.r_[.5,-.5,-primitive(u)*dl]/(1+l*f)
    J[1]=np.r_[.5,.5,-primitive(v)*dl]/(1+l*g)
    pull=J.T@metric@J
    rhs=eps*p[6]*(f*np.outer(J[0],J[0])+g*np.outer(J[1],J[1]))
    chart=(-1-H-K,np.linalg.inv(pull)[0,0],float(np.min(np.linalg.eigvalsh(pull[1:,1:]))))
    invariant=(dl@dl)*(primitive(u)+primitive(v))**2-4*((1+l*f)*(1+l*g)+H*(1+l*g)**2+K*(1+l*f)**2)
    assert math.isclose(chart[1],invariant,rel_tol=2e-12,abs_tol=1e-12)
    if not jet: return pull,rhs,chart

    xy=np.array([x,y]);L=max(R,eps*A);q=L*L+xy@xy
    d2lam=eps*A*(np.eye(2)/q-2*np.outer(xy,xy)/(q*q))
    Hx=np.zeros((4,4,4));oldD=np.zeros_like(Hx)
    for a,s in enumerate((u,v)):
        fs,fp,_=pulse_jet(np.asarray(s))
        hess=np.zeros((4,4));hess[a,a]=l*fp
        hess[a,2:]=hess[2:,a]=dl*fs
        hess[2:,2:]=d2lam*primitive(s)
        Hx[0]+=hess;Hx[1]+=(2*a-1)*hess
        oldD[a,a,a]=eps*p[0]*fp;oldD[2:,a,a]=eps*p[1:3]*fs
    dJ=-np.einsum('mr,rjk,jb,kc->mbc',J,Hx,J,J)
    part=np.einsum('mba,mn,nc->abc',dJ,metric,J)
    derivative=part+part.transpose(0,2,1)+np.einsum('ra,mb,nc,rmn->abc',J,J,J,oldD)
    lo=.5*(derivative.transpose(2,0,1)+derivative.transpose(2,1,0)-derivative)
    inv=np.linalg.inv(pull)
    H_lower=-np.einsum('bc,abc->a',inv,lo)
    active=[J[a].tolist() for a,b in enumerate((f,g)) if b>0]
    for k in active: assert abs(np.dot(k,inv@k))<1e-11
    return dict(metric=pull.tolist(),derivative=derivative.tolist(),stress=rhs.tolist(),
                H_lower=H_lower.tolist(),active_optical_covectors=active)


def constraints(X,eps,sign,h):
    # Independent Einstein tensor by finite difference of the pulled-back metric.
    shifts=np.eye(4)*h
    def derivative(fn,q,i):
        return sum(c*fn(tuple(q+j*shifts[i])) for j,c in ((-2,1),(-1,-8),(1,8),(2,-1)))/(12*h)
    def metric(q): return state(q,eps,sign)[0]
    @lru_cache(maxsize=None)
    def christoffel(q):
        d=np.array([derivative(metric,np.asarray(q),i) for i in range(4)])
        lo=.5*(d.transpose(2,0,1)+d.transpose(2,1,0)-d)
        return np.einsum('ij,jab->iab',np.linalg.inv(metric(q)),lo)
    q=np.array(X)
    c=christoffel(tuple(q));d=np.array([derivative(christoffel,q,i) for i in range(4)])
    Ric=(np.einsum('iiab->ab',d)-np.einsum('biai->ab',d)
         +np.einsum('iij,jab->ab',c,c)-np.einsum('ibj,jai->ab',c,c))
    metric_at,stress,_=state(X,eps,sign)
    inv=np.linalg.inv(metric_at)
    G=Ric-.5*metric_at*np.sum(inv*Ric)
    normal=-inv[:,0]/math.sqrt(-inv[0,0])
    residual=G-8*math.pi*stress
    return [float(abs(normal@residual@normal)),float(np.linalg.norm((residual@normal)[1:]))],-np.einsum('bc,abc->a',inv,c)


def report():
    snapshots=[]
    for sign in (-1,1):
        for x,y in ((0.,0.),(2.4,.1),(4.,4.),(10.,0.),(100.,20.),(1e4,3e3)):
            l,_=lam(x,y,.03)
            for orient in (-1,1):
                X=(0.,orient*2*forward(.5,l),x,y)
                _,_,(old,new,spatial)=state(X,.03,sign)
                assert new<=-3.75 and spatial>0
                snapshots.append(dict(polarity=sign,point=X,old_gtt_inverse=old,new_gTT_inverse=new,min_new_spatial_eigenvalue=spatial))
    assert any(a['old_gtt_inverse']>0 for a in snapshots)
    samples=[]
    for x,y,sign,o in ((2.4,.1,1,-1),(2.51,.22,-1,1),(10.,0.,1,1)):
        l,_=lam(x,y,.03)
        X=(0.,o*2*forward(.5,l),x,y)
        data=[constraints(X,.03,sign,h) for h in (.012,.006,.003)]
        e=np.array([s[0] for s in data])
        # Vacuum samples can be at the double-precision second-derivative noise floor.
        assert np.max(e[-1])<2e-6 and np.max(e[-1])<max(np.max(e[0])/4,2e-9),e
        incoming=state(X,.03,sign,True)
        dh=.003*np.eye(4)
        check=np.array([(state(tuple(np.array(X)-2*a),.03,sign)[0]-8*state(tuple(np.array(X)-a),.03,sign)[0]
            +8*state(tuple(np.array(X)+a),.03,sign)[0]-state(tuple(np.array(X)+2*a),.03,sign)[0])/(12*.003) for a in dh])
        first_error=float(np.max(abs(check-incoming['derivative'])))
        box_error=float(np.max(abs(np.linalg.solve(incoming['metric'],incoming['H_lower'])-data[-1][1])))
        assert first_error<1e-7 and box_error<1e-7,(first_error,box_error)
        samples.append(dict(point=X,polarity=sign,steps=[.012,.006,.003],normal_energy_and_momentum_residual=e.tolist(),
                            coordinate_box=data[-1][1].tolist(),analytic_seed=incoming,
                            first_derivative_fd_error=first_error,coordinate_box_fd_error=box_error))
    print('exact incoming chart tests:',len(snapshots),'old t fails at',sum(p['old_gtt_inverse']>=0 for p in snapshots))
    print('max new g^TT:',max(p['new_gTT_inverse'] for p in snapshots),'min spatial eigenvalue:',min(p['min_new_spatial_eigenvalue'] for p in snapshots))
    for d in samples:
        print('constraints at',d['point'],'errors:',d['normal_energy_and_momentum_residual'],'coordinate Box:',d['coordinate_box'])
        print('analytic seed checks derivative and gauge source:',d['first_derivative_fd_error'],d['coordinate_box_fd_error'])
    return dict(eps=.03,timelike_norm_upper_bound=-3.75,snapshots=snapshots,constraint_controls=samples,
                overlap_extension="NOT_SPECIFIED",earlier_bit="NOT_DEMONSTRATED")


if __name__=='__main__':
    out=Path(__file__).with_suffix('.json')
    out.write_text(json.dumps(report(),indent=2,allow_nan=False)+'\n',encoding='utf-8')
