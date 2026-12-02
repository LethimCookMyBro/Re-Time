"""Spin-retaining transverse Dirac benchmark for the MMP exterior between mouths."""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np


def setup(q,m,z):
    if (q<2 or int(q)!=q or m%1!=.5 or not .5<m<q or not abs(z)<.5):
        raise ValueError("use integer flux, normalizable half-integer m and |z/d|<1/2")
    return .5+z,.5-z,math.log(.5*math.sqrt((q/m)**2-1))


def logprob(q,m,x,z):
    a,b,_=setup(q,m,z);r=np.exp(x) # d=1
    return (1-2*m)*x-q*(np.arcsinh(a/r)+np.arcsinh(b/r))


@lru_cache(maxsize=4)
def rule(n):
    return np.polynomial.legendre.leggauss(n)


def slice_metric(q,m,z,n=512):
    a,b,c=setup(q,m,z)
    l,r=c-24,c+24
    for _ in range(60):
        x=(l+r)/2;rad=math.exp(x)
        if q*(a/math.hypot(rad,a)+b/math.hypot(rad,b))>2*m-1:l=x
        else:r=x
    c=(l+r)/2;rad=math.exp(c)
    scale=1/math.sqrt(q*rad*rad*(a/math.hypot(rad,a)**3+b/math.hypot(rad,b)**3))
    v,w=rule(n//8)
    edges=c+np.clip(np.array([-24/scale,-16,-8,-3,0,3,8,16,24/scale])*scale,-24,24)
    h=np.diff(edges)/2
    x=(edges[:-1,None]+h[:,None]*(1+v)).ravel()
    w=(h[:,None]*w).ravel()
    f=logprob(q,m,x,z);f0=float(max(f))
    def probability(f):
        v=np.exp(f);return v/np.sum(w*v)
    P=probability(f-f0)
    rad=np.exp(x)
    deriv=q/2*(1/np.hypot(rad,b)-1/np.hypot(rad,a))
    mean=w@(P*deriv);g=w@(P*(deriv-mean)**2)
    # Symmetric step: overlap agrees through O(dz²) with the projector metric.
    dt=2e-5;g0=logprob(q,m,x,z-dt/2);g1=logprob(q,m,x,z+dt/2)
    ov=w@np.sqrt(probability(g0-max(g0))*probability(g1-max(g1)))
    return float(g),float((1-ov**2)/dt**2)


def beta_survival(a,b,x):
    if x<=0:return 1.
    if x>=1:return 0.
    if x<a/(a+b):return 1-beta_survival(b,a,1-x)
    terms=[math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b+1)+(a-1)*math.log(x)+b*math.log1p(-x)]
    # Survival of Beta(a,b) equals the binomial lower tail for a-1 successes.
    for k in range(a-1,0,-1):
        terms.append(terms[-1]+math.log(k/(a+b-k))+math.log1p(-x)-math.log(x))
    z=max(terms)
    return math.exp(z)*math.fsum(math.exp(t-z) for t in terms)


def outside(q,m,R):
    setup(q,m,0.)
    if not R>0 or not math.isfinite(R):raise ValueError("positive cutoff radius required")
    x=(R/(math.hypot(R,.5)+.5))**2
    a,b=int(q-m+.5),int(2*m-1)
    return (beta_survival(a,b,x)+a/(a+b)*beta_survival(a+1,b,x))/(1+a/(a+b))


def run():
    # Independent finite-difference zero-mode residual at z=0 and at z=.4.
    for q,m in [(2,1.5),(36,8.5),(4096,1000.5)]:
        for z in [0.,.4]:
            a,b,x=setup(q,m,z); eps=2e-5;rho=math.exp(x)
            h=(logprob(q,m,x+eps,z)-logprob(q,m,x-eps,z))/(2*eps)
            target=1-2*m+q*(a/math.hypot(rho,a)+b/math.hypot(rho,b))
            assert abs(h-target)<2e-6
    assert abs(beta_survival(1,1,.3)-.7)<5e-15
    surveys=[]
    for q in (36,512,4096):
        for m in (1.5,3.5,q//4+.5,q//2+.5,q-.5):
            ap=math.exp(setup(q,m,0.)[2])
            power=[outside(q,m,r) for r in (5.,20.,float(q))]
            assert all(0<=p<=1 for p in power) and power[0]>=power[1]>=power[2]
            gs=[]
            for z in (0.,.25,.4):
                g,gfd=slice_metric(q,m,z)
                g2,_=slice_metric(q,m,z,256)
                assert abs(g-g2)<2e-6*(1+g) and abs(g-gfd)<3e-5*(1+g)
                gs.append([z,g,gfd])
            nu=m/q
            surveys.append(dict(q=q,m=m,flux_fraction_m_over_q=nu,guiding_radius_midplane_over_d=ap,
                                magnetic_length_over_curvature_radius_midplane=3*math.sqrt((1-nu*nu)/(q*nu)),
                                transverse_probability_outside_midplane_R_over_d_5_20_q=power,projector_metric=gs))
    losses=[]
    for q in (36,512,4096):
        tail=math.fsum(outside(q,k+.5,20.) for k in range(1,q))
        losses.append(dict(q=q,R_over_d=20.,missing_projector_trace=tail,missing_fraction=tail/(q-1)))
    return dict(model="Opposite point-monopole background with d=1, no gravitational redshift; exact transverse zero-mode on each frozen axial slice |z|<1/2.",
                normalizable_modes="q-1 per Weyl field at a frozen interior slice (m=3/2,...,q-1/2), Aharonov-Casher integer-flux control.",
                caution="No gap to the transverse continuum. Norms and projector derivatives are not a return probability. No handling of RN collar matching or the axial scattering at infinity.",
                rows=surveys,midplane_projector_trace_outside_cutoff=losses)


if __name__=='__main__':
    j=run();p=Path(__file__).with_name('magnetic-slice-results.json')
    p.write_bytes((json.dumps(j,indent=2,allow_nan=False)+'\n').encode())
    print('Verified',len(j['rows']),'transverse-slice profiles; no return probability inferred.')
