"""Causal, linear two-mouth JT/Abel benchmark on one positive optical loop."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import NamedTuple

import numpy as np

from fermion_forcing import envelope, quadrature, rn_span
from shell_front import lapse


PI=math.pi


class Sources(NamedTuple):
    lamb: np.ndarray       # both tube clock rates, evaluated now
    lamb2: np.ndarray      # their second derivatives, same time
    h: np.ndarray          # exterior delays, indexed by departure, toward each mouth
    h1: np.ndarray         # first derivative of h
    h3: np.ndarray         # third derivative of h
    jt: np.ndarray         # direct JT balance source, independent input


class Trace(NamedTuple):
    t: np.ndarray
    y: np.ndarray          # (time, mouth, state), state = a, a', a'', v, integrated lambda
    stress: np.ndarray
    common: np.ndarray     # both directions, read on mouth 1
    proper: np.ndarray     # above plus the same tube's clock integral
    charges: tuple[float,float]


def circuit(delta_units):
    if not isinstance(delta_units,int) or not 0<=delta_units<7:
        raise ValueError("one supported loop needs 0 <= Delta < pi in sevenths of pi")
    delta=PI*delta_units/7
    p=PI+delta
    b=(2*PI/p)**2
    return delta,p,b,2/(b-1)


def steps(delta_units,refinement,stop,d,source):
    """Trapezoidal method of steps with delays exactly at grid nodes and zero prehistory."""
    delta,p,b,k=circuit(delta_units)
    if not isinstance(refinement,int) or refinement<1 or not math.isfinite(stop) or stop<=p:
        raise ValueError("need positive refinement and enough time for the return")
    d=np.asarray(d,dtype=float)
    if d.shape!=(2,) or not np.all(d>0) or abs(d.sum()-2)>1e-13:
        raise ValueError("expected two positive normalized equilibrium slopes")
    dt=PI/(7*refinement)
    D,A=delta_units*refinement,7*refinement
    N=A+D
    t=dt*np.arange(math.ceil(stop/dt)+1)
    src=source(dt*np.arange(-N,len(t)),b)
    if any(np.shape(row)!=(len(t)+N,2) or not np.all(np.isfinite(row)) for row in src):
        raise ValueError("sources must be finite (time, mouth) tables")
    if any(np.any(x[:N]) for x in (src.lamb,src.lamb2,src.jt)):
        raise ValueError("local rates and sources must vanish before t=0")
    if any(np.any(x[:N-D]) for x in (src.h,src.h1,src.h3)):
        raise ValueError("changed exterior flight cannot complete before t=0")
    y=np.zeros((len(t)+N,2,5))
    r=np.zeros((len(t)+N,2))
    load=np.zeros((len(t)+N,2,5))
    delayed_lamb=src.lamb2+b*src.lamb
    opt=src.h3+b*src.h1
    load[N:,:,3]=-src.lamb[N:]
    load[N:,:,4]=src.lamb[N:]
    local=np.zeros((10,10))
    for i in (0,1):
        j=1-i
        a=5*i
        local[a,a+1]=local[a+1,a+2]=1
        local[a+2,a+1]=-1
        local[a+3,a]=-1/d[i]
        local[a+2,a]=-k*b/(PI*d[i])
        local[a+2,a+2]=-k/(PI*d[i])
        if not D:
            local[a+2,5*j]=k*b/(PI*d[j])
            local[a+2,5*j+2]=k/(PI*d[j])
    half=np.eye(10)+dt*local/2
    advance=np.linalg.solve(np.eye(10)-dt*local/2,np.column_stack((half,np.eye(10)*dt/2)))
    matrix,weight=advance[:,:10],advance[:,10:]
    for q in range(N,len(y)):
        past=r[q-N]+delayed_lamb[q-D,::-1]-delayed_lamb[q]-opt[q-D]
        if D:
            back=y[q-D]
            past=past+((back[:,2]+b*back[:,0])/d)[::-1]
        load[q,:,2]=(src.jt[q]+k*(past-r[q-A,::-1]))/PI
        if q>N:
            y[q]=(matrix@y[q-1].ravel()+weight@(load[q-1]+load[q]).ravel()).reshape(2,5)
        current=(y[q,:,2]+b*y[q,:,0])/d
        r[q]=past-current+(current[::-1] if not D else 0)
    y,r=y[N:],r[N:]
    n=len(t)-N
    v=y[:,:,3]
    h=src.h[N:]
    common=np.column_stack((v[A:A+n,1]-v[:n,0]+h[A:A+n,0],
                            h[:n,1]+v[N:,0]-v[D:D+n,1]))
    proper=common+(y[N:,0,4]-y[:n,0,4])[:,None]

    def integral(f):
        return np.r_[0,dt*np.cumsum((f[1:]+f[:-1])/2)]

    def charge(sign):
        a=(y[:,0]+sign*y[:,1])/2
        state=(r[:,0]+sign*r[:,1])/2
        j=(src.jt[N:,0]+sign*src.jt[N:,1])/2
        phase=np.exp(-1j*t) if sign<0 else 1
        memory=integral(phase*state)
        memory[A:]-=memory[:-A].copy()
        diff=PI*phase*(a[:,2]+(1j*a[:,1] if sign<0 else a[:,0]))-k*memory-integral(phase*j)
        return float(np.max(np.abs(diff)))

    return Trace(t,y,r,common,proper,(charge(1),charge(-1)))


class ShellSource(NamedTuple):
    ell: float
    inner: float
    outer: float
    end: float
    rate: float
    omega: float
    slopes: tuple[float,float]

    @property
    def rise(self):
        return 2*PI/self.omega

    def inputs(self,t,b):
        delta=circuit(3)[0]
        L=self.inner
        xs,ws=quadrature(8)

        def carrier(x,n):
            result=np.zeros_like(x)
            for j in range(n+1):
                env=envelope(x,self.rise,j)-envelope(x-self.rise,self.rise,j)
                result+=math.comb(n,j)*env*self.omega**(n-j)*np.cos(self.omega*x+(n-j)*PI/2)
            return result

        def trip(n):
            first=self.end*carrier(t+delta-L,n)
            second=self.end*carrier(t+L,n)
            for x,w in zip(xs,ws):
                dt=L*(1+x)/2
                first-=self.rate*L/2*w*carrier(t+delta-L+dt,n)
                second-=self.rate*L/2*w*carrier(t+dt,n)
            return np.column_stack((first,second))

        z=np.zeros_like(t)
        return Sources(np.column_stack((self.rate*carrier(t,0),z)),
                       np.column_stack((self.rate*carrier(t,2),z)),
                       trip(0),trip(1),trip(3),np.zeros((len(t),2)))


def shell_source():
    m,q,dm,R,a,outer,amplitude=1,1,.01,1e10,100,2e10,1e8
    fm,fp=lapse(m,q,R),lapse(m+dm,q,R)
    alpha=math.sqrt(fp/fm)
    ell=1e12/circuit(3)[0]
    C=-2*dm/(R*fm*fp*(1+alpha))
    rate=amplitude*dm*(1-(q/R)**2)/(R*R*fm*fp)
    return ShellSource(ell,rn_span(m,q,a,R)/(alpha*ell),rn_span(m+dm,q,R,outer)/ell,
                       amplitude*C/ell,rate,ell*1.0025e-15,
                       (2/(1+alpha),2*alpha/(1+alpha)))


def harmonic(delta_units,d,s,lamb,h,jt=(0,0)):
    """Continuous transform solution, conditioned in even/odd coordinates."""
    delta,p,b,k=circuit(delta_units)
    E,Q=np.exp(-delta*s),np.exp(-PI*s)
    em,qm=-np.expm1(-delta*s),-np.expm1(-PI*s)
    T=-s*(s*s+b)/np.expm1(-p*s)
    A=PI*s*(s*s+1)
    u=(d[0]-d[1])/2

    def modes(z):
        z=np.asarray(z)
        return (z[...,0]+z[...,1])/2,(z[...,0]-z[...,1])/2

    lamb=np.asarray(lamb)
    h=np.asarray(h)
    le,lo=modes(lamb)
    he,ho=modes(h)
    je,jo=modes(jt)
    H=k*T
    g0,g1,g2=A/s+H*(em/s)*(qm/s),A*u,s*A+H*(1+E)*(1+Q)
    rhs0=(-je+H*E*qm*he-A*(le+u*lo))/s
    rhs1=-jo+H*E*(1+Q)*ho-A*(lo+u*le)
    inv=g0*g2-g1*g1
    ve_s,vo=(g2*rhs0-g1*rhs1)/inv,(g0*rhs1-g1*rhs0)/inv
    ve=ve_s/s
    v=np.stack((ve+vo,ve-vo),axis=-1)
    a=-np.asarray(d)*(np.asarray(s)[...,None]*v+lamb)
    re,ro=T*((em/s)*ve_s-E*he),T*((1+E)*vo-E*ho)
    stress=np.stack((re+ro,re-ro),axis=-1)
    x=np.expm1(PI*s)/s*ve_s
    y=(1+1/Q)*vo
    common=np.stack((x-y+h[...,0]/Q,(x+y)/E+h[...,1]),axis=-1)
    correct=(le+lo)*np.expm1(p*s)/s
    proper=common+np.asarray(correct)[...,None]
    return common,proper,stress,v,a


def harmonic_shell(src,s,jt=(0,0)):
    off=circuit(3)[0]-src.inner
    integral=np.expm1(s*src.inner)/s
    h=np.stack((np.exp(s*off)*(src.end-src.rate*integral),
                src.end*np.exp(s*src.inner)-src.rate*integral),axis=-1)
    return harmonic(3,src.slopes,s,np.array([src.rate,0]),h,jt)


def invert(dt,n,gamma_period,stop,carrier,gain):
    """Damped FFT quadrature on Re(s)>0, retaining only the early observation window."""
    if not (dt>0 and n>=16 and gamma_period>0 and stop>0):
        raise ValueError("expected positive time grid, damping and observation window")
    t=dt*np.arange(n)
    gamma=gamma_period/(n*dt)
    size=math.floor(stop/dt)+1
    if size>=n//3:
        raise ValueError("need padding of more than three times the observation window")
    s=gamma+2j*PI*np.fft.rfftfreq(n,dt)
    source=np.fft.rfft(np.exp(-gamma*t)*carrier(t))
    response=np.fft.irfft(source[:,None]*gain(s),n=n,axis=0)[:size]
    return t[:size],response*np.exp(gamma*t[:size,None])


def shell_inversion(src,dt,n,gamma,start,stop):
    P=circuit(3)[1]

    def wave(t):
        t=t-start
        return (envelope(t,src.rise)-envelope(t-src.rise,src.rise))*np.cos(src.omega*t)

    def response(s):
        c,p,r,v,a=harmonic_shell(src,s)
        # The probe is indexed by receipt, not by the launch labels of its return formula.
        back=np.exp(-P*s)[:,None]
        return np.column_stack((c*back,p*back,r,v,a))

    return invert(dt,n,gamma,stop,wave,response)


def discrete_false_root(refinement):
    """Locate an odd-sector false growing mode of the trapezoidal scheme."""
    delta,p,b,k=circuit(3)
    h=PI/(7*refinement)

    def f(s,discrete):
        d=2*np.tanh(s*h/2)/h if discrete else s
        return PI*d*(d*d+1)*(-np.expm1(-p*s))+k*(d*d+b)*(1+np.exp(-PI*s))*(1+np.exp(-delta*s))

    s=h*.18+1j
    for _ in range(16):
        eps=1e-6
        s-=f(s,True)/((f(s+eps,True)-f(s-eps,True))/(2*eps))
    return {"real":float(s.real),"imag":float(s.imag),"discrete_residual":float(abs(f(s,True))),
            "continuous_residual":float(abs(f(s,False)))}


def run():
    src=shell_source()
    start=30*PI
    stop=start+2*src.rise+15*PI
    configs=((.6,2**17,26),(.3,2**18,26),(.3,2**19,30),(.3,2**18,33))
    cases=[shell_inversion(src,*cfg,start,stop) for cfg in configs]
    t,x=cases[2]
    sample=np.unique(np.linspace(0,len(t)-1,129).astype(int))
    p=circuit(3)[1]
    common,proper,stress,*_=harmonic_shell(src,1j*src.omega)
    cJ,*_=harmonic(3,src.slopes,1j*src.omega,np.zeros(2),np.zeros(2),np.ones(2))
    x0=cases[0][1]
    aligned=[(x0,x[::2]),(cases[1][1],x),(cases[3][1],x)]
    return {
        "scope":"finite-pulse linear JT/Abel; one RN-derived timing patch, J=0 proxy, no matched 4D source",
        "baseline_loop":p,"ell":src.ell,"delta":circuit(3)[0],"inner":src.inner,"outer_patch":src.outer,
        "common_clock_frequency":src.omega,"drive_rise_time":src.rise,
        "max_rate_amplitude":src.rate,"end_delay_amplitude":src.end,
        "direction_order":["throat first","exterior first"],
        "peak_proper_lap_change":np.max(np.abs(x[:,2:4]),axis=0).tolist(),
        "min_proper_lap_change":np.min(x[:,2:4],axis=0).tolist(),
        "min_full_proper_lap":(p+np.min(x[:,2:4],axis=0)).tolist(),
        "shortening_fraction_of_baseline":(-np.min(x[:,2:4],axis=0)/p).tolist(),
        "max_proper_lap_change":np.max(x[:,2:4],axis=0).tolist(),
        "peak_common_lap_change":np.max(np.abs(x[:,:2]),axis=0).tolist(),
        "peak_coordinate_map_change":float(np.max(np.abs(x[:,6:8]))),
        "peak_slope_change":float(np.max(np.abs(x[:,8:]))),
        "peak_projective_connection_change":float(np.max(np.abs(x[:,4:6]))),
        "max_pre_drive_receipt_leakage":float(np.max(np.abs(x[t<start,:4]))),
        "grid_observations":len(t),"pulse_start":start,
        "inversion_configs_dt_N_gammaT":configs,
        "max_convergence_disagreement_common_and_proper":[
            np.max(np.abs(a[:min(len(a),len(b)),:4]-b[:min(len(a),len(b)),:4]),axis=0).tolist()
            for a,b in aligned],
        "harmonic_independent_amplitudes":{"common":np.abs(common).tolist(),"proper":np.abs(proper).tolist(),
                                          "stress":np.abs(stress).tolist(),
                                          "even_j_amplitude_for_matching_common_timing":float(abs(common[0]/cJ[0]))},
        "rejected_trapezoid_odd_roots":{str(n):discrete_false_root(n) for n in (2,4,8,16)},
        "sample":{"receipt_t":t[sample].tolist(),"proper":x[sample,2:4].tolist(),
                  "common":x[sample,:2].tolist()},
    }


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    result=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(result,encoding="utf-8",newline="\n")
    print(result,end="")
