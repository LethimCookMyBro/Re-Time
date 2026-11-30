"""First-order NS conformal stress sourced by a moving RN shell leg; metric frozen elsewhere."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np

from shell_front import lapse


TAU=2*math.pi
B=TAU**2
RAMP=(0,0,0,0,35,-84,70,-20)


def envelope(x,rise,d=0):
    z=np.asarray(x)/rise
    coeff=np.polynomial.polynomial.polyder(RAMP,d)
    y=np.polynomial.polynomial.polyval(np.clip(z,0,1),coeff)/rise**d
    return np.where((z>0)&(z<1),y,(z>=1).astype(float) if d==0 else 0)


def carrier_stress(x,omega,rise):
    phase=omega*x
    e0,e1,e2,e3=(envelope(x,rise,n) for n in range(4))
    return (e3+(B-3*omega**2)*e1)*np.cos(phase)-(3*omega*e2+omega*(B-omega**2)*e0)*np.sin(phase)


def rn_span(m,q,lo,hi):
    """Sub/extremal outer-branch RN optical length without large-coordinate subtraction."""
    d=math.sqrt(m*m-q*q)
    gap=hi-lo
    if not d:
        return gap+2*m*math.log1p(gap/(lo-m))+m*m*gap/((lo-m)*(hi-m))
    rp,rm=m+d,m-d
    return gap+(rp*rp*math.log1p(gap/(lo-rp))-rm*rm*math.log1p(gap/(lo-rm)))/(2*d)


@dataclass(frozen=True)
class ShellLeg:
    inner: float
    outer: float
    endpoint: float
    clock: float

    @property
    def remainder(self):
        return 1-self.inner-self.outer

    def offsets(self,in_first):
        start=self.outer if in_first else self.remainder
        return start,start if in_first else start+self.inner

    def path(self,fn,x,in_first,n=8):
        start,cross=self.offsets(in_first)
        nodes,weights=quadrature(n)
        acc=self.endpoint*fn(x+cross)
        for node,weight in zip(nodes,weights):
            acc=acc-self.clock*self.inner/2*weight*fn(x+start+self.inner*(1+node)/2)
        return acc


@lru_cache(maxsize=None)
def quadrature(n):
    return np.polynomial.legendre.leggauss(n)


def source_case():
    m,q,dm,inner,R,out,period,amplitude,frequency=1,1,.01,100,1e10,2e10,3.35e12,1e8,1.0025e-15
    fm,fp=lapse(m,q,R),lapse(m+dm,q,R)
    alpha=math.sqrt(fp/fm)
    end=-2*dm/(R*fm*fp*(1+alpha))
    k=dm*(1-(q/R)**2)/(R*R*fm*fp)
    leg=ShellLeg(rn_span(m,q,inner,R)/(alpha*period),rn_span(m+dm,q,R,out)/period,
                 amplitude*end/period,amplitude*k)
    omega=frequency*period
    return leg,omega,TAU/omega


def retarded(x,leg,omega,rise,in_first,n=8):
    """delta T / |T_NS| at x=t/P, with zero perturbation before drive."""
    if x<=0:
        return 0.0
    origins=x-np.arange(1,math.floor(x)+2)
    source=leg.path(lambda y:carrier_stress(y,omega,rise),origins,in_first,n)
    return float(np.sum(source)/(2*math.pi**2))


def nonresonant_bound(leg,omega,rise):
    detuning=abs(math.sin(omega/2))
    if detuning<1e-14:
        raise ValueError("resonant carrier requires the finite-history formula")
    # Bounds on the integrals of |S^(n)| from differentiating 140*z^3*(1-z)^3.
    tv=1680/rise**3+3*abs(omega)*168/rise**2+abs(B-3*omega**2)*(35/8)/rise+abs(omega*(B-omega**2))
    return (abs(leg.endpoint)+abs(leg.clock)*leg.inner)*tv/(2*math.pi**2*detuning)


def exact_subharmonic_control(eps=.04):
    """Exact NS recurrence at x=.25+2*n for g=x+1+eps*S(x/.2)*sin(pi*(x-.25))."""
    omega=math.pi
    if not (0<eps*(omega+2.1875/.2)<1):
        raise ValueError("test map must be increasing and forward")
    a=eps*omega
    multiplier=1-a*a
    fixed_minus_q0=omega**2*(3*a+7*a*a-2*a**4)/(multiplier*(2-a*a))
    return {
        "epsilon":eps,"minimum_lap_lower_bound":1-eps,"orbit_lap":1,
        "phase":.25,"dimensionless_frequency":omega,"two_step_derivative":multiplier,
        "delta_T_over_abs_static_at_two_n_laps":{
            str(n):fixed_minus_q0*math.expm1(-2*n*math.log(multiplier))/(B/2)
            for n in (1,10,100,400)},
    }


def run():
    leg,omega,rise=source_case()
    times=np.linspace(0,8*rise,49)
    both=np.array([[retarded(float(t),leg,omega,rise,i,8) for t in times] for i in (True,False)])
    refined=np.array([[retarded(float(t),leg,omega,rise,i,16) for t in times] for i in (True,False)])
    synthetic={}
    for h in (1,2):
        om=h*TAU
        phase=12.217
        values=[retarded(phase+j,leg,om,2,True) for j in (0,1,2,3)]
        synthetic[str(h)]={
            "first_sample":values[0],"last_sample":values[-1],
            "three_single_lap_increments":list(np.diff(values)),
            "increment_from_forcing":float(leg.path(lambda y:carrier_stress(y,om,2),phase,True)/(2*math.pi**2)),
        }
    return {
        "scope":"prescribed RN segment + frozen remainder, local NS state on a 2D probe loop, not a 4D Einstein-fermion solution",
        "shell":{"m_minus":1,"Q":1,"delta_m":.01,"inner_r":100,"R":1e10,"outer_r":2e10,
                 "displacement_amplitude":1e8,"frequency":1.0025e-15,"period":3.35e12},
        "kernel":{"inner_laps":leg.inner,"outer_laps":leg.outer,"frozen_laps":leg.remainder,
                  "end_fraction":leg.endpoint,"clock_coefficient":leg.clock},
        "dimensionless_frequency":omega,"ramp_in_laps":rise,
        "max_fractional_lap_forcing":abs(leg.endpoint)+abs(leg.clock)*leg.inner,
        "proved_uniform_first_order_stress_ratio":nonresonant_bound(leg,omega,rise),
        "samples":49,"final_sample_laps":float(times[-1]),
        "peak_sampled_stress_ratio":[float(np.max(np.abs(row))) for row in refined],
        "peak_sampled_chiral_imbalance_ratio":float(np.max(np.abs(refined[0]-refined[1]))),
        "max_8_16_node_difference":float(np.max(np.abs(both-refined))),
        "synthetic_linear_resonance_checks":synthetic,
        "synthetic_exact_return_map_counterexample":exact_subharmonic_control(),
        "series":{"elapsed_laps":times.tolist(),"in_first":refined[0].tolist(),"out_last":refined[1].tolist()},
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    out=p.parse_args().output
    report=json.dumps(run(),indent=2)+"\n"
    if out:
        out.write_text(report,encoding="utf-8",newline="\n")
    print(report,end="")
