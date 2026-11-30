"""RN horizon-regular scalar phase test with leading spherical metric and radar."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_precursor_gate import KAPPA, Q, RP, f, rk4, tortoise
from fkz_finite_core import quad

RMIN, MIRROR, STATION, END = 1.2,3.,6.,26.
AMP = .003


def cumulative(values, step):
    tail=np.cumsum((values[...,1:]+values[...,:-1])*(step/2),axis=-1)
    return np.concatenate((np.zeros_like(values[...,:1]),tail),axis=-1)


def solve(h=.025, outer=30., center=8., amp=AMP):
    if h not in (.05,.025,.0125,.00625) or outer not in (30.,36.) or not (5<=center<=13) or not (0<=amp<=AMP):
        raise ValueError("use a supported grid and perturbative packet setup")
    r=np.linspace(RMIN,outer,round((outer-RMIN)/h)+1)
    F=f(1.,r)
    c=F/(2-F)
    V=(2/r**2-2*Q**2/r**3)/r
    hor=round((RP-RMIN)/h)
    cut=round((STATION-RMIN)/h)
    if not (F[0]<0 and math.isclose(r[hor],RP) and math.isclose(r[cut],STATION)):
        raise ValueError("unresolved horizon or clock grid")

    def packet(mid,width):
        x=(r-mid)/width
        p=np.maximum(1-x*x,0.)
        return amp*p**4, -8*amp*x*p**3/width

    ref,dr=packet(1.95,.20)
    sig,ds=packet(center,1.3)
    y=np.array([[ref,sig],[0*dr,2*ds],[-2*dr,0*ds]])

    def fwd(q):
        q=np.pad(q,((0,0),(0,2)))
        return (-3*q[:,:-2]+4*q[:,1:-1]-q[:,2:])/(2*h)

    def back(q):
        q=np.pad(q,((0,0),(2,0)))
        return (3*q[:,2:]-4*q[:,1:-1]+q[:,:-2])/(2*h)

    c_plus,c_minus=np.maximum(c,0.),np.minimum(c,0.)

    def rhs(t,v):
        p,a,b=v
        return np.array([(a+c*b)/2,fwd(a)-V*p,
                         -back(c_plus*b)-fwd(c_minus*b)-V*p])

    def derivatives(v):
        p,a,b=v
        tv=(a+c*b)/(2*r)
        xt=(a-b)/(2*r)-p/r**2
        return tv,xt

    def modes(v):
        return np.array([v[0]+v[1],v[0]-v[1],v[0],v[1]])

    def initial_energy(v):
        tv,xt=derivatives(v)
        return 2*math.pi*r**2*((2-F)*tv**2+F*xt**2)

    # Equal initial component Killing energies; supports are exactly disjoint.
    if amp:
        unit=initial_energy(y)
        y[:,1,:]*=math.sqrt(float(np.trapezoid(unit[0],dx=h)/np.trapezoid(unit[1],dx=h)))
    if np.any((abs(y[:,0]).sum(axis=0)>0)&(abs(y[:,1]).sum(axis=0)>0)):
        raise ValueError("prepared source supports overlap")
    steps=math.ceil(END/(.35*h))
    t=np.linspace(0,END,steps+1)
    dt=t[1]
    local=r[hor:cut+1]
    mass_density=np.empty((steps+1,4,len(local)))
    radial_ef=np.empty_like(mass_density)
    hor_flux=np.empty((steps+1,4))
    cut_flux=np.empty((steps+1,4))
    outer_flux=np.empty((steps+1,4))
    grad_error=0.
    grad_scale=0.
    for j,s in enumerate(t):
        tv,xt=map(modes,derivatives(y))
        d=xt-tv
        density=2*math.pi*r**2*((2-F)*tv**2+F*xt**2)
        if j==0:
            initial=np.trapezoid(density[:,hor:],dx=h,axis=-1)
            initial_difference=float(np.max(abs(density[0]-density[1])))
        if j==steps:
            remaining=np.trapezoid(density[:,hor:],dx=h,axis=-1)
        mass_density[j]=density[:,hor:cut+1]
        radial_ef[j]=d[:,hor:cut+1]
        hor_flux[j]=4*math.pi*RP**2*tv[:,hor]**2
        cut_flux[j]=4*math.pi*STATION**2*(tv[:,cut]**2+F[cut]*tv[:,cut]*d[:,cut])
        outer_flux[j]=4*math.pi*outer**2*(tv[:,-1]**2+F[-1]*tv[:,-1]*d[:,-1])
        if j%20==0:
            q=(y[0,:,2:]-y[0,:,:-2])/(2*h)
            dd=(y[1,:,1:-1]-y[2,:,1:-1])/2
            grad_error=max(grad_error,float(np.max(abs(q-dd))))
            grad_scale=max(grad_scale,float(np.max(abs(dd))))
        if j<steps:
            y=rk4(rhs,s,y,dt)

    m_h=cumulative(hor_flux.T,dt).T
    m=cumulative(mass_density,h)+m_h[:,:,None]
    m_cut=m[:,:,-1]
    check=m_cut[0]+cumulative(cut_flux.T,dt).T
    outer_loss=-np.trapezoid(outer_flux,dx=dt,axis=0)
    scale=max(float(max(initial)),1e-100)

    def sample(table, radii, mode, time, radius):
        if not (0<=time<=END and radii[0]-1e-12<=radius<=radii[-1]+1e-12):
            raise ValueError("ray asks for constraint data outside the Cauchy slab")
        i=min(int(time/dt),steps-1)
        w=(time-t[i])/dt
        return (1-w)*np.interp(radius,radii,table[i,mode])+w*np.interp(radius,radii,table[i+1,mode])

    blank_t=2*(tortoise(1.,STATION)-tortoise(1.,MIRROR))
    lapse=math.sqrt(f(1.,STATION))

    def radar(v0,mode):
        # beta(v,R)=0 is the common gauge choice, not an unaccounted clock jump.
        def beta(v,r):
            if r==STATION:
                return 0.
            return -4*math.pi*quad(lambda s:s*sample(radial_ef,local,mode,v-s,s)**2,r,STATION)
        def delay(r):
            v=v0+2*(tortoise(1.,r)-tortoise(1.,MIRROR))
            F=f(1.,r)
            return -2*beta(v,r)/F+4*sample(m,local,mode,v-r,r)/(r*F**2)
        ray=lapse*quad(delay,MIRROR,STATION)
        clock=-quad(lambda v:sample(m,local,mode,v-STATION,STATION),v0,v0+blank_t)/(STATION*lapse)
        return {"v_emit":v0,"null_term":ray,"clock_term":clock,
                "proper_shift":ray+clock,"proper_elapsed":lapse*blank_t+ray+clock}

    branches={}
    for mode,name in enumerate(("plus","minus","reference","signal")):
        branches[name]={"initial_energy":float(initial[mode]),
                        "absorbed_mass":float(m_h[-1,mode]),
                        "remaining_exterior_energy":float(remaining[mode]),
                        "outer_energy_loss":float(outer_loss[mode]),
                        "affine_loading":float(np.trapezoid(np.exp(-KAPPA*t)*hor_flux[:,mode],dx=dt)),
                        "local_marginal_radius_shift":float(m_h[-1,mode]/(KAPPA*RP)),
                        "radar":[radar(v,mode) for v in (7.,9.,11.,13.)] if mode<2 else []}
    return {"h":h,"outer_radius":outer,"signal_center":center,"amplitude_scale":amp,
            "horizon_radius":RP,"horizon_kappa":KAPPA,
            "initial_pointwise_energy_density_difference":initial_difference,
            "max_branch_flux_difference_before_t2":float(np.max(abs(hor_flux[t<=2,0]-hor_flux[t<=2,1]))),
            "cut_mass_flux_relative_residual":float(np.max(abs(check-m_cut))/scale),
            "cut_phase_mass_flux_residual":float(np.max(abs((check[:,0]-check[:,1])-(m_cut[:,0]-m_cut[:,1])))),
            "outer_energy_relative_residual":float(np.max(abs(initial-m_h[-1]-remaining-outer_loss))/scale),
            "relative_field_gradient_residual":grad_error/max(grad_scale,1e-100),
            "seed_radar_elapsed":lapse*blank_t,"branches":branches,
            "status":"prepared scalar phase states on RN; leading spherical response, no FGM/late choice"}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    data=[solve(h) for h in (.05,.025,.0125,.00625)]+[solve(.025,outer=36.)]
    a.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    b=data[-2]["branches"]
    print("RN scalar: affine plus {:.9g}, minus {:.9g}; same-clock shifts at v=11: {:+.9g}, {:+.9g}".format(
        b["plus"]["affine_loading"],b["minus"]["affine_loading"],
        b["plus"]["radar"][2]["proper_shift"],b["minus"]["radar"][2]["proper_shift"]))
