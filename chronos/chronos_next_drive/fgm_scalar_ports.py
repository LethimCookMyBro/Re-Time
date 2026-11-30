"""Canonical neutral scalar from two finite, phase-controlled FGM test ports."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_axial_retarded import SEED

R0, Z0, PORT_HALF, PERIOD = 10.,6.,.8,3.2
START, FINISH, T_START = 10.,14.,8.


def solve(h=.2, amplitude=.001, pad=0., reflected=True):
    if h not in (.4,.2,.1,.05) or pad not in (0.,1.6) or not math.isfinite(amplitude):
        raise ValueError("choose a supported grid, boundary pad and finite amplitude")
    def grid(a,b):
        return np.linspace(a,b,round((b-a)/h)+1)
    r,z=grid(2-pad,22+pad),grid(-17.6-pad,17.6+pad)
    rr,zz=r[:,None],z[None,:]
    F,n=SEED.field(rr,zz)
    # Face-fitted rectangular rings keep the port placement fixed on every grid.
    north=(abs(rr-R0)<=PORT_HALF+1e-12)&(abs(zz-Z0)<=PORT_HALF+1e-12)
    south=north[:,::-1]
    trace=np.maximum(0.,1-((rr-R0)/PORT_HALF)**2)**4*(abs(zz-Z0+PORT_HALF)<1e-12)
    active=~(north|south)
    active[[0,-1],:]=active[:,[0,-1]]=False
    mass=rr*n**2*active
    ar=(rr[1:]+rr[:-1])/2*(active[1:]|active[:-1])
    az=rr*(active[:,1:]|active[:,:-1])
    face_sum=np.zeros_like(F)
    face_sum[:-1]+=ar
    face_sum[1:]+=ar
    face_sum[:,:-1]+=az
    face_sum[:,1:]+=az

    def force(y):
        out=np.zeros_like(y)
        x=ar*(y[...,1:,:]-y[...,:-1,:])/h**2
        zf=az*(y[...,1:]-y[...,:-1])/h**2
        out[...,:-1,:]+=x
        out[...,1:,:]-=x
        out[...,:-1]+=zf
        out[...,1:]-=zf
        return out

    tmax=20.
    steps=math.ceil(tmax/(.40*h))
    dt=tmax/steps
    cfl=dt*math.sqrt(float(np.max(2*face_sum[active]/mass[active])))/h
    if cfl>=2:
        raise ValueError("CFL bound does not certify the homogeneous exterior update")
    ia,ib=np.searchsorted(r,[START-1e-10,FINISH-1e-10])
    mid=len(z)//2
    if not (abs(z[mid])<1e-10 and math.isclose(r[ia],START) and math.isclose(r[ib],FINISH)):
        raise ValueError("equatorial ray endpoints must be nodes")
    direct=np.s_[ia:ib+1,mid]
    rpath,npath,fpath=r[ia:ib+1],n[direct],F[direct]
    flight=np.r_[0.,np.cumsum(h*(npath[:-1]+npath[1:])/2)]
    ray_arrival=T_START+flight[-1]
    if ray_arrival>tmax:
        raise ValueError("ray leaves available time window")

    # Propagate one reference and use reflection, or solve all branches directly.
    def fields(y):
        return np.stack((y+y[:,::-1],y-y[:,::-1],y)) if reflected else y

    shape=F.shape if reflected else (3,*F.shape)
    y,v=np.zeros(shape),np.zeros(shape)
    control=north|south
    # The reference branch has zero south trace but still propagates around its wall.
    inv=np.zeros_like(mass)
    inv[active]=1/mass[active]
    work=np.zeros(3)
    max_error=np.zeros(3)
    peak=np.zeros(3)
    anec=np.zeros(3)
    sensor=np.zeros(3)
    early=np.zeros(3)
    late_traction=np.zeros(3)
    for k in range(steps):
        t=k*dt
        tnext=(k+1)*dt
        p=amplitude*math.sin(math.pi*tnext/PERIOD)**4 if 0<tnext<PERIOD else 0.
        fy=force(y)
        vp=v+dt*fy*inv
        yp=y+dt*vp
        if reflected:
            yp[north]=p*trace[north]
        else:
            yp[:,north]=p*trace[north]
            yp[:,south]=np.array([p,-p,0.])[:,None]*trace[:,::-1][south]
        vp=(yp-y)/dt
        b,bp,vp3=fields(y),fields(yp),fields(vp)
        ff=fields(fy)
        av=(vp3+fields(v))/2
        work-=2*math.pi*dt*h*h*np.sum(ff[:,control]*av[:,control],axis=1)
        energy=math.pi*h*h*np.sum(mass*vp3**2-bp*ff,axis=(1,2))
        peak=np.maximum(peak,energy)
        max_error=np.maximum(max_error,abs(energy-work))
        if t>PERIOD:
            # No port work after closure; this proxy can still be nonzero.
            late_traction=np.maximum(late_traction,np.max(abs(ff[:,control]),axis=1))
        rho_deriv=(b[:,ia+1:ib+2,mid]-b[:,ia-1:ib,mid])/(2*h)
        zderiv=(b[:,ia,mid+1]-b[:,ia,mid-1])/(2*h)
        obs=(av[:,ia,mid]**2+(rho_deriv[:,0]**2+zderiv**2)/n[ia,mid]**2)/(2*F[ia,mid])
        if t<1.5:
            early=np.maximum(early,abs(obs))
        w=max(0.,min(t+dt/2,15.)-max(t-dt/2,5.))
        sensor+=w*math.sqrt(F[ia,mid])*obs
        w=max(0.,min(t+dt/2,ray_arrival)-max(t-dt/2,T_START))
        if w:
            at=np.interp(t-T_START,flight,rpath)
            df=av[:,ia:ib+1,mid]+rho_deriv/npath
            dval=np.array([np.interp(at,rpath,row) for row in df])
            anec+=w*math.sqrt(F[ia,mid])*dval**2/np.interp(at,rpath,fpath)
        y,v=yp,vp

    distance=np.min(np.abs(np.argwhere(north)[:,None,:]-np.argwhere(south)[None,:,:]).sum(axis=2))
    def modes(x):
        return dict(zip(("even","odd","reference"),map(float,x)))
    return {"h":h,"pad":pad,"amplitude":amplitude,"dt":dt,"stability_bound":cfl,
            "port_half_width":PORT_HALF,"port_duration":PERIOD,
            "earliest_cross_port_stencil_time_lower_bound":float((distance-1)*dt),
            "killing_work":modes(work),"peak_energy":modes(peak),
            "relative_energy_work_error":modes(max_error/np.maximum(peak,1e-100)),
            "ray_start_t":T_START,"ray_arrival_t":float(ray_arrival),
            "affine_null_integral":modes(anec),
            "local_energy_gate":modes(sensor),"local_energy_before_t1p5":modes(early),
            "after_drive_port_force_proxy":modes(late_traction),
            "status":"neutral scalar exterior, fixed boundary supports; no metric or horizon evolution"}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    data=[solve(.4),solve(.2),solve(.1),solve(.05),solve(.2,pad=1.6),solve(.2,reflected=False)]
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    w=data[3]
    print("Scalar ports: equal-work input {:.9g}; midplane null integrals even {:.9g}, odd {:.9g}".format(
        w["killing_work"]["even"],w["affine_null_integral"]["even"],w["affine_null_integral"]["odd"]))
