"""Retarded axial Einstein–Maxwell response on an off-axis FGM exterior patch."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_budget import Dihole
from fkz_finite_core import quad

SEED = Dihole(1.,6.,.6,.998)
R_STATION, Z_STATION, WIDTH, PULSE_TIME = 10.,6.,.8,4.


def run(h=.2, amplitude=1e-3, d=SEED, pad=0.):
    if h not in (.4,.2,.1) or not math.isfinite(amplitude) or pad not in (0.,1.6):
        raise ValueError("choose a supported grid, finite source and boundary pad")
    def grid(a,b):
        return np.linspace(a,b,round((b-a)/h)+1)
    r=grid(2-pad,22+pad)
    z=grid(-17.6-pad,17.6+pad)
    rr,zz=r[:,None],z[None,:]
    f,n,_=d.potentials(rr,zz)
    N=np.sqrt(f)
    lam=rr/N
    K=np.stack((N*n**2/lam**3,N*n**2/lam))
    istn,jstn=int(np.argmin(abs(r-R_STATION))),int(np.argmin(abs(z+Z_STATION)))
    jsrc=int(np.argmin(abs(z-Z_STATION)))
    if not (math.isclose(r[istn],R_STATION) and math.isclose(z[jstn],-Z_STATION)):
        raise ValueError("station not at a grid node")

    def edge(r,z,direction):
        f,_,_=d.potentials(r,z)
        N=np.sqrt(f)
        lam=r/N
        eps=1e-4
        # dE = (rho/f)(Phi_rho dz - Phi_z d rho) in fixed electric orientation.
        if direction==0:
            de=-r/f*(d.potentials(r,z+eps)[2]-d.potentials(r,z-eps)[2])/(2*eps)
        else:
            de=r/f*(d.potentials(r+eps,z)[2]-d.potentials(r-eps,z)[2])/(2*eps)
        return N/lam**3,N/lam,de
    re=(rr[1:]+rr[:-1])/2
    ze=(zz[:,1:]+zz[:,:-1])/2
    xedge,zedge=edge(re,zz,0),edge(rr,ze,1)
    q=((rr-R_STATION)**2+(ze-Z_STATION)**2)/WIDTH**2
    shape=np.zeros_like(q)
    shape[q<1]=np.exp(1-1/(1-q[q<1]))

    def force(y, scale=0.):
        out=np.zeros_like(y)
        for a,b,e,lower,upper,load in (
                (*xedge, (slice(None,-1),slice(None)), (slice(1,None),slice(None)),0.),
                (*zedge, (slice(None),slice(None,-1)), (slice(None),slice(1,None)),scale*shape)):
            lo=(slice(None),*lower)
            hi=(slice(None),*upper)
            dl=(y[hi]-y[lo])/h
            sigma_flux=a*(dl[0]-e*(y[hi][1]+y[lo][1])+load)
            flux=np.stack((sigma_flux,b*dl[1]))/h
            out[lo]+=flux
            out[hi]-=flux
            out[lo][1]+=e*sigma_flux
            out[hi][1]+=e*sigma_flux
        out[:,0,:]=out[:,-1,:]=out[:,:,0]=out[:,:,-1]=0.
        return out

    # Piecewise temporal source is zero before command and after the support.
    # Source two-form d(beta_z dz) guarantees conserved signed torque density.
    y=np.zeros_like(K)
    v=np.zeros_like(K)
    unit_source=force(y,1.)
    tmax=24.
    steps=math.ceil(tmax/(.30*h*min(1.,float(np.min(n)))))
    dt=tmax/steps
    work=0.
    max_error=0.
    peak_energy=0.
    series=[]
    wi=(istn,jstn)
    span=slice(jstn,jsrc+1)
    npath=n[istn,span]
    flight=np.r_[np.cumsum((h*(npath[:-1]+npath[1:])/2)[::-1])[::-1],0.]
    holonomy=0.
    delay=3.
    chord=quad(lambda z:float(d.field(R_STATION,z)[1]),-Z_STATION,Z_STATION)
    if max(chord,flight[0])+delay >= tmax:
        raise ValueError("guided ribbon does not finish within the sampled window")
    ar,_,er=(c[istn-1:istn+1,span] for c in xedge)
    for k in range(steps):
        t=k*dt
        s=amplitude*math.sin(math.pi*t/PULSE_TIME)**4 if 0 < t < PULSE_TIME else 0.
        f0=force(y)
        vnext=v+dt*(f0+s*unit_source)/K
        ynext=y+dt*vnext
        work+=dt*h*h*s*np.sum(unit_source*(vnext+v))/2
        energy=.5*h*h*np.sum(K*vnext**2-ynext*f0)
        peak_energy=max(peak_energy,float(energy))
        max_error=max(max_error,abs(float(energy-work)))
        # Gauge-invariant W_rho_z and physical azimuthal EM electric component.
        av=(vnext+v)/2
        series.append((t,float(K[0][wi]*av[0][wi]),float(av[1][wi]/(2*r[istn]))))
        # At rho=R_STATION, W_tz is the radial twist flux. Apply Stokes to
        # two horizontal, guided probes separated by delay on the same chord.
        line=y[:,istn-1:istn+2,span]
        cov=(line[0,1:]-line[0,:-1])/h-er*(line[1,1:]+line[1,:-1])
        wtz=np.mean(ar*cov,axis=0)
        overlap=np.maximum(0.,np.minimum(t+dt/2,flight+delay)-np.maximum(t-dt/2,flight))
        holonomy+=h*(np.sum(wtz*overlap)-.5*(wtz[0]*overlap[0]+wtz[-1]*overlap[-1]))
        y,v=ynext,vnext

    def summary(column):
        values=np.asarray(series)[:,column]
        k=int(np.argmax(abs(values)))
        peak=abs(values[k])
        j=int(np.argmax(abs(values)>=.01*peak)) if peak else None
        return {"peak_abs":float(peak),"peak_signed":float(values[k]),
                "peak_t":series[k][0] if peak else None,
                "one_percent_t":series[j][0] if j is not None else None}
    return {"steps":steps,"h":h,"pad":pad,"dt":dt,
            "seed":{"m":d.m,"a":d.a,"b":d.b,"alpha":d.alpha},
            "source_amplitude":amplitude,"station_proper_rate":float(N[wi]),
            "chord_optical_time":chord,"sampled_min_optical_index":float(np.min(n)),
            "guided_ribbon":{"separation_in_launch_time":delay,"axial_holonomy":float(holonomy),
                             "common_base_arrival_t":chord+delay},
            "net_torque_shape_residual":float(abs(np.sum(np.diff(shape,axis=0)))),
            "peak_reduced_energy":peak_energy,
            "energy_work_error_relative":max_error/peak_energy if peak_energy else 0.,
            "receiver_twist":summary(1),"receiver_em":summary(2),
            "max_abs_twist_before_t10":max(abs(w) for t,w,_ in series if t<10.),
            "max_abs_em_before_t10":max(abs(e) for t,_,e in series if t<10.),
            "status":"classical exterior axial linear response only; no throat or clock-offset matching"}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    data=[run(.4),run(.2),run(.1),run(.2,pad=1.6),run(.2,amplitude=0.)]
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    w=data[2]["receiver_twist"]
    print(f"Axial exterior: twist peak {w['peak_abs']:.9g} at t={w['peak_t']:.6f} M; no linear meridional time shift")
