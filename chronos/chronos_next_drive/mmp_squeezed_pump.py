"""Dynamical local mass pump + Gaussian target, with a finite null-tube budget."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from mmp_active_port import WIDTH, X0, XM, shape

BOX, END, XB, WX, WT = 1.3, 2.15, .45, .13, .135
MU, MX, G, QUARTIC = .9, 6., 4., .5
TD, CARRIER = .9, 5.5
CENTERS = np.linspace(1.12, 2.00, 45)


def bump(z):
    return np.maximum(0.,1-z*z)**4


def modes(x,h,mass):
    a = np.full(len(x)-1,-1/h**2)
    k = np.diag(2/h**2+mass**2/np.cos(x)**2)+np.diag(a,1)+np.diag(a,-1)
    eig, vec = np.linalg.eigh(k)
    return np.sqrt(eig),vec


def coefficients(w,q,p,t):
    """Instantaneous free-mode coefficients in the unpumped interaction frame."""
    s = np.sqrt(w[:,None])
    phase = np.exp(1j*w[:,None]*t)/math.sqrt(2.)
    return phase*(s*q+1j*p/s),phase*(s*q.conj()+1j*p.conj()/s)


def tube_variance(d,w):
    a = d.T@(w[:,None]*d)
    return float(2*np.sum(abs(a)**2))


def finite_tube_floor(d,w,offset):
    """All initial states of this very same finite detector operator, not a continuum QEI."""
    r = math.sqrt(2)*np.concatenate((d.real,-d.imag),axis=1)
    a = r.T@(w[:,None]*r)
    eig, basis = np.linalg.eigh(a)
    if eig[0]<-1e-10*max(eig[-1],1.):
        raise ArithmeticError("positive detector weight expected")
    root = (basis*np.sqrt(np.maximum(eig,0.)))@basis.T
    x,p = np.hsplit(root,2)
    return float(np.sum(abs(np.linalg.eigvalsh(1j*(x@p.T-p@x.T))))/2-offset)


def static_hessian(x,h,w,u,v,z,g):
    """Adiabatic vacuum + pump Hessian at zero; independent of time integrator."""
    chosen = np.flatnonzero(g)
    wi,wj = w[:,None],w[None,:]
    fac = 2*MU*g[chosen]/np.cos(x[chosen])**2
    proj = (u[chosen,:,None]*u[chosen,None,:]/np.sqrt(wi*wj*(wi+wj))).reshape(len(chosen),-1)
    proj *= fac[:,None]
    stiff = (z*(v*v))@z.T
    stiff[np.ix_(chosen,chosen)] -= (proj@proj.T)/(4*h)
    return float(np.linalg.eigvalsh(stiff)[0])


def solve(sites=104,amplitude=1.,step_ratio=.32,center=None):
    """Static exact drift + local positive squared-mass kick with tadpole feedback."""
    if not(39<=sites<=300 and abs(amplitude)<=16 and .1<=step_ratio<=.5
           and (center is None or 1.12<=center<=2.0)):
        raise ValueError("outside the declared lattice experiment")
    h = 2*BOX/(sites+1)
    x = -BOX+h*np.arange(1,sites+1)
    w,u = modes(x,h,MU)
    v,z = modes(x,h,MX)
    s2 = 1/np.cos(x)**2
    g = G*shape(x)
    zeta = (x-XM)/WIDTH
    g_grad = -8*G*zeta*np.maximum(0.,1-zeta*zeta)**3/WIDTH
    n = math.ceil(END/(step_ratio*h))
    dt = END/n
    time = dt*np.arange(n+1)
    X,PX = np.zeros(sites),np.zeros(sites)
    q = np.diag(1/np.sqrt(2*w)).astype(complex)
    p = np.diag(-1j*np.sqrt(w/2))
    tad0 = (u*u)@(1/(2*w))

    def drift(omega,shape):
        a=(dt*omega/2).reshape(shape)
        o=omega.reshape(shape)
        c,s=np.cos(a),np.sin(a)
        return c,s/o,-o*s

    c,d,e=drift(w,(-1,1))
    a,b,k=drift(v,(-1,))

    # Store only the frozen spatial detector tube, not the full spacetime covariance.
    j = np.flatnonzero(abs(x-XB)<WX)
    wx = bump((x[j]-XB)/WX)
    wx /= wx.sum()
    spatial = wx/s2[j]
    uv,ux=u[j],(u[j+1]-u[j-1])/(2*h)
    zv,zx=z[j],(z[j+1]-z[j-1])/(2*h)
    f0 = uv*p.diagonal()[None,:]-ux*q.diagonal()[None,:]
    base = np.sum(abs(f0)**2,axis=1)
    dhist = np.empty((n+1,len(j),sites),dtype=complex)
    stress = np.empty((n+1,2))
    loop = 8
    born = np.zeros((loop,loop),dtype=complex)
    wl=w[:loop]
    omega_sum=wl[:,None]+wl[None,:]
    denom=2*np.sqrt(wl[:,None]*wl[None,:])
    energy_error = work = max_x_n = max_shift = max_hold = 0.

    def observe(i):
        f = uv@p-ux@q  # mode rows are lattice-scaled by sqrt(h)
        dhist[i] = f
        stress[i,0] = spatial@(np.sum(abs(f)**2,axis=1)-base)/h
        stress[i,1] = spatial@((zv@PX-zx@X)**2)

    observe(0)
    for i in range(n):
        t=(i+.5)*dt
        q,p=c*q+d*p,e*q+c*p
        X,PX=a*X+b*PX,k*X+a*PX
        x_phys=z@X
        shift=g*x_phys
        dv=s2*shift*(2*MU+shift)
        value=u@q
        fluct=np.sum(abs(value)**2,axis=1)-tad0
        reaction=s2*g*(MU+shift)*fluct/h
        max_hold=max(max_hold,abs(float((s2*g_grad*x_phys*(MU+shift))@fluct)))
        elapsed=t-(x-X0)
        drive=amplitude*shape(x)*np.where((elapsed>0)&(elapsed<TD),
                        np.sin(math.pi*elapsed/TD)**4*np.cos(CARRIER*elapsed),0.)
        p -= dt*u.T@(dv[:,None]*value)
        force=drive-reaction-QUARTIC*x_phys**3
        work+=dt*h*float(drive@(z@PX+.5*dt*force))
        PX += dt*z.T@force
        born -= 1j*dt*np.exp(1j*omega_sum*t)*(u[:,:loop].T@(dv[:,None]*u[:,:loop]))/denom
        q,p=c*q+d*p,e*q+c*p
        X,PX=a*X+b*PX,k*X+a*PX
        observe(i+1)
        xm=z@X
        shift=g*xm
        max_shift=max(max_shift,float(np.max(abs(shift))))
        pump_energy=h/2*float(PX@PX+(v*X)@(v*X))
        max_x_n=max(max_x_n,h/2*float(np.sum(PX**2/v)+(v*X)@X))
        alpha, beta=coefficients(w,q,p,time[i+1])
        field_energy=float(w@np.sum(abs(beta)**2,axis=1))
        interaction=.5*float((s2*shift*(2*MU+shift))@(np.sum(abs(u@q)**2,axis=1)-tad0))
        total=pump_energy+field_energy+interaction+h*QUARTIC/4*float(np.sum(xm**4))
        energy_error=max(energy_error,abs(total-work))

    canon=max(float(np.max(abs(alpha@alpha.conj().T-beta@beta.conj().T-np.eye(sites)))),
              float(np.max(abs(alpha@beta.T-beta@alpha.T))))
    gate=bump((time[None,:]-CENTERS[:,None])/WT)
    averages=gate@stress/gate.sum(axis=1)[:,None]
    best=int(np.argmin(averages.sum(axis=1)))
    center=float(CENTERS[best]) if center is None else float(center)
    gtime=bump((time-center)/WT)
    gtime/=gtime.sum()
    observed=gtime@stress
    used=gtime>0
    weights=(gtime[used,None]*spatial[None,:]).ravel()/h
    shaped=dhist[used].reshape(-1,sites)
    var=tube_variance(shaped,weights)
    # Vacuum phase still matters in the two-point function of a time-smeared square.
    free=(np.exp(-1j*time[used,None]*w[None,:])[:,None,:]*f0[None,:,:]).reshape(-1,sites)
    var0=tube_variance(free,weights)
    floor=finite_tube_floor(shaped,weights,float(np.sum(weights*np.sum(abs(free)**2,axis=1))))
    later=averages[CENTERS>=center+2*WT].sum(axis=1)
    return dict(sites=sites,steps=n,amplitude=amplitude,chosen_center=center,
                scanned_min_center=float(CENTERS[best]),scanned_min_total=float(averages[best].sum()),
                scanned_max_total=float(max(averages.sum(axis=1))),target_mean=float(observed[0]),
                disjoint_later_max_total=float(max(later)) if len(later) else None,
                pump_null=float(observed[1]),total_mean=float(sum(observed)),
                target_sd=math.sqrt(var),vacuum_sd=math.sqrt(var0),finite_target_floor=floor,
                before_cone_pad=float(np.max(abs(stress[time<XB-WX-X0-.08,0]))),
                continuum_tube_earliest=XB-WX-X0,max_local_mass_shift=max_shift,
                work=work,max_energy_work_error=energy_error,free_pump_e=pump_energy,
                final_total_e=total,
                max_static_profile_reaction=max_hold,static_hessian_min=static_hessian(x,h,w,u,v,z,g),
                free_target_e=field_energy,interaction_e=interaction,
                target_occupation=float(np.sum(abs(beta)**2)),max_pump_occupation=max_x_n,
                coherent_pump_quadrature_snr_upper=2*math.sqrt(max_x_n),
                canonical_residual=canon,born8_error=float(np.linalg.norm(beta[:loop,:loop]-born)),
                born8_norm=float(np.linalg.norm(born)),
                scope="finite lattice; classical pump, target-only stress noise; not a metric solve")


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sites',type=int,default=104)
    p.add_argument('--amplitude',type=float,default=1.)
    p.add_argument('--center',type=float)
    p.add_argument('--step-ratio',type=float,default=.32)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    out=solve(a.sites,a.amplitude,a.step_ratio,a.center)
    a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('sites={sites} A={amplitude:g} t={chosen_center:.6g}: field={target_mean:.9g}, pump={pump_null:.9g}, total={total_mean:.9g}, sd={target_sd:.9g}'.format(**out))
    print('work={work:.9g}; max work residual={max_energy_work_error:.5g}; peak pump occupation={max_pump_occupation:.7g}; Born8 error={born8_error:.6g}'.format(**out))
