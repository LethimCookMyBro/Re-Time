"""Leading stationary Einstein–Euler circulation and timing on a TOV star."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

from fgm_precursor_gate import rk4


G_SI, C_SI = 6.67430e-11, 299792458.
MSUN_KM = 1.47662504
NC = 7.9e17*G_SI/C_SI**2*1e6  # rest mass density, km^-2
PC = 9.1e33*G_SI/C_SI**4*1e6
K = PC/NC**2
PSI_ENERGY_REF = 3e31*G_SI/C_SI**3  # Birkl's energy stream convention
H0 = math.log1p(2*K*NC)


def tov(dr=.02):
    """Integrate log(enthalpy), mass and auxiliary radial lengths to p=0."""
    if not 0 < dr <= .1:
        raise ValueError("use a positive radial step no larger than .1 km")
    def rhs(r, y):
        m,H,_,_,_ = y
        if r == 0:
            return np.array([0.,0.,0.,1.,0.])
        n = max(0.,math.expm1(H))/(2*K)
        p = K*n*n
        A = 1/math.sqrt(1-2*m/r)
        return np.array([4*math.pi*r*r*(n+p),-A*A*(m/r**2+4*math.pi*r*p),
                         4*math.pi*r*r*A*n,A,(A-1)/r])

    r, y = 0., np.array([0.,H0,0.,0.,0.])
    nodes = [np.r_[r,y]]
    while r < 40:
        nxt = rk4(rhs,r,y,dr)
        if nxt[1] <= 0:
            lo,hi = 0.,dr
            for _ in range(38):
                d = (lo+hi)/2
                if rk4(rhs,r,y,d)[1]>0:
                    lo=d
                else:
                    hi=d
            d=(lo+hi)/2
            nodes.append(np.r_[r+d,rk4(rhs,r,y,d)])
            return np.array(nodes)
        r,y=r+dr,nxt
        nodes.append(np.r_[r,y])
    raise ValueError("stellar surface not reached")


def background(star, r):
    R,M,_,_,_,iso_end = star[-1]
    m,H,iso = (np.interp(r,star[:,0],star[:,j]) for j in (1,2,5))
    h = np.exp(H)
    n = np.expm1(H)/(2*K)
    A = 1/np.sqrt(1-2*m/r)
    E0 = math.sqrt(1-2*M/R)
    N = E0/h
    ratio_iso_areal = (R-M+math.sqrt(R*(R-2*M)))/(2*R)*np.exp(iso-iso_end)
    return n,h,A,N,ratio_iso_areal


def legendre(x, degree):
    P = legvander(x,degree)
    D = np.zeros_like(P)
    for i in range(1,degree+1):
        D[:,i] = i*(P[:,i-1]-x*P[:,i])/(1-x*x)
    return P,D


def basis(x, l, nr, R):
    P,D = legendre(2*x-1,nr-1)
    f=x**(l+1)*(1-x)**2
    fp=x**l*(1-x)*((l+1)*(1-x)-2*x)
    return f[:,None]*P, (fp[:,None]*P+2*f[:,None]*D)/R


def angular(mu, ls):
    P,D=legendre(mu,ls[-1])
    norm=np.sqrt(2*ls*(ls+1)/(2*ls+1))
    return P[:,ls]/norm, D[:,ls]/norm


def ground(star, nr, modes, twist=True, forced=False):
    R=star[-1,0]
    ls=np.arange(1,2*modes,2)
    x,w=leggauss(192)
    x,w=(x+1)/2,w*R/2
    mu,wm=leggauss(48)
    _, D=angular(mu,ls)
    theta=(1-mu*mu)[:,None]*D
    couple=theta.T@(wm[:,None]*theta)
    n,h,A,N,_=background(star,R*x)
    # Discarding the sin^2(theta) on the eigenvalue side would force a false separation.
    p=h/(N*n*A)
    q=h*A/(N*n*(R*x)**2)
    tw=16*math.pi*A*h*h/N if twist else np.zeros_like(n)
    mass=A*n*(R*x)**2
    bases=[basis(x,l,nr,R) for l in ls]
    S,M=np.zeros((nr*modes,nr*modes)),np.zeros((nr*modes,nr*modes))
    for i,(F,G) in enumerate(bases):
        ii=slice(i*nr,(i+1)*nr)
        S[ii,ii]=G.T@((w*p)[:,None]*G)+F.T@((w*(ls[i]*(ls[i]+1)*q-tw))[:,None]*F)
        for j,(H,_) in enumerate(bases):
            M[ii,j*nr:(j+1)*nr]=couple[i,j]*F.T@((w*mass)[:,None]*H)
    if forced:
        # C'=1 rather than C'=lambda*Psi: the regular theta_1 mode is directly driven.
        if modes != 1:
            raise ValueError("constant derivative drives one angular harmonic")
        rhs=math.sqrt(4/3)*bases[0][0].T@(w*mass)
        vec=np.linalg.solve(S,rhs)
        return 0.,vec.reshape(1,nr),float(np.linalg.norm(S@vec-rhs)/np.linalg.norm(rhs)),ls
    L=np.linalg.cholesky(M)
    C=np.linalg.solve(L,S)
    C=np.linalg.solve(L,C.T).T
    evals,evecs=np.linalg.eigh((C+C.T)/2)
    vec=np.linalg.solve(L.T,evecs[:,0])
    residual=np.linalg.norm(S@vec-evals[0]*(M@vec))/np.linalg.norm(S@vec)
    return float(evals[0]),vec.reshape(modes,nr),float(residual),ls


def radial_fields(x, ls, coefs, R):
    vals=[basis(x,l,coefs.shape[1],R) for l in ls]
    return (np.stack([F@c for (F,_),c in zip(vals,coefs)],axis=1),
            np.stack([D@c for (_,D),c in zip(vals,coefs)],axis=1))


def calibration(dr,nr,modes,scale=1.):
    if not (math.isfinite(scale) and scale >= 0 and nr >= 2 and modes >= 1):
        raise ValueError("require a nonnegative amplitude and a nonempty mode basis")
    star=tov(dr)
    R,M,_,Mb,Rproper,_=star[-1]
    E0=math.sqrt(1-2*M/R)
    eigen,c,res,ls=ground(star,nr,modes)
    bare_eigen,_,_,_=ground(star,nr,modes,False)
    x=np.linspace(.0005,.9995,1201)
    mu=np.linspace(-.99999,.99999,161)
    f,df=radial_fields(x,ls,c,R)
    P,D=angular(mu,ls)
    X=(1-mu*mu)*D.T
    amp=PSI_ENERGY_REF*scale/E0
    norm=amp/np.max(np.abs(f@X))
    if (f@X)[len(x)//2,len(mu)//2]<0:
        norm=-norm
    c,f,df=c*norm,f*norm,df*norm
    n,h,A,N,iso=background(star,R*x)
    ratio=16*math.pi*(h/n)/(N*R*x)**2*np.max((f@X)**2/(1-mu*mu),axis=1)
    U_r=-(f@(ls*(ls+1)*P).T)/(N*n*(R*x)**2)[:,None]
    U_theta=(df@D.T)*np.sqrt(1-mu*mu)/(N*n*A*R*x)[:,None]
    U=np.hypot(U_r,U_theta)
    speed_isotropic=U*(N*iso)[:,None]  # leading v=u/u^t; no nonlinear matter solution
    shift=16*math.pi*E0*np.max(np.abs(f@P.T),axis=1)/N**2
    # Bound the reconstructed compact radial gauge globally, not just at grid samples.
    angular_norm=np.sqrt(2*ls*(ls+1)/(2*ls+1))
    q=(ls+1)/(ls+3)
    envelope=q**(ls+1)*(1-q)**2
    N0=E0/math.exp(H0)
    abs_rows=np.sum(np.abs(c),axis=1)/angular_norm
    shift_bound=16*math.pi*E0*np.sum(abs_rows*envelope)/N0**2
    # Monotone TOV density gives n >= M(1-x^2)/(4 K R).
    q=ls/(ls+1.5)
    envelope=q**ls*(1-q)**1.5
    ratio_bound=16*math.pi*math.exp(H0)*np.sum(abs_rows*envelope*ls*(ls+1)/2)**2/(N0**2*R*M/(4*K))
    angle=np.arccos(mu[::-1])
    avg_planar=np.average(np.trapezoid(speed_isotropic[:,::-1],angle,axis=1)/(angle[-1]-angle[0]),
                         weights=A*iso**2*x)*C_SI/1000

    # Explicit meridional circuit: r=.35R to .85R and theta=pi/4 to 3pi/4.
    y,w=leggauss(192)
    z=.60+.25*y
    _,_,AA,NN,_=background(star,z*R)
    ff,_=radial_fields(z,ls,c,R)
    ang,_=angular(np.array([math.sqrt(.5)]),ls)
    flux=abs(2*.25*R*np.dot(w,-16*math.pi*E0*AA*(ff@ang[0])/NN**3))
    _,_,_,Nends,_=background(star,np.array([.35,.85])*R)
    flight=2*.25*R*np.dot(w,AA/NN)+math.pi/2*R*np.dot([.35,.85],1/Nends)
    clock=float(Nends[-1])
    return dict(tov_step_km=dr,radial_order=nr,angular_modes=modes,stream_amplitude_scale=scale,
                R_areal_km=float(R),R_proper_km=float(Rproper),ADM_mass_solar=float(M/MSUN_KM),
                rest_mass_solar=float(Mb/MSUN_KM),compactness=float(M/R),central_sound_speed_c=math.sqrt(PC*2/(NC+2*PC)),
                eigenvalue_lambda=eigen,eigenvalue_without_twist=bare_eigen,galerkin_residual=res,
                energy_stream_dimensionless=PSI_ENERGY_REF*scale,Qt_amplitude=16*math.pi*PSI_ENERGY_REF*scale,
                max_meridional_U=float(np.max(U)),
                sampled_isotropic_planar_speed_mean_km_s=float(avg_planar),
                max_twist_to_matter_sampled=float(np.max(ratio)),global_twist_to_matter_bound=float(ratio_bound),
                sampled_N_times_shift=float(np.max(shift)),
                global_shift_bound_frozen_metric=float(shift_bound),
                meridional_loop_flatter_null_proper_us=float(clock*(flight-flux)*1e9/C_SI),
                meridional_loop_sagnac_us=float(2*clock*flux*1e9/C_SI),
                loop_connection_fraction=float(flux/flight))


def constant_drive_control():
    star=tov(.01)
    R=star[-1,0]
    _,c,res,ls=ground(star,12,1,forced=True)
    x=np.linspace(.0005,.9995,2001)
    f,df=radial_fields(x,ls,c,R)
    f,df=f[:,0]/math.sqrt(4/3),df[:,0]/math.sqrt(4/3)
    n,h,A,N,_=background(star,R*x)
    return dict(forcing_Cprime=1.,psi_baryon_max=float(np.max(f)),galerkin_residual=res,
                max_V2_twist_potential=float(np.max(16*math.pi*n*h*(R*x)**2)),
                speed_max=float(np.max(np.maximum(2*abs(f)/(N*n*(R*x)**2),abs(df)/(N*n*A*R*x)))))


def report():
    return dict(refinement=[calibration(dr,nr,nh) for dr,nr,nh in ((.04,6,3),(.02,8,4),(.01,10,5))],
                half_amplitude=calibration(.01,10,5,.5),
                constant_drive_validation=constant_drive_control(),
                scope="leading perturbative modes, not nonlinear GRNS reproduction or dynamical stability",
                physical_independent_bit="NOT_DEMONSTRATED")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    opt=p.parse_args()
    data=report()
    opt.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    r=data["refinement"][-1]
    print(f"Meridional mode: max twist/matter={r['max_twist_to_matter_sampled']:.9g}; "
          f"fast loop={r['meridional_loop_flatter_null_proper_us']:.9f} us; "
          f"directional difference={r['meridional_loop_sagnac_us']:.9f} us; "
          "physical independent bit NOT_DEMONSTRATED")
