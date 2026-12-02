"""Transparent free Weyl leads for e^{-i omega t}; no magnetic interior.

Reduced H=-i sigma_x d_rho+(m/rho)sigma_y-i sigma_z d_z, regular axis
gauge A_phi=0; the physical spinor includes rho^-1/2 and angles m-/+1/2.
Run: uv run --offline --no-project --with numpy==2.5.3 --with scipy==1.18.1 python -B lead_oracle.py
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy import integrate,special


def retarded_p(omega,transverse):
    """Outward p, analytic above the real axis, p~omega there."""
    z=np.asarray(omega,dtype=complex); b=np.asarray(transverse,dtype=float)
    if (np.any(~np.isfinite(z)) or np.any(z.imag<0) or np.any(~np.isfinite(b))
            or np.any(b<0)): raise ValueError('finite retarded omega, finite transverse>=0')
    # Enforce the UPPER lip including when supplied a negative signed zero.
    z=z.real+1j*(z.imag+0.)
    return np.sqrt(z-b)*np.sqrt(z+b)


def axial_cap(omega,kappa):
    """Return p and incoming/outgoing ratio in the signed regular Hankel basis.

    Top is sqrt(kappa*rho) J_{m-1/2}, bottom is i sqrt(kappa*rho)
    J_{m+1/2}; (u,d)=(1,r) at +z, (r,1) at -z. d_normal=i*p on traces.
    """
    p=retarded_p(omega,kappa)
    den=np.asarray(omega)+p
    r=np.divide(kappa,den,out=np.zeros_like(p),where=den!=0)
    return p,r


def cylindrical_side(omega,kz,m,R):
    """Free infinite cylinder exterior (all z): p, incoming/outgoing ratio
    in sigma_x characteristics, and top DtN on the reduced half-density.
    At an exact branch point request Im(omega)>0 for limiting absorption.
    """
    if not (math.isfinite(R) and R>0 and math.isfinite(m) and float(m-.5).is_integer()):
        raise ValueError('positive R and half-odd integer m required')
    z=np.asarray(omega,dtype=complex); k=np.asarray(kz,dtype=float)
    p=retarded_p(z,np.abs(k));nu=int(m-.5)
    if np.any(p==0): raise ValueError('radial glancing mode: take upper half-plane limit')
    h=special.hankel1e(nu,p*R); h1=special.hankel1e(nu+1,p*R)
    # Equivalent eigenvectors keep the upper/lower ratio regular near grazing.
    take=np.abs(z+k)>=np.abs(z-k)
    u=np.where(take,z+k,p)*h; v=1j*np.where(take,p,z-k)*h1
    r=(u-v)/(u+v)
    dtn=(nu+.5)/R-p*(h1/h)
    return p,r,dtn


def gaussian_overlap(omega,L,a=1.):
    """m=1/2, top Gaussian characteristic; overlap after OPEN axial propagation.
    Not a flux-normalized S element or a closed loop. kappa weight is
    2*a²*kappa*exp[-(a*kappa)^2], norm 1. Includes evanescent modes.
    """
    if not (math.isfinite(L) and L>=0 and math.isfinite(a) and a>0): raise ValueError('invalid spacing/width')
    if not np.isfinite(omega) or np.imag(omega)<0: raise ValueError('retarded frequency required')
    u=L/(2*a)
    return np.exp(1j*omega*L)*(1-np.sqrt(np.pi)*u*special.erfcx(u-1j*a*omega))


def _spectrum_quad(f,kcut):
    split=([kcut] if 0<kcut<12 else [])
    return integrate.quad(f,0,12,points=split,epsabs=3e-13,epsrel=3e-13,limit=150)[0]


def _flux_y(y):
    # Integral over the two-spinor regular Hankel basis. On propagating
    # modes the axial current / outgoing characteristic intensity is 1-|r|².
    return _spectrum_quad(lambda x:2*x*np.exp(-x*x)*(1-abs(axial_cap(y,x)[1])**2),y)


def run():
    ns=[-.5+.0j,complex(-3.,-0.),.5+.0j,3.+.0j,-1.8+.27j,1j,2.1+.4j]
    kk=np.array([0,.25,1.,2.,4.])
    ae=disp=flux=0.;side_pass=0.;wronsk=der=0.
    for z in ns:
        p,r=axial_cap(z,kk)
        ae=max(ae,np.max(abs(p+kk*r-z)),np.max(abs(kk-p*r-z*r)))
        disp=max(disp,np.max(abs(p*p+kk*kk-z*z)))
        assert np.min(p.imag)>=0 and np.max(abs(r))<=1+3e-15
        if z.imag==0:
            out=kk<abs(z);closed=kk>abs(z)
            group=(1-abs(r[out])**2)/(1+abs(r[out])**2)
            flux=max(flux,np.max(abs(group-p[out].real/z.real)),
                     np.max(abs(abs(r[closed])-1),initial=0))
        for m in (-2.5,-.5,.5,3.5):
            for kz in (-1.3,0.,1.3):
                for R in (.8,3.2):
                    p,rs,du=cylindrical_side(z,kz,m,R)
                    side_pass=max(side_pass,abs(rs)-1.)
                    nu=int(m-.5); u=np.sqrt(R)*special.hankel1(nu,p*R)
                    d=np.sqrt(R)*1j*p/(z+kz)*special.hankel1(nu+1,p*R)
                    ux=u/(2*R)+np.sqrt(R)*p*special.h1vp(nu,p*R)
                    der=max(der,abs(ux/u-du))
                    if z.imag==0:
                        j=2*(u.conjugate()*d).real
                        want=4/(np.pi*abs(z+kz)) if abs(z)>abs(kz) else 0.
                        wronsk=max(wronsk,abs(j-want))
    assert ae<2e-14 and disp<2e-14 and flux<1e-14
    assert side_pass<1e-14 and wronsk<2e-10 and der<1e-13
    # Differentiate regular signed-order J waves for both m signs directly.
    reg=0.
    for m in (-3.5,-.5,.5,2.5):
        rho=np.array([.001,.3,1.7,9.]);nu=int(m-.5); kt=1.3
        u,v=[np.sqrt(rho)*special.jv(i,kt*rho) for i in (nu,nu+1)]
        du,dv=[f/(2*rho)+np.sqrt(rho)*kt*special.jvp(i,kt*rho)
               for f,i in [(u,nu),(v,nu+1)]]
        reg=max(reg,np.max(abs(dv+m*v/rho-kt*u)),np.max(abs(-du+m*u/rho-kt*v)))
    assert reg<2e-13
    yvals=[.1,.3,1.,3.,10.]
    lead=[dict(omega_a=y,propagating_spectral_weight=-math.expm1(-y*y),
               net_flux_over_upper_characteristic=_flux_y(y)) for y in yvals]
    for row in lead: assert 0<row['net_flux_over_upper_characteristic']<row['propagating_spectral_weight']<=1
    packets=[]; packet_err=0.
    for L in (1.,4.,10.):
        for z in (0.,.2j,1.,-1.,1+.1j):
            t=gaussian_overlap(z,L)
            f=lambda x:2*x*math.exp(-x*x)*np.exp(1j*L*retarded_p(z,x))
            tq=(_spectrum_quad(lambda x:f(x).real,abs(z.real))
                +1j*_spectrum_quad(lambda x:f(x).imag,abs(z.real)))
            err=abs(t-tq);packet_err=max(packet_err,err)
            packets.append(dict(L_over_a=L,omega_a=[float(z.real),float(z.imag)],
                        top_to_top_overlap=[float(t.real),float(t.imag)],quadrature_error=float(err)))
    assert packet_err<5e-13
    for z in (1.,-1.): assert abs(axial_cap(z,1.)[1])==1.
    for fn,args in ((axial_cap,(-1j,2.)),(axial_cap,(1.,-1.)),(cylindrical_side,(1.,1.,.5,1.)),
                     (cylindrical_side,(2.,1.,0.,1.)),(gaussian_overlap,(0.,-1.))):
        try: fn(*args)
        except ValueError: pass
        else: raise AssertionError('invalid input accepted')
    return dict(convention='Right-handed H=sigma.p, exp(-i omega t). m is half-odd-integer in regular free gauge. Axial incoming/outgoing ratio refers to sigma_z characteristics, with a factor i in the lower Hankel basis; radial ratio to sigma_x in the physical rotated spin basis.',
        retarded_branch='p=sqrt(omega-b)*sqrt(omega+b); real propagating sign(p)=sign(omega), evanescent Im(p)>0. Reverse Weyl chirality requires changing the characteristics.',
        validity='Cap is an infinite flat half-space; side is the exterior of an infinite cylinder with full longitudinal Fourier transform. Independent face symbols do not exactly close a finite cylinder at its edges. Neither continuum response nor normalized Gaussian trace is the charged magnetic two-mouth return matrix.',
        max_axial_eigen_error=float(ae),max_dispersion_error=float(disp),max_axial_current_error=float(flux),
        max_regular_J_recurrence_error=float(reg),max_radial_passivity_excess=float(side_pass),
        max_radial_Wronskian_current_error=float(wronsk),max_independent_derivative_error=float(der),
        gaussian_cap=lead,gaussian_propagation=packets,max_analytic_vs_quadrature=float(packet_err),
        math_sources=['https://dlmf.nist.gov/10.5.E2','https://dlmf.nist.gov/10.6.E2','https://dlmf.nist.gov/10.22.v'])


if __name__=='__main__':
    doc=run()
    out=Path(__file__).with_name('lead-oracle-results.json')
    out.write_bytes((json.dumps(doc,indent=2,allow_nan=False)+'\n').encode())
    assert json.loads(out.read_bytes())==doc
    print('cap current / side current / Gaussian overlap errors',
        doc['max_axial_current_error'],doc['max_radial_Wronskian_current_error'],doc['max_analytic_vs_quadrature'])
