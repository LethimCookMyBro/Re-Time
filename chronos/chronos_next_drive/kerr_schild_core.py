"""Smooth single-sheet Kerr–Schild controls and ray-wise NEC projection."""
from dataclasses import dataclass
from math import floor, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss


def _integral(f,a,b,n=128):
    z,w=leggauss(n)
    return (b-a)/2*float(w@f(a+(z+1)*(b-a)/2))


def _ell(r,r0,b):
    return .5*np.log1p((r-r0)*(r+r0)/(r0*r0+b*b))


def projection_floor(r0,r1,b,mass=1.,ratio=None,n=96):
    """Sharp infimum of sup(-Xi)_+ for F/r: 0 -> mass along a fixed ray."""
    if not (0<=r0<r1 and r0*r0+b*b>0 and mass>0 and (ratio is None or ratio>0)):
        raise ValueError('invalid ray endpoints or pressure ratio')
    ell1=_ell(r1,r0,b)
    weight=lambda r:(r*r+b*b)**2/r**2
    if ratio is None:
        I=_integral(lambda r:weight(r)*_ell(r,r0,b),r0,r1,n)
    else:
        # Split exactly where the optical-length tent changes slope.
        split=sqrt(r0*r0+(r0*r0+b*b)*np.expm1(2*ell1*ratio/(1+ratio)))
        I=_integral(lambda r:weight(r)*_ell(r,r0,b),r0,split,n)
        I+=_integral(lambda r:weight(r)*ratio*_ell(r1,r,b),split,r1,n)
    return float(mass/I)


def projection_exposure_floor(r0,r1,b,mass=1.):
    """Sharp infimum of integrated negative Xi with optical measure r dr/Sigma."""
    if not (0<r0<r1 and mass>0):
        raise ValueError('require a finite positive-radius collar')
    W=(r1**3-r0**3)/3+2*b*b*(r1-r0)+b**4*(1/r0-1/r1)
    return mass/W


def strongest_ray(a,r0,r1,n=96):
    """Unique minimizer of the one-sided deposit moment over b²."""
    if not (a>0 and 0<r0<r1):
        raise ValueError('the fixed-collar search needs positive r0')
    def slope(y):
        def f(r):
            d=(r-r0)*(r+r0)/(r0*r0+y)
            return (r*r+y)/r**2*(np.log1p(d)-d/2)
        return _integral(f,r0,r1,n)
    y=0. if slope(0.)>=0 else a*a if slope(a*a)<=0 else _bisect(slope,0.,a*a)
    b=sqrt(y)
    return dict(b=b,cos_theta=b/a,sharp_infimum=projection_floor(r0,r1,b,n=n))


def smooth_deposit_ceiling(r0,r1,b,epsilon,mass=1.,ratio=None,n=256):
    """Normalize a C∞ deposit minorant; upper bound on sup(-Xi)_+."""
    if epsilon<=0:
        raise ValueError('require a positive smoothing width')
    sharp=projection_floor(r0,r1,b,mass,ratio,n)
    L=_ell(r1,r0,b)
    def integrand(r):
        l=_ell(r,r0,b)
        u=l*np.exp(-epsilon*L/l)
        if ratio is None:
            y=u*np.exp(-epsilon*(r1-r0)/(r1-r))
        else:
            v=ratio*_ell(r1,r,b)*np.exp(-epsilon*L/_ell(r1,r,b))
            lo,hi=np.minimum(u,v),np.maximum(u,v)
            rel=np.divide(lo,hi,out=np.zeros_like(lo),where=hi>0)
            y=lo*np.exp(-epsilon*np.log1p(rel**(1/epsilon)))
        return (r*r+b*b)**2*y/r**2
    I=_integral(integrand,r0,r1,n)
    return dict(epsilon=epsilon,sharp_infimum=sharp,ceiling=float(mass/I))


@dataclass(frozen=True)
class Profile:
    a: float
    join: float
    ramp: float
    center: float
    width: float
    depth: float
    mass: float=1.

    def __post_init__(self):
        if not (0<self.a<self.mass and 0<self.width<=self.center/2.5
                and self.center+self.width<=self.ramp<self.join and self.depth>=0):
            raise ValueError('require smooth disjoint bump and positive deposit')

    def jets(self,r):
        """m, dm/dr, d²m/dr²; exact flat and exact outer Kerr intervals."""
        r=np.asarray(r)
        d=self.join-self.ramp
        t0=(r-self.ramp)/d
        t=np.clip(t0,1e-12,1-1e-12)
        p,q=np.exp(-1/t),np.exp(-1/(1-t))
        f=p/(p+q)
        inr=(t0>0)&(t0<1)
        ft=(1/t**2+1/(1-t)**2)
        ftt=-2/t**3+2/(1-t)**3
        f1=f*(1-f)*ft
        f2=f*(1-f)*((1-2*f)*ft*ft+ftt)
        u=(r-self.center)/self.width
        mask=abs(u)<1
        v=np.clip(u,-1+1e-12,1-1e-12)
        q0=1-v*v
        b=np.where(mask,np.exp(1-1/q0),0.)
        B1=-2*v/q0**2
        B2=-2/q0**2-8*v*v/q0**3
        amp=self.depth*self.center
        return (self.mass*np.where(t0<=0,0.,np.where(t0>=1,1.,f))-amp*b,
                self.mass*np.where(inr,f1,0.)/d-amp*b*B1/self.width,
                self.mass*np.where(inr,f2,0.)/d**2-amp*b*(B1**2+B2)/self.width**2)

    def delta(self,r):
        return r*r+self.a*self.a-2*r*self.jets(r)[0]


def eigen_sources(profile,r,costheta):
    """Canonical type-I 8pi rho and transverse null contraction Xi."""
    m,m1,m2=profile.jets(r)
    b2=(profile.a*costheta)**2
    S=r*r+b2
    rho=2*r*r*m1/S**2
    Xi=(2*(r*r-b2)*m1-r*S*m2)/S**2
    return rho,Xi


def _bisect(f,lo,hi):
    if not f(lo)<=0<=f(hi):
        raise ValueError('the stationary point is not bracketed')
    for _ in range(58):
        m=(lo+hi)/2
        if f(m)<0:lo=m
        else:hi=m
    return (lo+hi)/2


def thresholds(p):
    """Exact axial chronology threshold and the earlier KS slicing failure."""
    out={}
    for axial,key in ((False,'ks_slice'),(True,'chronology')):
        def dlog(u):
            r=p.center+p.width*u
            return 1/r+(2*r/(r*r+p.a*p.a) if axial else 0)+2*u/(p.width*(1-u*u)**2)
        u=_bisect(dlog,-1+1e-8,0.)
        r=p.center+p.width*u
        limit=r/(2*p.center*np.exp(1-1/(1-u*u)))
        if axial:limit*=1+(r/p.a)**2
        out[key]=float(limit)
        out[key+'_r']=float(r)
    return out


def time_norms(p,r,costheta=0.):
    """Inverse norm of dT and of the patched BL-in-the-negative-band time."""
    r=np.asarray(r)
    if np.any(r<=0):
        raise ValueError('use positive oblate radius; the flat disk uses Cartesian time')
    m=p.jets(r)[0]
    S=r*r+p.a*p.a
    sig=r*r+(p.a*costheta)**2
    D=S-2*m*r
    ks=-1-2*m*r/sig
    mask=m<0
    # Avoid evaluating the BL quotient on exterior Killing horizons.
    denom=np.where(mask,sig*D,1.)
    patched=np.where(mask,-(S*S-p.a*p.a*D*(1-costheta**2))/denom,ks)
    return ks,patched


def controls(a=.05):
    """Subinner matching benchmark and distinct horizonless exterior control (M=1)."""
    rm=a*a/(1+sqrt(1-a*a))
    r=.99985*rm
    return (Profile(a,r,.81*r,.6*r,.2*r,1.),
            Profile(a,3.,2.5,.6*a,.2*a,1.6))


def orbit(p):
    """A closed-in-space future timelike Killing geodesic with decreasing T."""
    th=thresholds(p)
    if p.depth<=th['chronology']:
        raise ValueError('no timelike return at or below chronology threshold')
    a=p.a
    r=th['chronology_r']
    H=float(p.jets(r)[0]/r)
    gpp=r*r+a*a+2*H*a*a
    er=-gpp/(-2*H*a+sqrt(p.delta(r)))/2
    def dnorm(r):
        m,m1,_=p.jets(r)
        return 2*r+2*(a-er)**2*(m1/r-m/r**2)
    # Beyond the left edge dnorm first changes sign from positive to negative.
    # Use a sampled negative minimum only to bracket the exact stationary point.
    grid=np.linspace(p.center-p.width,p.center+p.width,257)
    def norm(r):return r*r+a*a-er*er+2*(a-er)**2*p.jets(r)[0]/r
    j=int(np.argmin(norm(grid)))
    if j==0 or j==len(grid)-1:
        raise ValueError('negative geodesic minimum was not resolved')
    r=_bisect(dnorm,grid[j-1],grid[j+1])
    H=float(p.jets(r)[0]/r)
    v2=float(norm(r))
    return dict(radius=r,epsilon=er,null_orientation=float(a-er),courier_norm=v2,
                stationary_derivative=float(dnorm(r)),time_shift=-2*pi*er,
                station_proper_shift=-2*pi*er*sqrt(1-2*H),
                courier_elapsed=2*pi*sqrt(-v2))


def exterior_return(p,station):
    """Piecewise future timelike route when ∂T is globally timelike."""
    if not (p.ramp>2*p.mass and station>p.join):
        raise ValueError('requires horizonless radial deposit and an exterior station')
    o=orbit(p)
    hp=p.mass/p.ramp
    C=(1+2*hp)/(1-2*hp)+1
    transit=2*C*(station-o['radius'])
    turns=floor(transit/(-o['time_shift']))+2
    ret=transit+turns*o['time_shift']
    return dict(station=station,radial_T_per_r=C,connector_total_T=transit,turns=turns,
                radial_norm_upper=-C*C+1+2*hp*(C+1)**2,
                coordinate_shift=ret,station_proper_shift=ret*sqrt(1-2*p.mass/station))


def inward_access(p,station):
    """Equatorial free infall E>1,L=aE; rationalized across both Kerr roots."""
    a,M=p.a,p.mass
    u=orbit(p)['radius']
    rm=a*a/(M+sqrt(M*M-a*a))
    rp=2*M-rm
    if not (p.join<rm<rp<station):
        raise ValueError('requires a strictly subinner fill and an exterior launch')
    E=1.15*sqrt(1+(a/u)**2+2*p.depth*p.center/u)
    def velocities(r):
        S=r*r+a*a
        f=np.sqrt(E*E-p.delta(r)/(r*r))
        T=S/(r*r*(E+f))+f
        phi=a/(r*r*(E+f))+a*f/S
        return f,T,phi
    cuts=sorted({u,p.center+p.width,p.ramp,p.join,rm,rp,station})
    tau=sum(_integral(lambda r:1/velocities(r)[0],l,h) for l,h in zip(cuts,cuts[1:]))
    T=sum(_integral(lambda r:velocities(r)[1]/velocities(r)[0],l,h) for l,h in zip(cuts,cuts[1:]))
    r=np.asarray(cuts)
    f,Tdot,phi=velocities(r)
    q=r*r/(r*r+a*a)
    nv=-Tdot*Tdot+q*f*f+(r*r+a*a)*phi**2+2*p.jets(r)[0]/r*(Tdot-q*f-a*phi)**2
    return dict(launch=station,received_radius=u,energy=E,angular_momentum=a*E,
                elapsed_tau=tau,elapsed_T=T,minimum_inward_radial_speed=float(f.min()),
                norm_residual=float(np.max(abs(nv+1))),outward_trapped_slab=True)
