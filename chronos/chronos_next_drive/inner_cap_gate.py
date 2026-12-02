"""Necessary conditions for an outgoing cap to an exact inner Kerr cut (M=1)."""
from dataclasses import dataclass
from math import asinh, atan, erf, exp, isfinite, log, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss


@dataclass(frozen=True)
class InnerCut:
    spin: float = .05
    fraction: float = .9
    def __post_init__(self):
        if not (0 < self.spin < 1 and 0 < self.fraction <= 1):
            raise ValueError("require a subextremal spin and 0 < r/r_- <= 1")
        a2=self.spin**2
        rp=1+sqrt(1-a2)
        rm=a2/rp
        r=self.fraction*rm
        delta=(rp-r)*rm*(1-self.fraction)
        A0=r**4+a2*r*r+2*a2*r
        B=a2*delta
        d=sqrt(B/A0)
        R2=.5*(sqrt(A0+B)+sqrt(A0)*asinh(d)/d) if B>0 else sqrt(A0)
        for n,v in dict(a2=a2,rp=rp,rm=rm,r=r,delta=delta,A0=A0,B=B,R2=R2,
                        R=sqrt(R2),S=r*r+a2).items():
            object.__setattr__(self,n,v)

    def A(self,x):
        return self.A0+self.B*x*x

    def Ar(self,x):
        return 4*self.r**3+2*self.a2*(self.r*(1+x*x)+1-x*x)

    def sig(self,x):
        return self.r**2+self.a2*x*x

    def area_label(self,x):
        d=sqrt(self.B/self.A0)
        return (.5*(x*np.sqrt(self.A(x))+sqrt(self.A0)*np.arcsinh(d*x)/d)/self.R2
                if d>0 else x)

    def polar_label(self,z):
        z=np.asarray(z,dtype=float)
        if not np.all(np.isfinite(z)&(abs(z)<=1)):
            raise ValueError("area label must lie on the two-sphere")
        lo=np.zeros_like(z)
        hi=np.ones_like(z)
        for _ in range(53):
            m=(lo+hi)/2
            below=self.area_label(m)<abs(z)
            lo,hi=np.where(below,m,lo),np.where(below,hi,m)
        return np.where(abs(z)==1,z,np.sign(z)*(lo+hi)/2)

    def slope(self,x):
        # Future outgoing n paired with ingoing E=1 and g(l,n)=-1.
        return self.R*self.delta*self.Ar(x)/(8*self.A(x)**1.5)

    def axial_norm(self,x):
        return self.A(x)*(1-x*x)/(self.sig(x)*self.R2)

    def komar_integrand(self,x):
        r2=self.r*self.r
        h=self.sig(x)
        return (1-x*x)*(self.S*(r2-self.a2*x*x)/h**2+2*r2/h)

    def komar_primitive(self,x):
        return 2*x+(1-x*x)*self.S*x/self.sig(x)

    def k_profile(self,z,derivative=False):
        """H(z)/(1-z²), H=R_A² Ω_phi in fixed final-area labels."""
        x=self.polar_label(z)
        z=np.asarray(z,dtype=float)
        h=self.sig(x); A=self.A(x); xp=self.R2/np.sqrt(A)
        t=self.S*(self.r**2-self.a2*x*x)/h**2+2*self.r**2/h
        end=abs(z)==1
        q=np.where(end,1.,1-z*z)
        v=self.spin*xp*t*np.where(end,xp,(1-x*x)/q)
        if not derivative:
            return v
        if np.any(end):
            raise ValueError("differentiate interior labels; endpoint value is finite")
        tx=-2*self.S*self.a2*x/h**2-4*self.a2*x*(
            self.S*(self.r**2-self.a2*x*x)/h**3+self.r**2/h**2)
        Hx=self.spin*xp*((1-x*x)*(tx-t*self.B*x/A)-2*x*t)
        return v,Hx*xp/q+2*z*v/q


def _unit(n):
    x,w=leggauss(n)
    return (1+x)/2,w/2


def hawking_mass(cut,n=160):
    """Boost-invariant Hawking mass of the fixed-(v,r) cut."""
    t,w=_unit(n)
    end=atan(cut.spin/cut.r)
    x=cut.r/cut.spin*np.tan(t*end)
    # x=(r/a)tan t removes the equatorial 1/Sigma layer exactly.
    I=end/(cut.spin*cut.r)*float(w@(cut.Ar(x)**2/cut.A(x)**1.5))
    return .5*cut.R*(1-cut.delta*I/16)


def first_mass_zero(spin,n=160):
    """Unique zero in [.9 r_-,r_-] when the lower end is negative."""
    lo,hi=.9,1.
    if hawking_mass(InnerCut(spin,lo),n)>=0:
        return None
    for _ in range(47):
        mid=(lo+hi)/2
        lo,hi=((mid,hi) if hawking_mass(InnerCut(spin,mid),n)<0 else (lo,mid))
    f=(lo+hi)/2
    rm=InnerCut(spin).rm
    return dict(fraction=f,relative_deficit_scaled=(1-f)/spin**3,
                radial_gap=rm*(1-f),radial_gap_scaled=rm*(1-f)/spin**5)


def direct_negative_bound(cut):
    """Lower bound on delta*I/16 using only x ∈ [0,r/a]."""
    x=cut.r/cut.spin
    return cut.delta*cut.spin**3*(1-cut.r)**2*(1-x*x)**2/(8*cut.r*cut.S**3)


def affine_cut_gate(cut):
    """Constant relative boost on terminal Kerr cut; angular boosts use m_H instead."""
    r=cut.r
    # Integral of the conjugate expansion, with g(L,U)=-2.
    lower=cut.S*(1+r)*atan(cut.spin/r)/(cut.spin*r)-(1-r)
    p=cut.slope(0.)
    return dict(length_lower_times_boost=lower,length_upper_times_boost=cut.R/p if p else None,
                ratio=lower*p/cut.R)


def constant_frame_affine_zero(spin):
    lo,hi=.9,1.
    if affine_cut_gate(InnerCut(spin,lo))['ratio']<=1:
        return None
    for _ in range(47):
        mid=(lo+hi)/2
        lo,hi=(mid,hi) if affine_cut_gate(InnerCut(spin,mid))['ratio']>1 else (lo,mid)
    f=(lo+hi)/2
    return dict(fraction=f,radial_gap=InnerCut(spin).rm*(1-f))


def signed_inverse(cut,z,n=128,split=.01):
    """Czimek axial transport only: two helicities, both temporal signs."""
    z=np.atleast_1d(np.asarray(z,dtype=float))
    if not (split>0 and isfinite(split)):
        raise ValueError("positive smoothing for temporal-sign split required")
    u,w=_unit(n)
    t=u*u
    zt=z[:,None]*t
    if not np.all(abs(z)<=1):
        raise ValueError("area labels outside chart")
    k,kp=cut.k_profile(zt,True)
    h=np.sqrt(1+zt*zt)
    I=(k*h)@(w*2*t)
    Ip=((kp*h+k*zt/h)*t)@(w*2*t)
    Q=1+z*z
    f=I/(4*Q**1.5)
    fp=Ip/(4*Q**1.5)-3*z*f/Q
    s=np.hypot(f,split)
    # Stable positive split even for opposite-sign small weights.
    pos0=np.where(f>=0,(s+f)/2,1.)
    neg0=np.where(f<0,(s-f)/2,1.)
    pos=np.where(f>=0,pos0,split**2/(4*neg0))
    neg=np.where(f<0,neg0,split**2/(4*pos0))
    k_target=cut.k_profile(z)
    return dict(F=f,positive=pos,negative=neg,north_plus=(1+z)**4*pos,
                north_reverse=(1+z)**4*neg,south_plus=(1-z)**4*pos,
                south_reverse=(1-z)**4*neg,
                reduced_residual=4*z*Q*fp+6*(1+3*z*z)*f-k_target)


def standard_sign_test(cut,n=192):
    """Dual witness w=1+5z²; nonnegative controls must give nonnegative integral."""
    x,w=_unit(n)
    z=cut.area_label(x)
    G=cut.komar_primitive(x)-2*x
    # Integrate the exact Komar derivative by parts.
    weighted=2*cut.spin*float(w@(2*(1+5*z*z)-10*z*G*np.sqrt(cut.A(x))/cut.R2))
    return dict(weighted_target=weighted,dual_min_weight=2/27,dual_max_weight=6.,
                reversed_weight_L1_lower=max(0.,-weighted/6))


def reset_capacity(R,p):
    """Unsigned transfer capacity for closed rotating pulses with R'_0=1."""
    p=np.asarray(p,dtype=float)
    if not np.all((p>0)&(p<=1)) or not R>0:
        raise ValueError("positive terminal slope no larger than the unit start")
    d=-np.log(p)
    I=np.sqrt(pi*d)*np.exp(d)*np.vectorize(erf,otypes=[float])(np.sqrt(d))/8
    return R*R*np.sqrt(4*d*I)


def reset_belt_test(cut,x_b=.1,n=128,boost=1.):
    """Exact target belt vs closed rotating pulses, even with changing reference cuts."""
    if not 0<x_b<1:
        raise ValueError("proper belt boundary required")
    z_b=float(cut.area_label(x_b))
    u,w=_unit(n)
    x=cut.polar_label(u*z_b)
    edge=float(reset_capacity(cut.R,boost*cut.slope(x_b)))
    bulk=2*z_b*float(w@reset_capacity(cut.R,boost*cut.slope(x)))
    h=float(cut.axial_norm(x_b))
    H=2*cut.spin*cut.komar_primitive(x_b)
    return dict(x_boundary=x_b,area_label_boundary=z_b,target_belt=H,capacity_at_edge=edge,volume_bound=bulk,
                baseline_axial_norm_at_edge=h,
                upper_any_closed_reference_sequence=h*edge+bulk,
                upper_round_only=(1-z_b*z_b)*edge+bulk)


def closed_family_boost_limit(cut,x_b=.6,n=96):
    """Necessary limit on a constant physical terminal/vertex affine normalization."""
    lo,hi=.001,1.
    def m(b):
        v=reset_belt_test(cut,x_b,n,b)
        return v['upper_any_closed_reference_sequence']-v['target_belt']
    if not m(lo)>0>m(hi):
        raise ValueError("no bracket for this boost diagnostic")
    for _ in range(42):
        b=(lo+hi)/2
        lo,hi=(b,hi) if m(b)>0 else (lo,b)
    return (lo+hi)/2


def closed_family_mode_floor(cut,x_b=.0276,n=192):
    """Necessary |m| ceiling if closed pulses can change azimuthal harmonic."""
    q=reset_belt_test(cut,x_b,n)
    boundary=q['baseline_axial_norm_at_edge']*q['capacity_at_edge']
    return max(0.,2*(q['target_belt']-boundary)/q['volume_bound'])


def prescribed_round_inverse_ratio(cut):
    """Equator demand/capacity for the particular positive-split reconstruction."""
    f0=float(cut.k_profile(0.))/6
    return 2*np.hypot(f0,.01)/float(reset_capacity(cut.R,cut.slope(0.)))


def cap_gates(cut,n=160):
    m=hawking_mass(cut,n)
    x,w=_unit(n)
    p=cut.slope(x)
    pf=cut.slope(0.)
    if not (np.all((p>0)&(p<=1)) and 0<pf<1):
        raise ValueError("terminal slopes are incompatible with this unit-slope vertex control")
    F=float(w@(np.log(1/p)*np.sqrt(cut.A(x))))/cut.R2
    eq=cut.axial_norm(0.)
    logratio=-log(pf)
    hnormal=log(eq)
    ell=2*hnormal**2/(8*logratio)
    return dict(spin=cut.spin,fraction=cut.fraction,r=cut.r,R_A=cut.R,hawking_mass=m,
                negative_integral_lower=direct_negative_bound(cut),
                cross_focusing_BF_lower=max(0.,-4*m/cut.R),
                uniform_affine_tip_F_given_unit_slopes=F,
                B_lower_given_unit_slopes=max(0.,-4*m/cut.R)/F,
                eq_axial_eigenfactor=eq,eq_outgoing_slope=pf,
                flat_collar_radius_ratio_upper=exp(-ell),
                constant_frame_affine_lengths=affine_cut_gate(cut),
                reset_transport=reset_belt_test(cut,.1,n),standard_temporal_sign=standard_sign_test(cut,n))
