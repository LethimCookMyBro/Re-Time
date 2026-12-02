"""Retarded linear scalar control at the finite-v branch of exact Kerr (M=1)."""
from math import cos, exp, hypot, log, log10, sqrt

import numpy as np
from numpy.polynomial.legendre import legval

from kerr_packet_gate import Kerr, gauss


def optical_advance(k, order=128):
    """Maximum decrease in advanced coordinate between the two Kerr roots."""
    def slope(r):
        s = k.S(r)
        return k.a**2 / (s + np.sqrt(s*s-k.a**2*k.delta(r)))
    return float(gauss(slope,k.rm,k.rp,order))


def corner_sphere(k,r):
    """Intrinsic distortion and null expansions of a regular (v,r) Kerr sphere."""
    if not r>0:
        raise ValueError("positive Boyer–Lindquist radius required")
    s,d=k.S(r),k.delta(r)
    area2=.5*float(gauss(lambda c:np.sqrt(s*s-k.a**2*d*(1-c*c)),-1.,1.,96))
    A=s*s-k.a**2*d
    dA=4*r*s-2*k.a**2*(r-1)
    Keq=(1+k.a**2/r**2-k.a**2*d/A)/r**2
    return dict(r=r,area_radius=sqrt(area2),normalized_equatorial_curvature=area2*Keq,
                normalized_equatorial_axis=sqrt(A/area2)/r,
                expansion_in=-dA/(2*r*r*sqrt(A)),expansion_out=d*dA/(2*A**1.5))


def pole_mode(k, basis, theta):
    """Top eigenpair of L_theta + (a*kappa)^2 sin(theta)^2; even m=0."""
    l = np.arange(1,2*basis+1,dtype=float)
    b = l / np.sqrt((2*l-1)*(2*l+1))
    x = np.diag(b,1)+np.diag(b,-1)
    j = np.arange(0,2*basis,2)
    v = (k.a*k.kappa)**2
    mat = v*(np.eye(basis)-(x@x)[np.ix_(j,j)])-np.diag(j*(j+1))
    values,vectors = np.linalg.eigh(mat)
    c = vectors[:,-1]*np.sign(vectors[0,-1])
    coeff = np.zeros(2*basis)
    coeff[j] = c*np.sqrt((2*j+1)/2)
    return float(values[-1]),float(legval(cos(theta),coeff))


def _frozen(log_h,w,A,c,h):
    # Exact constant-coefficient step for H''+AH'=cH; w=H'/H.
    gap = hypot(A,2*sqrt(c))
    p = 2*c/(gap+A)
    n = -A-p
    x = (w-n)/gap
    y = (1-x)*exp(-gap*h)
    return log_h+p*h+log(x+y),(p*x+n*y)/(x+y)


def moment_transfer(k, lam, zmax=24., cells=4800):
    """BVP regular at the outer horizon, evaluated at real Laplace s=kappa."""
    if lam <= 0 or zmax < 12 or cells < 64:
        raise ValueError("positive angular eigenvalue and resolved tortoise interval required")
    z = np.linspace(-zmax,zmax,cells+1)
    x = 1/(1+np.exp(z))
    mid = 1/(1+np.exp((z[:-1]+z[1:])/2))
    r = k.rm+k.gap*x
    rmid = k.rm+k.gap*mid
    A,A_mid = k.S(r)/k.S(k.rm),k.S(rmid)/k.S(k.rm)
    q = x*(1-x)
    P = lam+2*k.kappa*r
    low = np.minimum(q[:-1],q[1:])*P[1:]
    high = np.where(z[:-1]*z[1:]<=0,.25,np.maximum(q[:-1],q[1:]))*P[:-1]
    C_mid = mid*(1-mid)*(lam+2*k.kappa*rmid)
    h = 2*zmax/cells
    out=[]
    for damp,force in ((A_mid,C_mid),(A[:-1],low),(A[1:],high)):
        g=w=0.
        for b,c in zip(damp,force,strict=True):
            g,w=_frozen(g,w,b,c,h)
        out.append(g)
    tail=float(P[0]+2*k.kappa*(k.rp-r[0]))*(zmax+2.5)*exp(-zmax)
    return dict(log_gain=out[0],log_gain_lower=out[1],log_gain_upper=out[2]+tail,
                log_truncation_bound=tail)


def bump(x):
    """Unit support smooth pulse and first two derivatives."""
    q=x*(1-x)
    y=np.exp(4-1/q)
    ell=(1-2*x)/(q*q)
    return y,y*ell,y*(ell*ell-2/q**2-2*(1-2*x)**2/q**3)


def moments(k, width=1., delay=1.25, width_nodes=160, timing_error=.002):
    """Compact base and derivative pair, normalized by the same incident flux."""
    if not 0<width<delay or not abs(timing_error)<delay-width:
        raise ValueError("both lobes must remain disjoint and compact after launch")
    kap=k.kappa
    mean, moment, derivative, e0, e1 = gauss(
        lambda x: np.stack((bump(x)[0],bump(x)[0]*np.exp(-kap*width*x),
                            bump(x)[1]*np.exp(-kap*width*x),bump(x)[1]**2,bump(x)[2]**2),axis=-1),
        0.,1.,width_nodes)
    amp=exp(-kap*delay)
    norm=width*sqrt(e0/((1+amp*amp)*e1))
    normalized_residual=abs(np.expm1(-kap*timing_error))
    return dict(base_moment=float(width*moment),base_area=float(width*mean),
                base_flux=float(e0/width), derivative_moment_relative_error=float(abs(derivative/(kap*width*moment)-1)),
                notch_early_ratio=amp,notch_flux_matched_scale=norm,
                notch_to_base_flux=float(norm**2*(1+amp*amp)*e1/(width**2*e0)),
                matched_notch_moment_relative_to_base=float(abs(norm*(amp*derivative-amp*kap*width*moment)/(width*moment))),
                timing_error=timing_error, timing_residue_over_single_delayed_lobe=float(normalized_residual),
                timing_residue_over_original=float(norm*kap*amp*normalized_residual))


def kerr_run(a, basis=28, cells=4800, zmax=24.):
    k=Kerr(a)
    lam, y = pole_mode(k,basis,np.pi/2)
    m = moments(k)
    g = moment_transfer(k,lam,zmax,cells)
    log_chi = (g['log_gain']+log(m['base_moment']*y*(lam+2*k.kappa*k.rm)/(2*k.S(k.rm))))/log(10)
    return dict(a=a,r_inner=float(k.rm),kappa=float(k.kappa),
                max_coordinate_advance=optical_advance(k),
                top_eigenvalue=lam,normalized_angular_at_equator=y,
                log10_abs_late_chi_coefficient=log_chi,
                log10_principal_weyl_equator=-3*log10(k.rm),
                log10_principal_weyl_min=-1.5*log10(k.S(k.rm)),
                **g,**m)
