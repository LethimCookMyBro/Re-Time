"""Exact incoming annular vacuum spheres, with literal CR charge projections."""
from __future__ import annotations

import math
import numpy as np

from annular_2pm import pulse
from annular_gh import ANNULUS, annular_coefficients, fields
from ori_ltb import quadrature
from smooth_null_overlap import NORM

WIDTH, R, ETA, _ = ANNULUS
I3 = np.eye(3)


def reference(radius):
    """Monopole at the equator, independent of polarity outside matter."""
    if radius < R + WIDTH:
        raise ValueError("reference radius must enclose the annulus")
    return float((fields(np.asarray(radius), np.asarray(0.), 1)[0]
                  + fields(np.asarray(0.), np.asarray(radius), 1)[0]) / 2)


def incoming_lower(radius, eps, p0):
    """Sufficient analytic lower bound for -g^TT in the full ball, not just the sphere."""
    if radius < R + WIDTH or eps < 0 or p0 > 0:
        raise ValueError("incoming bound requires nonpositive reference and enclosing radius")
    _, _, _, m2, _, _ = annular_coefficients()
    I = math.exp(-4)*((R+WIDTH)**2-R**2)/2
    residual = reference(radius)-p0-4*math.pi*abs(m2)*I-abs(ETA)*math.exp(-8)
    return 1+min(0., residual)*eps*math.exp(-4)/NORM


def expansion_bound(radii, eps, p0, depth=0.):
    """Sufficient bound on both vacuum expansions over an entire radial collar.

    Monotone rectangles enclose the Poisson moments. Use a tolerance reserve
    for floating-point evaluation of the analytic inequalities.
    """
    lo,hi=radii
    if (not all(math.isfinite(x) for x in (lo,hi,eps,p0,depth)) or
            not (hi>=lo>math.hypot(R+WIDTH,depth+1) and eps>=0 and p0<=0 and depth>=0)):
        raise ValueError("a vacuum incoming collar is required")
    radius_min=math.sqrt(lo*lo-(depth+1)**2)
    radius_max=math.sqrt(hi*hi-depth**2)
    _,_,_,m2,m0,_=annular_coefficients()
    N=2048  # partitions the increasing and decreasing halves exactly
    k=np.linspace(0.,1.,N+1)
    a,b=(R+WIDTH*k[:-1]),(R+WIDTH*k[1:])
    shape=pulse(k)*NORM
    low=np.minimum(shape[:-1],shape[1:])
    high=np.maximum(shape[:-1],shape[1:])
    def bound_prod(r, upper):
        if upper:
            p=b*high
            s=np.log(r/a)
        else:
            p=a*low
            s=np.log(r/b)
        return float(np.sum(p*s))*WIDTH/N
    pad=1e-9
    M=16*math.pi*m0*float(np.sum(b*high))*WIDTH/N+pad
    Q=4*math.pi*abs(m2)*float(np.sum(b**3*high))*WIDTH/N+pad
    Plo=-16*math.pi*m0*bound_prod(radius_max,True)-Q/radius_min**2-pad
    Phi=-16*math.pi*m0*bound_prod(radius_min,False)+Q/radius_min**2+pad
    offset=max(abs(Plo-p0),abs(Phi-p0))
    f0=math.exp(-4)/NORM
    v=3+math.sqrt(3)
    f1=v*v*math.sqrt(1-4/v)*math.exp(-v)/NORM
    delta=eps*f0*offset+pad
    transverse=eps*f0*(M/radius_min+2*Q/radius_min**3)+pad
    longitudinal=eps*f1*offset+pad
    a0=1-delta
    p=(depth+1)/lo
    if a0<=0:
        return dict(max_abs_W=delta,margin=None)
    H0=(2/(hi*(1+delta))-(p*p/a0**2+.5/a0)*transverse
        -.5*p*longitudinal/a0**2)
    H=H0*math.sqrt(a0 if H0>=0 else 1+delta)
    K=(p*transverse+.5*longitudinal)/a0**1.5
    return dict(max_abs_W=delta,P_interval=[Plo,Phi],H_lower=H,K_abs_upper=K,
                margin=H-K,theta_out_lower=H-K,theta_in_upper=K-H)


def _forms(q, x, omega):
    """Trace, determinant normalized by area, and squared traceless norm."""
    a=q@x
    tr=np.trace(a,axis1=-2,axis2=-1)
    return tr, np.linalg.det(x)/omega, np.trace(a@a,axis1=-2,axis2=-1)-.5*tr**2


def sphere(radius, eps, p0, theta, azimuth, *, depth=0., polarity=1):
    """T=-depth, |(x,y,Z)|=radius, round orthonormal angular basis on the unit label sphere."""
    if (not all(math.isfinite(x) for x in (radius,eps,p0,depth)) or eps<0 or p0>0 or depth<0
            or math.hypot(R+WIDTH,depth+1)>=radius or polarity not in (-1,1)):
        raise ValueError("sphere must be incoming, with vacuum collar around both sources")
    t,p=np.broadcast_arrays(theta,azimuth)
    sin,cos=np.sin(t),np.cos(t)
    c,s=np.cos(p),np.sin(p)
    m=np.stack((sin*c,sin*s,cos),axis=-1)
    E=np.stack((np.stack((cos*c,cos*s,-sin),axis=-1),np.stack((-s,c,0*s),axis=-1)),axis=-1)
    X=radius*m
    lens=radius*E
    P,Px,Py,Pxx,Pxy,Pyy,density=np.moveaxis(fields(X[...,0],X[...,1],polarity),-1,0)
    z=X[...,2]
    label=np.abs(z)-depth
    f=pulse(label)
    zsign=np.where(z<0,-1.,1.)
    safe=np.clip(label,1e-5,1-1e-5)
    df=-f*(2*safe-1)/(safe*(1-safe))**2
    w=eps*(P-p0)*f
    if np.any(f*density):
        raise ValueError("non-vacuum sample on supposedly enclosing sphere")
    if not np.all(np.isfinite(w) & (1+w>0)):
        raise ValueError("chosen initial slice is not spacelike at a sphere sample")
    # g_{ab}=eta_{ab}+w ell_a ell_b in the only active incoming arm.
    # A constant reference changes W but drops out of the exact pp Hessian.
    ell=np.stack((np.ones_like(z),0*z,0*z,zsign),axis=-1)
    pw=eps*np.stack(((P-p0)*df,Px*f,Py*f,zsign*(P-p0)*df),axis=-1)
    D=np.einsum("...a,...b,...c->...abc",pw,ell,ell)
    lo=.5*(D.swapaxes(-1,-3) + np.moveaxis(D,-1,-3) - D)
    gamma=np.broadcast_to(I3,z.shape+(3,3)).copy()
    gamma[...,2,2]+=w
    gi=np.broadcast_to(I3,z.shape+(3,3)).copy()
    gi[...,2,2]-=w/(1+w)
    lapse=1/np.sqrt(1+w)
    g0=np.stack((-1-w,0*z,0*z,zsign*w),axis=-1)
    K=-lapse[...,None,None]*np.einsum("...i,...ijk->...jk",g0,lo[..., :,1:,1:])
    sn=np.einsum("...ij,...j->...i",gi,m)
    scale=np.sqrt(np.sum(m*sn,axis=-1))
    normal=sn/scale[...,None]
    h=( (I3-m[...,None]*m[...,None,:])/radius
         -np.einsum("...i,...ijk->...jk",sn,lo[...,1:,1:,1:]))/scale[...,None,None]
    L=lens.swapaxes(-1,-2)
    q=L@gamma@lens
    det=np.linalg.det(q)
    qinv=np.linalg.inv(q)
    chi1=L@(h-K)@lens
    chi2=L@(-h-K)@lens
    H,dh,hshear=_forms(qinv,L@h@lens,det)
    k,dk,kshear=_forms(qinv,L@K@lens,det)
    A=zsign[...,None]*(lens[...,2,0,None]*lens[...,:2,1]-lens[...,2,1,None]*lens[...,:2,0])
    RT=-.5*eps*f*(Pxx*A[...,0]**2+2*Pxy*A[...,0]*A[...,1]+Pyy*A[...,1]**2)/det
    Kg=RT+dh-dk
    # Torsion zeta = K(X_A,s) for K=-g(nabla n,.); choose Omega=1 on this sphere.
    eta=np.einsum("...ai,...ij,...j->...a",L,K,normal)
    trace1=H-k
    trace2=-H-k
    # In each vacuum arm R_{uiuj}=-eps*f*P_ij/2 in the active null coordinate.
    hess=np.stack((np.stack((Pxx,Pxy),axis=-1),np.stack((Pxy,Pyy),axis=-1)),axis=-2)
    N=-lapse[...,None]*g0
    S=np.concatenate((np.zeros_like(lapse)[...,None],normal),axis=-1)
    nplus,nminus=N+S,N-S
    def active(V):
        return V[...,0]+zsign*V[...,3]
    def tidal(V):
        a=zsign[...,None,None]*V[...,1:3,None]*lens[...,2,None,:]-active(V)[...,None,None]*lens[...,:2,:]
        return (-.5*eps*f)[...,None,None]*(a.swapaxes(-1,-2)@hess@a)
    normal_plane=active(nplus)[...,None]*nminus[...,1:3]-active(nminus)[...,None]*nplus[...,1:3]
    rho=-eps*f*np.einsum("...i,...ij,...j->...",normal_plane,hess,normal_plane)/8
    return dict(q=q,qinv=qinv,chr_out=chi1,chr_in=chi2,theta_out=trace1,theta_in=trace2,
                phi=det**.25, K_gauss=Kg, gauss_combo=RT+.5*(kshear-hshear), eta=eta,
                alpha_out=tidal(nplus),alpha_in=tidal(nminus),rho=rho,sectional_tangent=RT,
                W=w, labels=m, round_tangent=E)


def _differentiate(make, lat, az, keys, step):
    out=[]
    for axis in range(2):
        args=(list((lat+k*step,az) if axis==0 else (lat,az+k*step)) for k in (-2,-1,1,2))
        vals=[make(*a) for a in args]
        d=np.stack([(vals[0][k]-8*vals[1][k]+8*vals[2][k]-vals[3][k])/(12*step)
                     for k in keys],axis=-1)
        out.append(d if axis==0 else d/np.sin(lat)[...,None])
    return np.stack(out,axis=-2)


def charge_integrals(a, weight, derivatives):
    """Czimek–Rodnianski Def. 1.5; real dipoles in a common Cartesian round labelling."""
    phi=a["phi"]
    dq=np.sqrt(3/(4*math.pi))
    Y=np.concatenate([np.ones_like(phi)[...,None]/math.sqrt(4*math.pi),dq*a["labels"]],axis=-1)
    dY=np.concatenate([np.zeros_like(a["round_tangent"][...,:1,:]),
                       dq*a["round_tangent"]],axis=-2)
    B=.5*phi[...,None]**3*(derivatives[...,0]+a["theta_out"][...,None]*a["eta"])
    up=np.einsum("...ij,...j->...i",a["qinv"],B)
    scalar=(phi**3*a["gauss_combo"])[...,None]*Y
    # Integration by parts with dA=phi² dOmega: no derivative of B is needed.
    scalar+=phi[...,None]*np.einsum("...i,...ji->...j",up,dY)
    scalar-=np.sum(up*derivatives[...,1],axis=-1)[...,None]*Y
    axes=tuple(range(weight.ndim))
    integrate=lambda v: np.sum(weight[...,None]*v,axis=axes)
    EandP=integrate(scalar)
    W=dY[...,1:,:]/math.sqrt(2.)
    G=-integrate(np.einsum("...j,...ij->...i",B,W))
    # Round sphere orientation dtheta wedge dphi: *dtheta=dphi, *dphi=-dtheta.
    L=integrate(np.einsum("...j,...ij->...i",B,np.stack((-W[...,1],W[...,0]),axis=-1)))
    return dict(E=float(EandP[0]),P=EandP[1:].tolist(),L=L.tolist(),G=G.tolist())


def round_trace_screen(trace_delta, weight, mu, max_l=96, order=6):
    """A finite projection lower bound for an even-order unit-round Sobolev norm."""
    legendre=np.polynomial.legendre.legvander(mu,max_l)
    modes=np.arange(max_l+1)
    y=legendre*np.sqrt((2*modes+1)/(4*math.pi))
    c=np.sum(y*np.sum(weight*trace_delta,axis=1)[:,None],axis=0)
    witness=(modes*(modes+1))**(order//2)*c/(2**(order/4))
    return dict(max_l=max_l, lower_bound=float(np.linalg.norm(witness)),
                strongest_l=int(np.argmax(abs(witness))), trace_L2=float(np.sqrt(np.sum(weight*trace_delta**2))))


def measure(radius, eps, p0, order=24, angles=32, step=2e-5, *, depth=0., polarity=1):
    """Integrate smooth sphere quantities; sample, not interval-certify, expansion margins."""
    u,w=quadrature(order)
    upper=[(depth+s)/radius for s in (0,.17,.34,.5,.66,.83,1)]
    cuts=sorted(set([-1.,*[-z for z in upper],*upper,1.]))
    mu=np.concatenate([a+(b-a)*u for a,b in zip(cuts,cuts[1:])])
    theta=np.arccos(mu)[:,None]
    az=(2*math.pi*np.arange(angles)/angles)[None,:]
    weight=np.broadcast_to(np.concatenate([(b-a)*w for a,b in zip(cuts,cuts[1:])])[:,None]*
                           (2*math.pi/angles),(len(mu),angles))
    make=lambda t,p:sphere(radius,eps,p0,t,p,depth=depth,polarity=polarity)
    xyz=make(theta,az)
    d=_differentiate(make,theta,az,("theta_out","phi"),step)
    charges=charge_integrals(xyz,weight,d)
    dA=xyz["phi"]**2*weight
    area=float(np.sum(dA))
    gb=float(np.sum(xyz["K_gauss"]*dA))
    mass=math.sqrt(area/(16*math.pi))*(1+float(np.sum(xyz["theta_out"]*xyz["theta_in"]*dA))/(16*math.pi))
    def bounds(v): return [float(np.min(v)), float(np.max(v))]
    return dict(radius=radius,eps=eps,p0=p0,depth=depth,polarity=polarity,quadrature=[order,angles,step],
                gauss_bonnet=gb, area=area,hawking_mass=mass,charges=charges,
                E_mass_normalized=charges["E"]/(2*math.sqrt(4*math.pi)),
                theta_out=bounds(xyz["theta_out"]),theta_in=bounds(xyz["theta_in"]),
                X_H6_outgoing_trace=round_trace_screen(radius*xyz["theta_out"]-2,weight,mu),
                H4_boost_invariant_product=round_trace_screen(
                    radius**2*xyz["theta_out"]*xyz["theta_in"]+4,weight,mu,order=4),
                sample_abs_W=float(np.max(np.abs(xyz["W"]))),spacelike_lower=incoming_lower(radius,eps,p0),
                sample_count=int(weight.size))
