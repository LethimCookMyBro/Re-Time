"""Vacuum null transport test of thin chiral caps from a flat regular vertex."""
from math import atan, isfinite, pi, sqrt

import numpy as np

from inner_cap_gate import hawking_mass
from kerr_shoulder_gate import curvature_gate


def _bump(t):
    if t <= 0 or t >= 1:
        return 0., 0.
    v=t*(1-t)
    b=np.exp(4-1/v)
    return b,b*(1-2*t)/v**2


def _analytic_kerr(cut,z):
    x=cut.polar_label(z)
    sig=cut.sig(x)
    sx=2*cut.a2*x
    A=cut.A(x)
    Ax=2*cut.B*x
    n=A*(1-x*x)
    nx=Ax*(1-x*x)-2*x*A
    nxx=2*cut.B*(1-x*x)-4*x*Ax-2*A
    Bx=nx/sig-n*sx/sig**2
    Bxx=nxx/sig-2*nx*sx/sig**2-2*cut.a2*n/sig**2+2*n*sx**2/sig**3
    hz=Bx/np.sqrt(A)
    K=-.5*cut.R2*(Bxx-Bx*Ax/(2*A))/A
    k=np.sqrt(cut.delta/sig)*cut.Ar(x)/(2*A)
    zphi=cut.R2*cut.spin*cut.komar_integrand(x)/np.sqrt(A)
    return cut.axial_norm(x),hz,K,k,zphi


def _optics(cut,z,width,amplitude,nt):
    t=np.linspace(0.,1.,nt+1)
    xx=1-(z/.85)**2
    u=np.zeros_like(z)
    u[xx>0]=amplitude*np.exp(1-1/xx[xx>0])
    w=sqrt(width)
    r=np.empty((nt+1,len(z)))
    p=np.empty_like(r)
    r[0],p[0]=1-width,1.
    dt=1/nt

    def rhs(t,r,p):
        b,d=_bump(t)
        a=(u*d)**2+(2*pi*np.sinh(w*u*b)/w)**2
        return width*p,-r*a/4

    for i in range(nt):
        a,b=rhs(t[i],r[i],p[i])
        c,d=rhs(t[i]+dt/2,r[i]+dt*a/2,p[i]+dt*b/2)
        e,f=rhs(t[i]+dt/2,r[i]+dt*c/2,p[i]+dt*d/2)
        g,h=rhs(t[i+1],r[i]+dt*e,p[i]+dt*f)
        r[i+1]=r[i]+dt*(a+2*c+2*e+g)/6
        p[i+1]=p[i]+dt*(b+2*d+2*f+h)/6
    if np.min(p)<=0 or np.min(r)<=0:
        raise ValueError("trial reaches nonpositive affine expansion or area")
    scale=cut.R/r[-1]
    rho=np.array([w*u*_bump(ti)[0] for ti in t])
    jt=(r*scale)**2*np.sinh(rho)**2
    charge_unit=pi/4*np.trapezoid(jt,t,axis=0).mean()*2
    return t,r*scale,p*scale,rho,u,charge_unit


def shoot(cut,width,amplitude=.28,nz=240,nt=160,nphi=16,winding=None,handedness=1):
    """Fit net J if winding is omitted; evolve full torsion and cross-focusing."""
    if not (0<width<.5 and amplitude>=0 and isfinite(amplitude) and
            nz>=32 and nt>=24 and nphi>=12 and nphi%2==0 and cut.delta>0 and handedness in (-1,1)):
        raise ValueError("invalid pulse or grid parameters")
    dz=2/nz
    z=-1+(np.arange(nz)+.5)*dz
    h,hz,Kf,k,kerr_zphi=_analytic_kerr(cut,z)
    optics=_optics(cut,z,width,amplitude,nt)
    if winding is None:
        if optics[-1]<=0:
            raise ValueError("a chiral pulse is required for a nonzero charge fit")
        m=max(1,round(cut.spin/optics[-1]))
        lo,hi=.88*amplitude,1.12*amplitude
        if not (_optics(cut,z,width,lo,nt)[-1]*m<=cut.spin<=_optics(cut,z,width,hi,nt)[-1]*m):
            raise ValueError("trial winding does not bracket the target")
        for _ in range(22):
            mid=(lo+hi)/2
            if _optics(cut,z,width,mid,nt)[-1]*m<cut.spin: lo=mid
            else: hi=mid
        amplitude=(lo+hi)/2
        m*=handedness
        optics=_optics(cut,z,width,amplitude,nt)
    else:
        if not isinstance(winding,int) or winding==0:
            raise ValueError("use nonzero integer angular winding")
        m=winding

    t,r,p,rho,u,j1=optics
    theta=2*p[-1]/r[-1]
    b=theta/k
    target_in=-k/b
    def dx(y): return np.gradient(y,dz,axis=0,edge_order=2)
    ph=2*pi*np.arange(nphi)/nphi
    freq=1j*m*np.arange(nphi//2+1)
    def dy(y):
        f=freq.reshape((1,-1)+(1,)*(y.ndim-2))
        return np.fft.irfft(f*np.fft.rfft(y,axis=1),n=nphi,axis=1)
    H=h[:,None]
    area=4*pi
    x=cut.polar_label(z)
    witness=curvature_gate(cut)
    u2=x[:,None]**4
    gu=(2*x*cut.R2/np.sqrt(cut.A(x)))[:,None]
    Z=np.zeros((nz,nphi,2))
    # Evolve W+2s K_f; the background term is restored exactly at the end.
    W=np.broadcast_to((2*(1-width)*dx(h*dx(np.log(p[0]))))[:,None],(nz,nphi)).copy()
    action=0.
    weighted=witness['kerr_functional']-area*float(np.mean(u2*W))/2
    squares=(1-width)*area*float(np.mean(H*gu**2))
    near_peak=0.
    ds=width/nt
    dt=1/nt
    rate=-2*pi*handedness
    for i,ti in enumerate(t):
        a=ph+rate*ti
        sn,cs=np.sin(a),np.cos(a)
        sh,ch=np.sinh(rho[i,:,None]),np.cosh(rho[i,:,None])
        v=sqrt(width)*u[:,None]*_bump(ti)[1]
        g=sh*cs
        g1,g2,g3=(ch+g)/H,sh*sn,(ch-g)*H
        G=np.stack((g1,g2,g2,g3),axis=-1).reshape(nz,nphi,2,2)
        Gi=np.stack((g3,-g2,-g2,g1),axis=-1).reshape(nz,nphi,2,2)
        pr=v*ch*cs-rate*sh*sn
        tr=v*sh
        p1,p2,p3=(tr+pr)/H,v*ch*sn+rate*sh*cs,(tr-pr)*H
        S=np.stack((p1,p2,p2,p3),axis=-1).reshape(nz,nphi,2,2)
        K=.5*(r[i,:,None,None,None]**2)*(Gi@S)
        K2=K@Gi
        dg1=dx(G)
        dg2=dy(G.reshape(nz,nphi,4)).reshape(G.shape)
        E=dx(K[:,:,0,:])+dy(K[:,:,1,:])
        E[:,:,0]+=(width*(p[i]*dx(r[i])-r[i]*dx(p[i])))[:,None]-.5*np.sum(K2*dg1,axis=(2,3))
        E[:,:,1]-=.5*np.sum(K2*dg2,axis=(2,3))
        if i:
            Z+=dt*(E+prev)/2
        prev=E
        eta=Z/r[i,:,None,None]**2
        U=(Gi@eta[...,None])[...,0]
        q=np.sum(eta*U,axis=2)
        # Orthonormal coframe with det=1 gives finite Fourier support.
        a0,b0=np.cosh(rho[i,:,None]/2),np.sinh(rho[i,:,None]/2)
        sq=np.sqrt(H)
        e11,e12=(a0+b0*cs)/sq,b0*sn*sq
        e21,e22=b0*sn/sq,(a0-b0*cs)*sq
        f1=dx(e12)-dy(e11)
        f20=hz[:,None]/(2*sq)
        f2=dx(e22-sq)-dy(e21)
        kz=-f1*e11-(f2+f20)*e21
        kp=-f1*e12-f2*e22-f20*(e22-sq)
        dc=dx(kp)-dy(kz)
        pz=dx(np.log(r[i]))[:,None]
        dK=dc-dx(g3*pz)-dy(-g2*pz)
        weighted_step=area*float(np.mean(u2*dK+(g3-H)*gu**2))
        square_step=area*float(np.mean(u2*q+2*x[:,None]**2*gu*U[:,:,0]+g3*gu**2))
        source=2*(-dK+q-dx(U[:,:,0])-dy(U[:,:,1]))
        if i:
            W+=ds*(source+before)/2
            action+=ds*(q.mean()+old_action)*area/2
            weighted+=ds*(weighted_step+old_weighted)/2
            squares+=ds*(square_step+old_squares)/2
        old_weighted,old_squares=weighted_step,square_step
        before=source
        old_action=q.mean()
        near_peak=max(near_peak,old_action*area)
    measured_J=Z[:,:,1].mean()/2
    raw=Z[:,:,1].mean(axis=1)
    target_W=cut.R2*target_in
    defect=2-theta
    budget=area+.5*target_W.mean()*area
    I=float(area*W.mean()-8*pi)
    Wu=area*float(np.mean(u2*W+2*H*gu**2))-2*witness['kerr_functional']
    W-=2*Kf[:,None]
    Iraw=float(W.mean()*area)
    A=cut.A(x)
    sig=cut.sig(x)
    gpp=h*cut.R2
    split=np.sqrt(cut.delta/sig)*(2*cut.r/sig-cut.Ar(x)/(2*A))
    drift=4*cut.spin**3*cut.r*cut.delta*x*np.sqrt(1-x*x)/A**2
    shear2=b*b*(split**2/2+gpp*A*drift**2/(2*sig**2*cut.delta))
    leading=pi*(m*width)**2*np.mean(u*u/h)*np.trapezoid([_bump(ti)[0]**2 for ti in t],t)
    return dict(width=width,amplitude=amplitude,winding=m,handedness=handedness,nz=nz,nt=nt,nphi=nphi,
                min_theta=float(theta.min()),spin_flux=float(m*handedness*j1),spin_torsion=float(measured_J),
                radial_area_error=float(np.max(abs(r[-1]/cut.R-1))),
                affine_length_times_winding=m*width,boost_span=float(b.max()/b.min()),
                integral_action=float(action),thin_leading_action=float(leading),coexact_budget=float(8*pi*hawking_mass(cut)/cut.R),
                boost_specific_budget=float(budget),
                raw_curvature_grid_residual=Iraw-(-8*pi+2*action),
                split_curvature_balance_error=I-(-8*pi+2*action),
                focusing_moment_error=float(np.max(abs(defect-np.trapezoid(
                    (1-width+width*t)[:,None]*r*(np.array([_bump(ti)[1] for ti in t])[:,None]**2*u[None,:]**2+
                    (2*pi*np.sinh(rho)/sqrt(width))**2)/2,t,axis=0)/cut.R))),
                integrated_theta_U=I,raw_integrated_theta_U=Iraw,
                integrated_kerr_theta_U=float(target_W.mean()*area),
                weighted_angular_average=float(weighted),weighted_target_floor=witness['minimum_average'],
                weighted_balance_error=float(weighted+Wu/2-squares),
                polar_torsion_relative_error=float(np.linalg.norm(Z[:,:,0]/cut.R2+dx(np.log(b))[:,None])
                                                    / max(1e-30,sqrt(nphi)*np.linalg.norm(dx(np.log(b))))),
                kerr_outgoing_shear_rms=float(sqrt(shear2.mean())),
                min_theta_U=float(W.min()/cut.R2),max_theta_U=float(W.max()/cut.R2),
                target_phi_relative_error=float(np.linalg.norm(raw-kerr_zphi)/np.linalg.norm(kerr_zphi)),
                sideband_to_axial_rms=float(np.linalg.norm(Z[:,:,1]-raw[:,None])/max(np.linalg.norm(Z[:,:,1]),1e-30)),
                peak_torsion_action_density=float(near_peak))


def thin_limit_bounds(cut,nz=4096):
    z=-1+2*(np.arange(nz)+.5)/nz
    h,_,_,_,Z=_analytic_kerr(cut,z)
    Tmin=(8*pi*cut.spin/cut.R2)**2/(4*pi*h.mean())
    Tfull=4*pi*np.mean((Z/cut.R2)**2/h)
    analytic=4*pi*cut.spin**3*cut.r/(cut.S**3*atan(cut.spin/cut.r))
    return dict(net_charge_floor=float(Tmin/4),analytic_net_charge_floor=analytic,
                full_axial_floor=float(Tfull/4),
                cross_focusing_ceiling=8*pi*hawking_mass(cut)/cut.R)
