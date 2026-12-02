"""Late storage and production bounds for finite-width, single-phase WKB caps."""
from math import atan, exp, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss

from inner_cap_gate import hawking_mass
from kerr_null_shoot import _analytic_kerr, _bump
from kerr_packet_gate import Kerr
from kerr_shoulder_gate import analytic_recut


def tail_floor(charge, capacity, start, edge_norm=0.):
    """Whole axial charge integral, or one belt with two equal edge orbit norms."""
    if not (0.<start<1. and capacity>0 and edge_norm>=0):
        raise ValueError('invalid late interval or terminal orbit capacity')
    shift=sqrt((1-start)/start)
    if shift>350:
        return 0.  # the early-time envelope is vacuous at floating precision
    H=exp(2*shift)
    drift=4*pi*edge_norm*H*shift
    need=max(abs(charge)-drift,0.)
    return need**2/(H*capacity*(1/(1-start)+4/start))


def candidates(cut, start=.8, belt_start=.98, order=128):
    """Analytic lower bounds and independent Kerr quadrature on fixed end labels."""
    a,r,S=cut.spin,cut.r,cut.S
    if not (0 < r < a and cut.delta>0):
        raise ValueError('require strict subinner cut and an equatorial belt r/a<1')
    t,w=leggauss(order)
    def area_moment(angle):
        x=(r/a)*np.tan((t+1)*angle/2)
        return 4*pi*angle/(2*a*r)*float(w@(cut.A(x)**1.5*(1-x*x)))
    all_upper=4*pi*S**3*atan(a/r)/(a*r)
    all_exact=area_moment(atan(a/r))
    x=r/a
    belt_upper=pi*pi*S**3/(a*r)
    belt_exact=area_moment(pi/4)
    edge_upper=S*S/(2*r*r)
    edge_exact=cut.A(x)*(1-x*x)/(2*r*r)
    C=8*pi*a
    belt=4*pi*a*cut.komar_primitive(x)
    # Terminal averaging identity on [4/5,1], not a selected tail sample.
    weight=10+4*exp(1/7)
    quiet=.00011
    t0=sqrt(quiet/(1-quiet))
    H=exp(2*t0)
    quiet_floor=quiet*max(belt-4*pi*edge_upper*H*t0,0.)**2/(H*belt_upper)
    alpha=analytic_recut(Kerr(a),r,r)['lower_alpha']
    ceiling=4*pi*(1-alpha)
    return dict(net_start=start,belt_start=belt_start,net_charge=C,belt_charge=belt,
                terminal_belt_capacity=belt_exact,terminal_belt_edge=edge_exact,
                analytic_budget_upper=float(ceiling),budget=8*pi*hawking_mass(cut,order)/cut.R,
                analytic_net_floor=tail_floor(C,all_upper,start),
                exact_net_floor=tail_floor(C,all_exact,start),
                weighted_analytic_net_floor=C*C/(all_upper*weight),
                weighted_exact_net_floor=C*C/(all_exact*weight),
                exact_axisym_tail_analytic_floor=quiet_floor,
                analytic_belt_floor=tail_floor(belt,belt_upper,belt_start,edge_upper),
                exact_belt_floor=tail_floor(belt,belt_exact,belt_start,edge_exact))


def evolve(cut, shape=.65, shift=.28, amplitude=.19, nz=320, nt=320):
    """One averaged vacuum WKB trial with both a moving shape and an axial shift."""
    if not (0<=shape<=2 and abs(shift)<=1 and 0<amplitude<1 and nz>=64 and nt>=64 and cut.delta>0):
        raise ValueError('outside the supported trial parameters')
    z=-1+(np.arange(nz)+.5)*2/nz
    x=cut.polar_label(z)
    h0,_,_,k,Ztarget=_analytic_kerr(cut,z)
    s=np.linspace(0.,1.,nt+1)
    ds=1/nt
    d=-shape*(1-z**4)*z*z/(z*z+.35**2)
    b0=shift*z*(1-z*z)/h0
    lat=np.zeros_like(z)
    v=1-(z/.85)**2
    lat[v>0]=amplitude*np.exp(1-1/v[v>0])
    omega=2*pi

    def values(u):
        f,fp=_bump((u-.04)/.92)
        fp/=.92
        h,b=h0*np.exp(f*d),f*b0
        l,bp=fp*d,fp*b0
        rate=lat*_bump((u-.12)/.8)[0]
        return h,b,l,bp,rate*rate

    def rhs(u,R,P):
        h,b,l,bp,v=values(u)
        E=(l*l+(h*bp)**2+omega**2*v)/4
        return P,-R*E

    R=np.zeros((nt+1,nz))
    P=np.ones_like(R)
    for i,u in enumerate(s[:-1]):
        a,b=rhs(u,R[i],P[i])
        c,d0=rhs(u+ds/2,R[i]+ds*a/2,P[i]+ds*b/2)
        e,f=rhs(u+ds/2,R[i]+ds*c/2,P[i]+ds*d0/2)
        g,h=rhs(u+ds,R[i]+ds*e,P[i]+ds*f)
        R[i+1]=R[i]+ds*(a+2*c+2*e+g)/6
        P[i+1]=P[i]+ds*(b+2*d0+2*f+h)/6
    if np.min(P)<=0:
        raise ValueError('trial focuses past positive terminal expansion')
    scale=cut.R/R[-1]
    R*=scale
    P*=scale
    rate=np.array([values(u)[-1] for u in s])
    integ=lambda x:float(4*pi*np.trapezoid(x,s,axis=0).mean())
    mu=8*pi*cut.spin/integ(R*R*(omega/2)*rate)

    def dx(v):return np.gradient(v,2/nz,axis=0,edge_order=2)
    def div(v):
        # A smooth axial flux vanishes at both poles; telescope it exactly.
        v=np.r_[0.,(v[:-1]+v[1:])/2,0.]
        return (v[1:]-v[:-1])*(nz/2)

    Z=np.zeros((nz,2))
    charges=np.empty(len(s))
    Imean,Iosc,Q,Sq=[np.empty((len(s),nz)) for _ in range(4)]
    g=x*x
    A=cut.A(x)
    g1=2*x*cut.R2/np.sqrt(A)
    g2=2*cut.R2**2*(A-cut.B*x*x)/A**2
    moment=np.empty_like(R)
    for i,u in enumerate(s):
        h,b,l,bp,v=values(u)
        rr,pp=R[i],P[i]
        hp=h*l
        c=np.stack((1/h+h*b*b,h*b,h*b,h),axis=-1).reshape(-1,2,2)
        ci=np.stack((h,-h*b,-h*b,1/h+h*b*b),axis=-1).reshape(-1,2,2)
        cp12=hp*b+h*bp
        cp=np.stack((-l/h+hp*b*b+2*h*b*bp,cp12,cp12,hp),axis=-1).reshape(-1,2,2)
        T=.5*rr[:,None,None]**2*(ci@cp)
        S0=dx(T[:,0,0])-.5*np.sum((T@ci)*dx(c),axis=(1,2))+pp*dx(rr)-rr*dx(pp)
        S1=div(.5*rr*rr*h*h*bp)+rr*rr*omega*mu*v/2
        source=np.stack((S0,S1),axis=-1)
        if i:Z+=ds*(source+old)/2
        old=source
        eta=Z/rr[:,None]**2 if i else Z
        eta_z=eta[:,0]-b*eta[:,1]
        Imean[i]=h*eta_z**2+eta[:,1]**2/h
        Iosc[i]=mu**2*v/(4*h)
        Q[i]=1+h*(-g*g2+2*g*g1*dx(np.log(rr if i else pp)))
        Sq[i]=h*(g*eta_z+g1)**2+(g*eta[:,1])**2/h+g*g*Iosc[i]
        charges[i]=Z[:,1].mean()/2
        moment[i]=u*rr*(l*l+(h*bp)**2+omega**2*v)/(4*cut.R)
    theta=2*P[-1]/cut.R
    target=-k*k/theta
    budget=4*pi+2*pi*cut.R2*float(target.mean())
    ta=integ(Imean)
    fa=integ(Iosc)
    return dict(shape=shape,shift=shift,amplitude=amplitude,nz=nz,nt=nt,
                mu=float(mu),spin=float(charges[-1]),minimum_theta=float(theta.min()),
                moment_error=float(np.max(abs(np.trapezoid(moment,s,axis=0)-(1-theta/2)))),
                mean_action=ta,oscillatory_action=fa,total_action=ta+fa,
                fitted_budget=budget,mean_expansion=-8*pi+2*(ta+fa),
                target_expansion=4*pi*cut.R2*float(target.mean()),
                weighted_residual=integ(Sq)-integ(Q)-2*pi*cut.R2*float((g*g*target).mean()),
                relative_axial_error=float(np.linalg.norm(Z[:,1]-Ztarget)/np.linalg.norm(Ztarget)))
