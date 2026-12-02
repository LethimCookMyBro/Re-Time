"""Analytic Kerr geometry and separated test scalar; no perturbed extension is assumed."""
from dataclasses import dataclass
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss, legval


@dataclass(frozen=True)
class Kerr:
    a: float = .8  # M=1

    def __post_init__(self):
        if not 0<self.a<1:
            raise ValueError("strictly subextremal Kerr with nonzero spin required")

    @property
    def rp(self):
        return 1+np.sqrt(1-self.a*self.a)

    @property
    def rm(self):
        return 1-np.sqrt(1-self.a*self.a)

    @property
    def gap(self):
        return self.rp-self.rm

    @property
    def kappa(self):
        return self.gap/(2*self.S(self.rm))

    def S(self,r):
        return r*r+self.a*self.a

    def delta(self,r):
        return (r-self.rp)*(r-self.rm)

    def rstar(self,r):
        return r+(self.S(self.rp)*np.log(np.abs(r-self.rp))-
                  self.S(self.rm)*np.log(np.abs(r-self.rm)))/self.gap

    def P(self,r,E,L):
        return E*self.S(r)-self.a*L

    def R(self,r,E,L,Q,rest=1.):
        return self.P(r,E,L)**2-self.delta(r)*(rest*rest*r*r+(L-self.a*E)**2+Q)


def gauss(fun,start,stop,order=96):
    x,w=leggauss(order)
    return (stop-start)/2*np.tensordot(w,fun((start+stop)/2+(stop-start)*x/2),axes=(0,0))


def exact_infall(k,order=96):
    """Equatorial E=1,L=2 reaches finite-u CH first; axial E=1.6 crosses disk."""
    a=k.a
    r0=3.
    middle=k.rm+.375*k.gap
    # Switch charts inside both horizons; the sign of P may change here.
    capture=.625*k.rm
    E,L=1.,2.
    def jet(r,ingoing):
        P=k.P(r,E,L)
        D=r*r+(L-a*E)**2
        d=np.sqrt(2*r*((r-1)**2+(1-a)*(3-a)))
        # Opposite signs in the stable quotient at the two horizons.
        q=D/(P+d) if ingoing else D/(P-d)
        return np.stack([r*r,a*(L-a*E)+k.S(r)*q,L-a*E+a*q],axis=-1)/d[:,None]
    inc=gauss(lambda r:jet(r,True),middle,r0,order)
    out=gauss(lambda r:jet(r,False),capture,middle,order)
    cross=gauss(lambda r:jet(r,False),k.rm,middle,order)
    twist=a/k.gap*np.log(np.abs((middle-k.rp)/(middle-k.rm)))
    u=inc[1]-2*k.rstar(middle)
    phi_u=inc[2]-2*twist
    r=np.array([k.rm+1e-3,k.rm+1e-5,k.rm+1e-7])
    test_redshift=[]
    for p in r:
        rem=gauss(lambda r:jet(r,False)[:,0],k.rm,p,order)
        d=np.sqrt(k.R(p,E,L,0.))
        vdot=(a*(L-a*E)+k.S(p)*(k.P(p,E,L)-d)/k.delta(p))/(p*p)
        test_redshift.append(float(k.kappa*rem*vdot))
    def axial(r):
        E=1.6
        v=np.sqrt(E*E-k.delta(r)/k.S(r))
        return np.stack([1/v,1/(v*(E+v))],axis=-1)
    ax=gauss(axial,-.2,r0,order)
    return dict(P_plus=float(k.P(k.rp,E,L)),P_minus=float(k.P(k.rm,E,L)),
                exterior_to_CH_proper=float(inc[0]+cross[0]),u_at_CH=float(u+cross[1]),
                capture_r=float(capture),exterior_to_capture_proper=float(inc[0]+out[0]),
                t_at_capture=float(u+out[1]+k.rstar(capture)),
                phi_at_capture=float(phi_u+out[2]+a/k.gap*np.log(abs((capture-k.rp)/(capture-k.rm)))),
                kappa_s_vdot=test_redshift,axis_Q=a*a*(1-1.6**2),
                axis_to_negative_r_proper=float(ax[0]),axis_to_negative_r_advanced=float(ax[1]))


def metric(k,r,theta):
    a=k.a
    S=k.S(r)
    h=r*r+a*a*np.cos(theta)**2
    sin2=np.sin(theta)**2
    f=2*r/h
    d=k.delta(r)
    return np.array([[-1+f,0,0,-a*f*sin2],[0,h/d,0,0],
                     [0,0,h,0],[-a*f*sin2,0,0,(S+a*a*f*sin2)*sin2]])


def finite_v_band(k):
    """Massive constant-latitude exterior geodesic with a certified r<0 segment."""
    E,th,r1=8.,1.35,-.2
    C=np.cos(th)**2
    L=k.a*np.sqrt(E*E-1)*(1-C)
    Q=-k.a*k.a*(E*E-1)*C*C
    K=(L-k.a*E)**2+Q
    floor=-k.a*k.a*Q-2*abs(r1)**3-2*K*abs(r1)
    if not floor>0 or metric(k,r1,th)[3,3]>=0:
        raise ValueError("chosen geodesic not certified to enter the azimuthal CTC band")
    def jet(r):
        root=np.sqrt(k.R(r,E,L,Q))
        q=(K+r*r)/(k.P(r,E,L)+root)
        return np.stack([(r*r+k.a*k.a*C)/root,(k.a*(L-k.a*E*(1-C))+k.S(r)*q)/root],axis=-1)
    v=gauss(jet,r1,3.,128)
    p=k.rm+1e-7
    t=gauss(lambda r:jet(r)[:,0],k.rm,p,96)
    u=(k.a*(L-k.a*E*(1-C))+k.S(p)*(k.P(p,E,L)+np.sqrt(k.R(p,E,L,Q)))/k.delta(p))/(p*p+k.a*k.a*C)
    return dict(E=E,L=float(L),Q=float(Q),theta=th,R_lower_negative_interval=float(floor),
                P_minus=float(k.P(k.rm,E,L)),proper_time=float(v[0]),v=float(v[1]),
                r=r1,g_phiphi=float(metric(k,r1,th)[3,3]),minus_kappa_s_udot=float(-k.kappa*t*u))


def unit(k,r,theta,rdot,thetadot,pphi):
    """Timelike unit vector in the analytic finite-u inner block (−C future)."""
    a=k.a
    h=r*r+a*a*np.cos(theta)**2
    d=k.delta(r)
    pt=np.sqrt(1+h/d*rdot*rdot+h*thetadot*thetadot+pphi*pphi)
    return np.array([-pt*k.S(r)/np.sqrt(h*d)+pphi*a*np.sin(theta)/np.sqrt(h),
                     rdot,thetadot,-pt*a/np.sqrt(h*d)+pphi/(np.sin(theta)*np.sqrt(h))])


def acceleration(k,state,s):
    r,th,U=state(s)
    # Complex-step derivatives are evaluated only on a regular compact BL patch.
    h=1e-24
    dd=state(s+1j*h)[2].imag/h
    g=metric(k,r,th)
    D=np.zeros((4,4,4))
    D[1]=metric(k,r+1j*h,th).imag/h
    D[2]=metric(k,r,th+1j*h).imag/h
    co=np.einsum("a,b,abc->c",U,U,D)-.5*np.einsum("a,b,cab->c",U,U,D)
    a=dd+np.linalg.solve(g,co)
    return float(np.sqrt(max(0.,a@g@a))),float(abs(U@g@U+1)),float(abs(U@g@a))/(1+np.linalg.norm(a))


def smooth(q):
    return q**3*(10-15*q+6*q*q),30*q*q*(1-q)**2


def steering(k,arrival,samples=160):
    """Continuous tangent from the exact infaller to a waiting station at r<0."""
    r=arrival["capture_r"]
    rdot=-np.sqrt(k.R(r,1.,2.,0.))/(r*r)
    p0=(2-k.a)/r
    T=.006
    def brake(t):
        q=t/T
        f,_=smooth(q)
        y=r+rdot*T*(q-2.5*q**4+3*q**5-q**6)
        th=pi/2
        return y,th,unit(k,y,th,rdot*(1-f),0.,p0*(1-f))
    r1=r+rdot*T/2
    if not 0<r1<r<k.rm:
        raise ValueError("capture and brake must stay strictly inside the positive-r collar")
    def route(r0,r1,t0,t1,p1,T):
        def move(t):
            f,d=smooth(t/T)
            r=r0+(r1-r0)*f
            th=t0+(t1-t0)*f
            return r,th,unit(k,r,th,(r1-r0)*d/T,(t1-t0)*d/T,p1*f)
        return move,T
    H=pi/3
    r2=-.2
    G=metric(k,r2,pi/2)
    pstation=k.a/(abs(r2)*np.sqrt(-G[0,0]))
    phases=[(brake,T),route(r1,r1,pi/2,H,0.,.5),route(r1,r2,H,H,0.,1.2),
            route(r2,r2,H,pi/2,0.,.5),route(r2,r2,pi/2,pi/2,pstation,.3)]
    maxacc=maxerr=maxorth=0.
    minSigma=np.inf
    end=np.array([arrival["t_at_capture"],arrival["phi_at_capture"]])
    for f,duration in phases:
        for t in np.linspace(0,duration,samples+1):
            q,th,_=f(t)
            minSigma=min(minSigma,q*q+k.a*k.a*np.cos(th)**2)
            ac,no,ortho=acceleration(k,f,t)
            maxacc=max(maxacc,ac)
            maxerr=max(maxerr,no)
            maxorth=max(maxorth,ortho)
        end+=gauss(lambda times:np.array([f(t)[2][[0,3]] for t in times]),0,duration,48)
    S=k.S(r)
    q=(k.P(r,1.,2.)/k.delta(r))
    geodesic=np.array([k.a*(2-k.a)+S*q,rdot*r*r,0.,2-k.a+k.a*q])/(r*r)
    return dict(max_sampled_acceleration=maxacc,max_unit_residual=maxerr,max_orthogonal_residual=maxorth,
                initial_tangent_residual=float(np.linalg.norm(geodesic-brake(0)[2])),
                final_station_residual=float(np.linalg.norm(phases[-1][0](.3)[2]-np.array([-1/np.sqrt(-G[0,0]),0,0,0]))),
                minimum_sampled_Sigma=float(minSigma),proper_duration=sum(d for _,d in phases),
                final_t=float(end[0]),final_r=r2,final_phi=float(end[1]))


def winding(k,r=-.2,b=.6):
    """Massive test courier for one azimuthal winding with no time quotient."""
    g=metric(k,r,pi/2)
    K=np.array([b,0.,0.,1.])
    gKK=K@g@K
    E=K@g@np.array([1.,0.,0.,0.])
    if r>=0 or b<=0 or gKK>=0 or E<=0:
        raise ValueError("courier must be future timelike relative to -∂t and gain t")
    n=-gKK
    a=-.5*np.sqrt(g[1,1]**-1)*(2*r-2*(b-k.a)**2/(r*r))/n
    return dict(future_inner_product=float(-E),metric_norm=float(gKK),
                courier_proper=float(2*pi*np.sqrt(n)),station_read_minus_send=float(-2*pi*b*np.sqrt(-g[0,0])),
                courier_acceleration=float(abs(a)))


def angular(a,freq,basis,cos_theta=0.):
    """Even Legendre projection of -Δ_S² − (aω)² cos²θ for l=m=0."""
    l=np.arange(1,2*basis+1,dtype=float)
    c=l/np.sqrt((2*l-1)*(2*l+1))
    X=np.diag(c,1)+np.diag(c,-1)
    idx=np.arange(0,2*basis,2)
    x2=(X@X)[np.ix_(idx,idx)]
    lam,eig=np.linalg.eigh(np.diag(idx*(idx+1))-(a*freq[:,None,None])**2*x2)
    c=eig[:,:,0]*np.sign(eig[:,0,0])[:,None]
    coeff=np.zeros((2*basis,len(freq)))
    coeff[idx]=np.sqrt((2*idx+1)/2)[:,None]*c.T
    return lam[:,0],legval(cos_theta,coeff)


def scatter(k,omega,limit=24.,steps=3600,basis=7):
    """Massless Klein–Gordon separation and inner transfer, right horizon only."""
    w=np.atleast_1d(omega).astype(float)
    if not np.all((0<w)&(w<1.)) or steps<200 or not 16<=limit<=34 or basis<4:
        raise ValueError("use finite positive axisymmetric frequencies in the tested range")
    A,S0=angular(k.a,w,basis)
    lam=A+(k.a*w)**2
    gap,rp,rm=k.gap,k.rp,k.rm
    def f(z):
        t=1/(1+np.exp(z))
        r=rm+gap*t
        S=k.S(r)
        D=-gap**2*t*(1-t)
        F=D/S
        Fp=(2*r-2-2*r*F)/S
        V=D/(S*S)*lam+F*F*k.a*k.a/(S*S)+F*Fp*r/S
        return r,S/gap,V
    def rs(z):
        r,_,_=f(z)
        lo,hi=np.log(gap)+z-np.logaddexp(0,z),np.log(gap)-np.logaddexp(0,z)
        return r+(k.S(rp)*lo-k.S(rm)*hi)/gap
    def rhs(z,Y):
        _,scale,V=f(z)
        return np.stack([scale*Y[1],scale*(V-w*w)*Y[0]])
    a0=np.sqrt(k.S(rp))*np.exp(-1j*w*rs(-limit))
    Y=np.stack([a0,-1j*w*a0])
    dz=2*limit/steps
    for j in range(steps):
        z=-limit+j*dz
        a=rhs(z,Y); b=rhs(z+dz/2,Y+dz*a/2)
        c=rhs(z+dz/2,Y+dz*b/2); d=rhs(z+dz,Y+dz*c)
        Y+=dz*(a+2*b+2*c+d)/6
    norm=2*np.sqrt(k.S(rm))
    T=np.exp(1j*w*rs(limit))*(Y[0]-Y[1]/(1j*w))/norm
    B=np.exp(-1j*w*rs(limit))*(Y[0]+Y[1]/(1j*w))/norm
    return T,B,A,S0


def packet(k,order=48,steps=3600,limit=24.):
    """A nonzero smooth compact-frequency event-horizon input (not time-compact)."""
    x,q=leggauss(order)
    w=.0775+.0425*x
    shape=np.exp(1-1/(1-x*x))
    T,B,A,S0=scatter(k,w,limit,steps)
    _,S1=angular(k.a,w,7,np.cos(1.35))
    power=q*w*w*shape*shape
    flux=float((power@np.abs(T)**2)/power.sum())
    sig=-1j*w*(.0425*q*shape)*T*S0
    sig_back=-1j*w*(.0425*q*shape)*B*S1
    v=np.linspace(0,240,2401)
    phase=np.exp(-1j*v[:,None]*w)
    h=2*(phase@sig).real
    reflected=2*(np.conj(phase)@sig_back).real  # u=-v at this second cutoff coordinate
    idx=np.array([40,80,120,160,200,240])*10
    # V=−exp(−κv)/κ is a regular transverse coordinate, not a global affine parameter.
    def norm(power):
        return np.log10([np.trapezoid(np.exp(k.kappa*v[:i+1])*power[:i+1],v[:i+1]) for i in idx]).tolist()
    unweighted=np.array([np.trapezoid(h[:i+1]**2,v[:i+1]) for i in idx])
    return dict(freq_band=[.035,.12],cutoffs=v[idx].tolist(),T_flux_gain=flux,
                log10_transverse_norm=norm(h*h),unweighted=unweighted.tolist(),
                log10_reflected_norm_at_negative_u=norm(reflected*reflected))
