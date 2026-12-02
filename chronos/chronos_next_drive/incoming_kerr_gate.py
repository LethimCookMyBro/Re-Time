"""Finite-cut exact Kerr null sheets and necessary endpoint gluing tests (M=1)."""
from math import acos, asinh, cosh, exp, isfinite, pi, sinh, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss


def _coeff(k, x, b):
    c, s = np.cos(x), np.sin(x)
    q = c*c-2*s*c**3/k.a
    t = np.sin(b)
    W = np.sqrt(1-t*t*q)
    Q = q*t*np.cos(b)/W**3
    return c, s, q, t, W, Q


def _rhs(k, x, b, z):
    c, _, q, t, W, Q = _coeff(k,x,b)
    th, p, J, P, _, _, _, _, _ = z
    sn, cs = np.sin(th), np.cos(th)
    V = 1/(1+W)
    C = t*t*V
    Cb = t*np.cos(b)*(2*V+t*t*q*V*V/W)
    mix = sn*sn-C
    return np.array([-p/W, sn*cs/W, -P/W-p*Q, np.cos(2*th)*J/W+sn*cs*Q,
                     k.a*mix/W, (1-c*c*C)/W,
                     k.a*((2*sn*cs*J-Cb)/W+mix*Q),
                     -c*c*Cb/W+(1-c*c*C)*Q,
                     k.a*(np.tan(x)**2+cs*cs)/W])


def _advance(k,b,z,r0,r1,steps):
    # Logarithmic radius resolves a² to M while keeping horizon-regular rates.
    u = np.log(r0)
    h = np.log(r1/r0)/steps
    def f(y,state):
        r=np.exp(y)
        return _rhs(k,np.arctan(r/k.a),b,state)*(k.a*r/k.S(r))
    for i in range(steps):
        y=u+i*h
        A=f(y,z); B=f(y+h/2,z+h*A/2)
        C=f(y+h/2,z+h*B/2); D=f(y+h,z+h*C)
        z=z+h*(A+2*B+2*C+D)/6
    return z


def _seed(b):
    z=np.zeros((9,b.size))
    z[0],z[2]=b,1.
    return z


def trace(k,rf,radii,labels,steps=400):
    """Trace E=1, Lz=0 true incoming normals backward from a finite sphere."""
    b=np.asarray(labels,dtype=float)
    r=np.asarray(radii,dtype=float)
    if (not (isfinite(rf) and rf>0 and steps>=32) or b.ndim!=1 or not b.size
        or not np.all((0<=b)&(b<=pi/2)) or r.ndim!=1 or not r.size
        or not np.all(np.isfinite(r)) or r[0]<rf or not np.all(np.diff(r)>0)):
        raise ValueError("require positive ordered radial cuts and northern labels")
    z=_seed(b)
    out=[]
    r0=rf
    for r1 in r:
        if r1>r0:
            z=_advance(k,b,z,r0,r1,steps)
        out.append(z)
        r0=r1
    return out


def axis_factors(k,rf,r):
    j=(k.a*k.a+rf*r)/sqrt(k.S(rf)*k.S(r))
    return j,(k.S(r)*j*j)/k.S(rf)


def _triangle(k,x,b,z):
    _, _, _, _, W, _ = _coeff(k,x,b)
    th,p,J,_,_,_,Vb,Bb,_=z
    r=k.a*np.tan(x)
    si=np.sin(th)
    h=r*r+k.a*k.a*np.cos(th)**2
    g=(k.S(r)+2*k.a*k.a*r/h*si*si)*si*si
    v=-2*k.a*r*si*si/h
    j=k.S(r)*W*(si/np.sin(b))*J
    L=np.sqrt(g)/np.sin(b)
    N=j/L
    H=np.sin(b)*(Bb+v/g*Vb)
    return N,L,H


def _ray_data(k,r,b,z):
    x=np.arctan(r/k.a)
    c,s,q,t,W,B=_coeff(k,x,b)
    dz=_rhs(k,x,b,z)
    th,p,J,P,*_=z
    T,U,Jx,Px,*_=dz
    sn=np.sin(th)
    qx=-2*c*s-2*(c**4-3*c*c*s*s)/k.a
    qxx=-2*(c*c-s*s)-2*(6*c*s**3-10*c**3*s)/k.a
    I=1/W
    Ix=.5*t*t*qx/W**3
    Bx=t*np.cos(b)*qx*(I**3+1.5*t*t*q*I**5)
    Txx=-U*I-p*Ix
    Jxx=-Px*I-P*Ix-U*B-p*Bx
    logDx=2*s/c-.5*t*t*qx*I**2
    logDxx=2/c**2-.5*t*t*qxx*I**2-.5*t**4*qx*qx*I**4
    Lx=logDx+T/np.tan(th)+Jx/J
    Lxx=logDxx+Txx/np.tan(th)-(T/sn)**2+Jxx/J-(Jx/J)**2
    h=r*r+k.a*k.a*np.cos(th)**2
    hx=2*r*k.S(r)/k.a-k.a*k.a*np.sin(2*th)*T
    xp=k.a*W/h
    xpx=xp*(-.5*t*t*qx*I*I-hx/h)
    N,L,H = _triangle(k,x,b,z)
    e=1e-25
    X,Y,Z=(f.imag/e for f in _triangle(k,x+1j*e,b,z+1j*e*dz))
    shear=.5*xp*xp*((X/N-Y/L)**2+(L*Z/N)**2)
    expansion=xp*Lx
    expansion_prime=xp*xpx*Lx+xp*xp*Lxx
    jac=N*L
    gphiphi=(k.S(r)+2*k.a*k.a*r/h*sn*sn)*sn*sn
    independent=(h*gphiphi-(k.delta(r)*sn*sn)*z[6]**2/J**2)*(J/np.sin(b))**2
    pr=k.a*k.a*t*t/(k.S(r)*(1+W))
    return dict(jac=jac,expansion=expansion,shear_squared=shear,
                raychaudhuri_error=abs(expansion_prime+.5*expansion**2+shear)/
                (1+abs(expansion_prime)+.5*expansion**2+shear),
                screen_error=abs(independent/jac**2-1),
                normal_error=abs(z[6]-k.a*p*J),
                angular_error=abs(p*p+sn*sn-t*t),triangle=(N,L,H),
                optical_eikonal_error=abs((k.a*sn)**2+(k.a*p)**2-2*k.S(r)*pr+k.delta(r)*pr*pr))


def optics(k,r,b,z):
    if not np.all((0<b)&(b<pi/2)):
        raise ValueError("interior angular nodes required; use analytic pole limit")
    return _ray_data(k,r,b,z)


def _eta_oneform(k,r,theta):
    h=r*r+k.a*k.a*np.cos(theta)**2
    s=np.sin(theta)**2
    return np.array([-2*k.a*r/h*s,-k.a*s,np.zeros_like(s),
                     (k.S(r)+2*k.a*k.a*r/h*s)*s])


def _normals(k,r,b,z):
    th,p=z[0],k.a*z[1]
    s=np.sin(th)**2
    h=r*r+k.a*k.a*np.cos(th)**2
    A=k.S(r)
    delta=k.delta(r)
    D=np.sqrt(A*A-k.a*k.a*delta*np.sin(b)**2)
    pr=k.a*k.a*np.sin(b)**2/(A+D)
    kr=-D/h
    kv=(-k.a*k.a*s+A*pr)/h
    kt=p/h
    kp=k.a*(pr-1)/h
    ell=np.array([kv,kr,kt,kp])
    n=(h*delta/(2*D*D))*ell+np.array([A+np.zeros_like(s),delta+np.zeros_like(s),
                                     np.zeros_like(s),k.a+np.zeros_like(s)])/D
    return ell,n


def komar_density(k,r,b,z):
    """Normal connection component for the axial generator, exterior sign."""
    ell,n=_normals(k,r,b,z)
    e=1e-25
    er=_eta_oneform(k,r+1j*e,z[0]).imag/e
    et=_eta_oneform(k,r,z[0]+1j*e).imag/e
    return -.5*(ell[1]*(n*er).sum(axis=0)+ell[2]*(n*et).sum(axis=0)
                -n[1]*(ell*er).sum(axis=0)-n[2]*(ell*et).sum(axis=0))


def _cap_primitive(k,r,x,one_minus_x):
    return one_minus_x**2*(r*r*(x+2)-k.a*k.a*x)/(2*(r*r+k.a*k.a*x*x))


def komar_cap_fraction(k,rf,r,label_cos=.85,steps=500):
    """Exact polar-cap Komar primitive, evaluated at transported angular boundary."""
    if not (0<label_cos<1 and r>k.rp):
        raise ValueError("use a proper pair of exterior polar caps")
    theta=trace(k,rf,[r],[acos(label_cos)],steps)[0][0,0]
    x=np.cos(theta)
    return float(_cap_primitive(k,r,x,2*np.sin(theta/2)**2))


def inner_polar_reversal(k,r):
    """At a coordinate cut: exact signed charge fraction in negative-density caps."""
    if not 0<r<k.rm:
        raise ValueError("positive inner coordinate cut required")
    y=(r/k.a)**2
    if y>=1/3:
        return dict(zero_abs_cos=None,negative_cap_fraction=0.)
    x=sqrt(y*(3*y+1)/(1-y))
    return dict(zero_abs_cos=x,negative_cap_fraction=float(_cap_primitive(k,r,x,1-x)))


def _unit_shape(triangle):
    N,L,H=triangle
    return np.array([[N/L+(L/N)*H*H,(L/N)*H],[(L/N)*H,L/N]])


def endpoint_budget(w1,d0,d1,length,shape_distance2):
    """Necessary affine, twist-free null endpoint inequalities under NEC."""
    w1,d0,d1,length,shape_distance2=np.broadcast_arrays(w1,d0,d1,length,shape_distance2)
    if not (np.all(w1>0) and np.all(length>0) and np.all(shape_distance2>=0)):
        raise ValueError("require positive endpoint density and affine length")
    slope=(w1-1)/length
    x=w1-1
    mean=np.divide(np.log1p(x),x,out=np.ones_like(x),where=x!=0)
    allowance=8*length*(d0-d1)*mean
    return dict(slope=slope,shape_allowance=allowance,
                concavity_margin=np.minimum(d0-slope,slope-d1),
                shape_margin=allowance-shape_distance2)


def _outer_budget(first,last,length):
    G=_unit_shape(first['triangle']).transpose(2,0,1)
    U=_unit_shape(last['triangle']).transpose(2,0,1)
    x=np.maximum(1.,.5*np.trace(np.linalg.solve(G,U),axis1=1,axis2=2))
    dist=2*np.arccosh(x)**2
    w=np.sqrt(last['jac']/first['jac'])
    d0=first['expansion']/2
    d1=last['expansion']*w/2
    true=endpoint_budget(w,d0,d1,length,dist)
    compressed=endpoint_budget(w,d0,d1,length/2,dist)
    return dict(min_true_concavity_margin=float(min(true['concavity_margin'])),
                min_true_shape_margin=float(min(true['shape_margin'])),
                max_shape_budget_fraction=float(max(dist/true['shape_allowance'])),
                rejected_half_lengths=int(np.sum((compressed['concavity_margin']<0)|
                                                  (compressed['shape_margin']<0))),
                labels=len(w))


def _sphere(n):
    u,w=leggauss(n)
    x=(1+u)/2
    return np.arccos(x*x),w*x  # Gauss c=cos(label)=x²; resolve the equatorial layer


def diameter_bound(k,rf):
    """Uniform diameter/area-radius bound for all smooth graph cuts up to r_-."""
    if not 0<rf<k.rm:
        raise ValueError("bound is for the positive-radius below-root collar")
    rm,a=k.rm,k.a
    d=k.delta(rf)
    D=sqrt(rf**4+a*a*rf*rf+2*a*a*rf)
    span=rm-rf
    Z=a*span/D
    Zb=a**3*d*span/(2*D**3)
    j=cosh(Z)+Z*Zb/2
    x=a*sqrt(d)/D
    amin=.5*(k.S(rf)+D*(asinh(x)/x if x>0 else 1))
    path=min(2*a+pi*rm,pi*sqrt(rm*rm+a*a/2))+pi*a*Z*Z/4
    return dict(normalized_diameter_upper=j*path/sqrt(amin),area_radius_lower=sqrt(amin),
                polar_phase_upper=Z,polar_phase_derivative_upper=Zb)


def tilted_cut(k,rf,steps=400,n=96):
    """One axial graph cut entirely below the inner root (plus universal bound)."""
    b,w=_sphere(n)
    r=rf+(k.rm-rf)*(.25+.5*np.sin(b)**2)
    z=_advance(k,b,_seed(b),rf,r,steps)
    N,L,_=_triangle(k,np.arctan(r/k.a),b,z)
    R2=float(w@(N*L))
    re=rf+.75*(k.rm-rf)
    B2=k.S(re)+2*k.a*k.a/re
    return dict(area_radius_squared=R2,equator_r=float(re),area_to_inner_area=float(R2/k.S(k.rm)),
                eq_orbit_squared_over_area_radius_squared=float(B2/R2),
                normalized_min_K_upper_bound=float(2-B2/R2),
                all_axial_cuts_min_K_upper_bound=float(2-k.rp/k.rm),**diameter_bound(k,rf))


def chiral_control(amplitude, winding=1, steps=480, n=80):
    """One free conformal sheet: focusing and axial charge only, not a Kerr splice."""
    if not 0<=amplitude<=1 or not isinstance(winding,int) or steps<32:
        raise ValueError("finite amplitude, integer winding, resolved step count required")
    c,w=leggauss(n)
    c=.85*(c+1)/2
    q=1-(c/.85)**2
    eta=np.r_[np.exp(1-1/q),1.]  # endpoint node for worst focusing
    w=.85*w/2
    omega=2*pi*winding
    u=3+sqrt(3)
    db=sqrt(exp(8-2*u)*u**3*(u-4))
    emax=.25*((amplitude*db)**2+(omega*sinh(amplitude))**2)
    lower=2-1.5*emax  # R''=-eR, R(0)=3, R'(0)=-1, s∈[0,1]
    if lower<=0:
        raise ValueError("drive fails analytic positive-area guard on the unit affine interval")
    z=np.array([3*np.ones_like(eta),-np.ones_like(eta),np.zeros_like(eta)])
    def f(s,z):
        q=s*(1-s)
        B=exp(4-1/q) if q>0 else 0.
        Bs=B*(1-2*s)/q**2 if q>0 else 0.
        rho=amplitude*eta*B
        rho_s=amplitude*eta*Bs
        R,U,_=z
        sh=np.sinh(rho)**2
        return np.array([U,-.25*(rho_s*rho_s+omega*omega*sh)*R,-.5*omega*R*R*sh])
    h=1/steps
    for i in range(steps):
        s=i*h
        A=f(s,z); B=f(s+h/2,z+h*A/2)
        C=f(s+h/2,z+h*B/2); D=f(s+h,z+h*C)
        z+=h*(A+2*B+2*C+D)/6
    return dict(amplitude=amplitude,winding=winding,charge_over_8pi=float(w@z[2,:-1]),
                radius_end_equator=float(z[0,-1]),slope_end_equator=float(z[1,-1]),
                uniform_analytic_radius_lower=lower,endpoint_conformal_metric='round',
                scope='vacuum Raychaudhuri and integrated angular constraint; no target profile matched')


def corner_run(k,fraction=.9,outer=3.,steps=400,n=96):
    if not (0<fraction<1 and outer>k.rp):
        raise ValueError("target below inner root and exterior cut required")
    rf=fraction*k.rm
    # Include exact roots and cuts approaching the other leg from below.
    radii=[rf,k.rm-.1*(k.rm-rf),k.rm-.01*(k.rm-rf),k.rm-.001*(k.rm-rf),
           k.rm,np.sqrt(k.rm*k.rp),k.rp,outer]
    b,w=_sphere(n)
    b=np.r_[b,pi/2]
    cuts=trace(k,rf,radii,b,steps)
    rows=[]; all_d=[]
    for r,z in zip(radii,cuts,strict=True):
        d=optics(k,r,b[:-1],z[:,:-1])
        jac=d['jac']
        omega=komar_density(k,r,b[:-1],z[:,:-1])
        axis,rel=axis_factors(k,rf,r)
        rows.append(dict(r=float(r),v_spread=float(z[4,-1]),past_affine_max=float(max(z[8])),
                         axial_label_factor=axis,axial_jacobi_area_ratio=rel,area=float(4*pi*w@jac),
                         angular_momentum=float(.5*w@(omega*jac)),
                         min_numerical_jacobi_ratio=float(min(jac/all_d[0]['jac'])) if all_d else 1.,
                         **{name:float(max(d[name])) for name in ('raychaudhuri_error','normal_error',
                           'screen_error','angular_error','optical_eikonal_error')}))
        all_d.append(d)
    vout=[]
    for r,z in zip(radii[1:4],cuts[1:4],strict=True):
        vout.append(dict(r=float(r),incoming_v=float(z[4,-1]),
                         outgoing_v=float(2*(k.rstar(r)-k.rstar(rf))-z[4,-1])))
    return dict(spin=k.a,inner_radius=float(k.rm),outer_horizon=float(k.rp),target=float(rf),cuts=rows,
                outgoing_below_root=vout,outer_budget=_outer_budget(all_d[0],all_d[-1],cuts[-1][8,:-1]),
                below_root_tilted_cut=tilted_cut(k,rf,steps,n),target_polar_reversal=inner_polar_reversal(k,rf))
