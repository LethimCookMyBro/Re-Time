"""Two-cone principal value W2 in the free late interior of a compact radial pulse."""
from functools import lru_cache
from math import pi, sqrt

import numpy as np


def bump_array(u):
    u = np.asarray(u)
    return np.exp(-1/np.maximum(1-u*u, np.finfo(float).tiny))


@lru_cache(maxsize=128)
def gauss(n):
    return np.polynomial.legendre.leggauss(n)


def nodes(n, a, b):
    x,w = gauss(n)
    return (a+b)/2+(b-a)/2*x,(b-a)/2*w


def angular_logs(a, c, shift):
    """Principal-value poles and the difference of their analytic log companions."""
    b=a+c-shift
    edge=2*c-shift
    far=2*a+edge
    return shift*edge/(2*b*a),shift*far/(2*c*a),2*np.log(np.abs(far/edge))


def radial_potential(ty, distance, center, mu):
    r2=center**2+distance**2-2*center*distance*mu
    r=np.sqrt(np.maximum(r2,0.))
    vp=ty+(center**2-2*center*distance*mu)/(r+distance)
    up=ty-distance-r
    val=(bump_array(up)-bump_array(vp))**2
    out=np.divide(val,r2,out=np.zeros_like(val),where=(r2>1.e-24))
    hit=(r2<=1.e-24)
    if np.any(hit):
        t=np.broadcast_to(ty-distance,r2.shape)[hit]
        den=np.maximum(1-t*t,np.finfo(float).eps)
        out[hit]=16*t*t*np.exp(-2/den)/den**4
    return out


def pv_radial(ty, dist, rc, kappa, c0, n):
    """Exact azimuthal PV kernel, with quadrature separated at the null-profile supports."""
    kappa=float(np.clip(kappa,-1.,1.))
    x,w=gauss(n)
    alpha=c0*kappa
    chosen=np.clip(alpha,-1.,1.)
    ref=radial_potential(ty,dist,rc,chosen)
    result=np.zeros_like(c0)
    if rc==0:
        return result,ref
    tz=ty-dist
    lips=np.maximum(np.column_stack((tz-1,tz+1,-tz-1,1-tz)),0.)
    # s=cos(theta) about the radial center; n integrates analytic PV Jacobians inside each leg.
    supports=((rc-dist[:,None])**2-lips*lips)/(2*rc*dist[:,None])+1.
    branch=np.sqrt((1-kappa*kappa)*np.abs((1-c0)*(1+c0)))
    on=(np.abs(c0)<1-2.e-15)&(abs(kappa)<1-1.e-13)
    off=(np.abs(c0)>1+2.e-15)&(abs(kappa)<1-1.e-13)
    edges=np.sort(np.clip(np.column_stack((0*c0-1,0*c0+1,supports,
                 alpha-branch, alpha+branch,chosen)),-1.,1.),axis=1)
    for low,high in zip(edges[:,:-1].T,edges[:,1:].T):
        use=high-low>1.e-14
        mid=.5*(low+high)
        for pm in (-1.,1.):
            take=use&on&(pm*(mid-alpha)>branch)
            if np.any(take):
                a,b=alpha[take],branch[take]
                e0=np.arccosh(np.maximum(1.,np.abs(low[take]-a)/b))
                e1=np.arccosh(np.maximum(1.,np.abs(high[take]-a)/b))
                shift=(e0+e1)/2
                half=np.abs(e1-e0)/2
                z=a[:,None]+pm*b[:,None]*np.cosh(shift[:,None]+half[:,None]*x)
                q=radial_potential(ty,dist[take,None],rc,np.clip(z,-1,1))
                result[take]+=np.sign(c0[take]-pm*kappa)*half*((q-ref[take,None])@w)
        take=use&off
        if np.any(take):
            a,b=alpha[take],branch[take]
            e0=np.arcsinh((low[take]-a)/b)
            e1=np.arcsinh((high[take]-a)/b)
            half=(e1-e0)/2
            z=a[:,None]+b[:,None]*np.sinh((e0+e1)[:,None]/2+half[:,None]*x)
            q=radial_potential(ty,dist[take,None],rc,np.clip(z,-1,1))
            result[take]+=np.sign(c0[take])*half*((q-ref[take,None])@w)
        take=use&~(on|off)
        if np.any(take):
            half=(high[take]-low[take])/2
            z=mid[take,None]+half[:,None]*x
            q=radial_potential(ty,dist[take,None],rc,z)-ref[take,None]
            den=c0[take,None]-kappa*z if abs(kappa)>1-1.e-13 else np.sign(c0[take,None])*np.abs(z-alpha[take,None])
            aper=np.divide(q,den,out=np.zeros_like(q),where=np.abs(den)>1.e-15)
            result[take]+=half*(aper@w)
    return result,ref


def lengths(n, shift, breaks):
    cuts=np.unique(np.clip(np.array((0.,abs(shift)/2,abs(shift)*2,.12,.45,1.,2.,3.,*breaks)),0,3.))
    cuts=cuts[np.r_[True,np.diff(cuts)>1.e-12]]
    x,w=nodes(n,0.,1.)
    y=np.sin(pi*x/2)**2
    j=pi/2*np.sin(pi*x)*w
    widths=np.diff(cuts)
    base=cuts[:-1,None]+widths[:,None]*y
    scale=widths[:,None]*j
    tail, tw=nodes(n,0.,1/(1+cuts[-1]))
    return np.r_[base.ravel(),1/tail-1],np.r_[scale.ravel(),tw/tail**2]


def inner_reduced(nc,nd,ty,a,z,rm,dt,dr):
    A=sqrt(a*a+dr*dr-2*a*dr*z)
    N=(a*z-dr)/A
    rr=sqrt(rm*rm+A*A-2*rm*A*N)
    L=dt-a+A
    offset=A-L
    breaks=(rr,abs(rm)-offset)+tuple((ty+s*R+q)/2-base
             for R,base in ((rr,0),(abs(rm),offset/2))
             for s in (-1,1) for q in (-1,1))
    c,cw=lengths(nc,L,breaks)
    b=A+c-L
    p1,p2,log12=angular_logs(A,c,L)
    A1,f1=pv_radial(ty+A-L,b,abs(rm),N if rm>=0 else -N,1-p1,nd)
    A2,f2=pv_radial(ty,c,rr,(rm*N-A)/rr,1-p2,nd)
    mid=(p1>0)&(p1<2)&(p2>0)&(p2<2)
    if np.any(mid) and np.max(np.abs(f1[mid]-f2[mid]))>3.e-12:
        raise ArithmeticError("intersection-circle anchor mismatch")
    off=~mid
    if abs(L)<1.e-14:
        off&=False
    extra=np.zeros_like(c)
    extra[off]=(f1[off]-f2[off])*np.log(np.abs((2-p2[off])/p2[off]))
    return (a/A)*float(cw@(A1-A2+f1*log12+extra))


def wick2(t,r,dt,dr,order):
    nu,nmu,nc,nd=order
    if (t-abs(dt)/2-abs(r)-abs(dr)/2-1)/2 <= max(abs(dt), abs(dr)):
        raise ValueError("both split endpoints must be in the open late ball and use a local split")
    ss,sw=np.array(gauss(nu))
    total=0.
    for pm in (1,-1):
        dp,dx=pm*dt,pm*dr
        tp,rp,rm=t+dp/2,r+dx/2,r-dx/2
        for s,ws in zip(ss,sw):
            D=tp-s
            k=D*D-rp*rp
            zd=k*dx+(dx*dx-dp*dp)*rp
            zn=k*dp+(dx*dx-dp*dp)*D
            cut=zn/zd if abs(zd)>1.e-14 else 2.
            parts=(-1.,cut,1.) if -1.<cut<1. else (-1.,1.)
            for lo,hi in zip(parts,parts[1:]):
                mu,mw=nodes(nmu,lo,hi)
                for z,w in zip(mu,mw):
                    a=k/(2*(D-rp*z))
                    jac=(1+rp*rp*(1-z*z)/(D-rp*z)**2)/2
                    total+=ws*w*jac*bump_array(s)**2/(D-a)**2 * inner_reduced(nc,nd,tp-a,a,z,rm,dp,dx)
    return total/(32*np.pi**2)



def center_compact(t,n,*,mixed_time=False):
    """Independent center W2 or mixed endpoint time derivative (compact source legs)."""
    if t<=1:
        raise ValueError("late center only")
    s,ds=nodes(n,-1.,1.)
    xi,wxi=nodes(n,0.,1.)
    out=0.
    for z,w in zip(s,ds):
        a=z-(z+1)*xi**2
        b,wb=nodes(n,z,1.)
        diff=bump_array(a[:,None])-bump_array(b[None,:])
        ra=2*(z+1)*xi*wxi
        ua,ub=t-a,t-b
        la=np.log((t-z)*(1-a)/((z-a)*(t-1)))
        li=np.log((t+1)/(b+1))
        qa=2*bump_array(a)**2/ua**2
        qi=2*bump_array(b)**2/ub**2
        qc=2*diff**2/((b[None,:]-a[:,None])*ua[:,None]*ub[None,:])
        h=2*bump_array(z)**2/(t-z)**2
        if mixed_time:
            # Differentiate h(s;t1) B(s;t2), before identifying the endpoints.
            term_a=ra@(qa*(1/(t-z)-1/(t-1)-2*la/ua))
            term_i=wb@(qi*(1/(t+1)-2*li/ub))
            term_c=ra@(qc*(-1/ua[:,None]-1/ub[None,:]))@wb
            h*= -2/(t-z)
        else:
            term_a=ra@(qa*la)
            term_i=wb@(qi*li)
            term_c=ra@qc@wb
        out+=w*h*(term_a-term_i-term_c)
    return out/(8*pi*pi)


def first_order_bias(t,r,n):
    """Pointwise regulator path vs physical temporal-split local W1."""
    if t-abs(r)<=1:
        raise ValueError("late region only")
    uu,wu=nodes(n,-1.,1.)
    mu,wm=gauss(n)
    u,m=uu[:,None],mu[None,:]
    d=t-u
    a=(d*d-r*r)/(2*(d-r*m))
    jac=(1+r*r*(1-m*m)/(d-r*m)**2)/2
    q=bump_array(u)**2/(d-a)**2
    dq=-4*u*q/(1-u*u)**2
    naive=-np.sum(q/a*jac*wu[:,None]*wm)/(16*pi*pi)
    proper=-np.sum((q/a+dq)*jac*wu[:,None]*wm)/(16*pi*pi)
    return float(naive),float(proper)


def readout(wtt,wrr,lap,wr_t,Ht,Hr,Htr):
    """Canonical stress (rho,J,p_r,p_perp), trace, and angular H coefficient."""
    box=-wtt+lap
    hp=(Ht-Hr-box/4)/2
    return np.array([lap/4-Ht, Htr-wr_t/4, (wrr-box)/4-Hr,
                     -hp+((lap-wrr)/2-box)/4]), -box/2, hp



def _bump_jets(s):
    d=np.maximum(1-s*s,np.finfo(float).eps)
    f=bump_array(s)
    return f,-2*s*f/d**2,f*(4*s*s/d**4-2/d**2-8*s*s/d**3)


def _potential_jets(t,r):
    """V, V_t, V_r, box V, V_tt for exact V=chi^2 on fixed Minkowski background."""
    f,ft,ftt=_bump_jets(t-r)
    g,gt,gtt=_bump_jets(t+r)
    away=r>1.e-7
    den=np.where(away,r,1.)
    chi=(f-g)/den
    time=(ft-gt)/den
    space=-(ft+gt+chi)/den
    second=(ftt-gtt)/den
    if np.any(~away):
        f,p,pp=_bump_jets(t)
        d=np.maximum(1-t*t,np.finfo(float).eps)
        b=-2*t/d**2
        ppp=f*(b**3+3*b*(-2/d**2-8*t*t/d**3)-24*t/d**3-48*t**3/d**4)
        chi=np.where(away,chi,-2*p)
        time=np.where(away,time,-2*pp)
        space=np.where(away,space,0.)
        second=np.where(away,second,-2*ppp)
    return chi*chi,2*chi*time,2*chi*space,2*(space*space-time*time),2*(time*time+chi*second)


def diagonal_trace(t,r,order):
    """Independent coincident formula for W2 and its translated derivatives; no split differencing."""
    if r<0 or t-r<=1:
        raise ValueError("regular late radius required")
    nu,nmu,nc,nz=order
    uu,wu=nodes(nu,-1.,1.)
    mm,wm=gauss(nmu)
    gx,gw=gauss(nz)
    total=np.zeros(3)
    for s,ws in zip(uu,wu):
        D=t-s
        for mu,wmu in zip(mm,wm):
            a=(D*D-r*r)/(2*(D-r*mu))
            ry=D-a
            ty=t-a
            vy,dt_y,dr_y,box_y,tt_y=_potential_jets(ty,ry)
            sy=dr_y/ry
            jac=(1+r*r*(1-mu*mu)/(D-r*mu)**2)/2
            breaks=(ry, r-a)+tuple((ty+l*rr+b-base)/2 for rr,base in ((ry,0.),(r,a))
                                                 for l in (-1,1) for b in (-1,1))
            c,wc=lengths(nc,0.,breaks)
            b=a+c
            tz=ty-c
            y0=r*r+b*b-2*r*b*mu
            r0=np.sqrt(y0)
            alo,ahi=np.abs(b-r),b+r
            blo,bhi=np.abs(c-ry),c+ry

            def product(Y, rows):
                rr=np.sqrt(np.maximum(Y,0.))
                vx,tx,rx,bx,ttx=_potential_jets(tz[rows,None],rr)
                d=np.divide(rx,rr,out=np.zeros_like(rx),where=rr>1.e-14)
                z=vy*bx+vx*box_y-2*dt_y*tx+sy*d*(ry*ry-c[rows,None]**2+Y)
                return np.stack((vy*vx,z,tt_y*vx+2*dt_y*tx+vy*ttx),axis=-1)

            row=np.arange(len(c))
            q0=product(y0[:,None],row)[:,0,:]
            # Integrate only nonoverlapping radial intervals because the product kernel is identical.
            accum=2*q0*np.log1p(a/c)[:,None]
            for sign,lo,hi in ((1,alo,np.minimum(ahi,blo)),(1,np.maximum(alo,bhi),ahi),
                               (-1,blo,np.minimum(bhi,alo)),(-1,np.maximum(blo,ahi),bhi)):
                take=hi-lo>1.e-15
                ii=row[take]
                if not ii.size:
                    continue
                lo,hi=lo[take]**2,hi[take]**2
                u=tz[take,None]
                p=np.maximum(np.concatenate((u-1,u+1,-u-1,1-u),axis=1),0.)**2
                edges=np.sort(np.clip(np.column_stack((lo,hi,p)),lo[:,None],hi[:,None]),axis=1)
                for mn,mx in zip(edges[:,:-1].T,edges[:,1:].T):
                    active=mx-mn>1.e-20
                    jj=ii[active]
                    if jj.size:
                        wd=(mx[active]-mn[active])/2
                        Y=(mn[active]+mx[active])[:,None]/2+wd[:,None]*gx
                        dz=np.abs(Y-y0[jj,None])
                        diff=product(Y,jj)-q0[jj,None,:]
                        values=np.divide(diff,dz[...,None],out=np.zeros_like(diff),where=dz[...,None]>1.e-18)
                        accum[jj]+=sign*wd[:,None]*np.einsum("j,ijk->ik",gw,values)
            if r==0:
                extra=-4*a*sy*_potential_jets(tz,b)[2]
            else:
                extra=-2*a*sy/r*(_potential_jets(tz,ahi)[0]-_potential_jets(tz,alo)[0])
            accum[:,1]+=extra
            total+=ws*wmu*jac*(wc@accum)
    total*=1/(16*pi*pi)
    return float(total[0]),float(-.5*total[1]),float(total[2])
