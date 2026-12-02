"""Center RSET: physical Euclidean time split, paired radial loads and covariant local subtraction."""
import argparse
from functools import partial
import json
import math
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial import Polynomial as P

BASE=Path(__file__).resolve().parents[2]/'research-mission/throat-source-verification'
V=P([0,1]); PI=math.pi; XI=1/6
BR=(1.,0.,1.,0.)   # N_yy, R_yy, N_yyyy, R_yyyy at unit a,N(0)
ESU=(0.,-1.,0.,1.)


def invariants(j):
    n,r,b,c=j
    S=2-2*n-4*r
    Syy=-2*b+2*n*n-8*n*r-4*c-4*r
    kr=4*(n*n+2*r*r+1)-n*n-(n+2*r)**2-2*(1-r)**2
    return S,Syy,(kr+Syy)/(2880*PI**2)


def shot_jets(ref):
    eps,eta,d=ref['epsilon'],ref['eta'],ref['d']; k=eps/(360*PI)
    delta=eps/(360*PI); b=eps/(30*PI)
    P0=4-8*eta+18*eta*eta
    n=1-2*eta+k*P0/2
    c=eta*(1-10*eta+3*delta-6*b+d)
    Yp=-2*n; Zp=-1+11*eta-3*delta+6*b-d; Wp=-2-2*eta
    Pp=(8-28*eta)*Yp+(8-36*eta)*Zp+(8-8*eta)*Wp
    n4=n*n-4*n*eta-2*c-2*eta+k*eta*Pp/2
    return n,eta,n4,c


def bridge_jets(p):
    u=(p-1)/8;v=(1-p**3)/192-u/6+u*u/2
    return 2*u,2*(u+.25),24*(v-2*u*u/3),24*(v+u/4-1/48-2*u*(u+.25)/3)


def parametrix(j):
    """8π² times each null-projected H: 16/s⁴+B log(s²/ell²)+C."""
    n,r,b,c=j
    return np.array([[(-n*n+r*r+b-c)/180,(2*n*n-6*n*r+r*r+b-2*c+1)/180],
                     [(-5*n*n+4*n*r+r*r+3*b-3*c+2)/360,((n-r)**2+2*b-2*c+1)/180]])


def d_polys(j):
    n,r,b,c=j; S,Syy,_=invariants(j)
    A2=2*(n-r);A4=2*b-2*c+14*n*n+18*r*r-32*n*r
    B0=r+XI*S;B2=c-r*r+2*n*r+XI*Syy+2*n*B0
    a2=V*A2/2;a4=V*A4/2-3*a2*a2
    d1=(B0-.25)/2+a2/4
    d1yy=(a4/2-2*a2*a2+B2-A2/4)/2-a2*d1
    d3=(d1yy-a2*d1)/4-d1*d1/2
    return d1,d3


def kernels(j):
    n,r,_,_=j; S=invariants(j)[0]
    return [(1-2*XI,1+2*XI-V,-XI/2+2*XI*(XI*S+r)),
            (0,1-1.5*V,1/8-XI*(1-r+n))]


def wkb(j):
    a,b=d_polys(j)
    return [[((F-g)*a-C)/2,((F-g)*b-F*a*a+C*a)/2] for g,F,C in kernels(j)]


def paired_wkb(j):
    a,b=wkb(j),wkb(BR)
    return [[p-q for p,q in zip(x,y)] for x,y in zip(a,b)]


def mellin(row):
    """Inverse Mellin residues of sum(2L) integral cos(qs) v^j/k^(1 or 3) dq."""
    pole2=log=finite=0.
    for i,p in enumerate(row):
        for j,c in enumerate(p.coef):
            m=j+i
            if i==0:
                pole2+=c*2*4**m/math.comb(2*m,m)
            if m==0:
                # ζ'(-1), ζ(-1,1/2)=1/24.
                finite+=c*(.1654211437004509292-np.euler_gamma/12)
                log-=c/12
            else:
                A=4**m/(m*math.comb(2*m,m))
                if i==0: finite+=c*A/24
                else:
                    log-=c*A
                    finite+=c*A*(3*math.log(2)+sum(1/h for h in range(1,m))/2)
    return np.array([pole2,log,finite])


def local(j,ell=1):
    if ell<=0 or not math.isfinite(ell):raise ValueError("positive subtraction length in units of a required")
    B,C=(parametrix(j)-parametrix(BR)).T
    pol=paired_wkb(j)
    pt=np.array([mellin(v) for v in pol])
    np.testing.assert_allclose(pt[:,0],0.,atol=4e-14)
    np.testing.assert_allclose(pt[:,1],B,rtol=2e-10,atol=2e-15)
    # ell is the Arrechea scale: log(2 sigma/ell²), equivalent to L=ell/sqrt(2).
    return pt[:,2]/(4*PI**2)-(C-2*B*math.log(ell))/(8*PI**2)


def residual(j,l,q,br,delta):
    L=l[:,None]+.5;k=np.hypot(L,q);v=(L/k)**2
    out=[];ap=paired_wkb(j)
    for i,((g,F,C),(_,_,base)) in enumerate(zip(kernels(j),kernels(BR))):
        da=br+delta
        diff=(delta*(-g+(F(v)*k*k+base)/(br*da))-(C-base)/da)/2
        p,r=ap[i]
        out.append((diff-p(v)/k-r(v)/k**3)*(2*L))
    return np.array(out)


def integrate_pair(j,ld,br_loads,count,qmax,n,order,*,edges=None):
    if count<1 or qmax<=0 or order<2:raise ValueError("invalid quadrature or mode cutoff")
    bins=(2**-16,2**-12,2**-8,2**-4,.25,.5,1.,2.,4.,8.,16.,32.,64.)
    a=np.array([0.,*[v for v in bins if v<qmax],qmax]) if edges is None else np.asarray(edges)
    x,w=np.polynomial.legendre.leggauss(order)
    widths=np.diff(a)/2
    q=(a[:-1,None]+widths[:,None]*(1+x)).ravel()
    weights=(widths[:,None]*w).ravel()
    ls=np.arange(count)
    ds=ld(ls,q,n=n)
    res=residual(j,ls,q,br_loads(ls,q),ds)
    return (res@weights).sum(axis=-1)/(4*PI**2)


def components(null,trace):
    radial,ang=null;rho=(radial+2*ang-trace)/4
    return dict(rho=float(rho),pr=float(radial-rho),pt=float(ang-rho),radial_null=float(radial),
                angular_null=float(ang),trace=float(trace))


def ultraviolet(j,series,br_series):
    """Paired kernel coefficients at k^-5 and k^-7, not counterterms."""
    def one(geom,coeff):
        a,b,c,d=(P(coeff[i]) for i in (1,3,5,7))
        inv2=a*a-b
        inv3=-c+2*a*b-a**3
        inv4=-d+2*a*c+b*b-3*a*a*b+a**4
        return [[-(g*c+F*inv3+C*inv2)/2,-(g*d+F*inv4+C*inv3)/2] for g,F,C in kernels(geom)]
    return [[v-w for v,w in zip(a,b)] for a,b in zip(one(j,series),one(BR,br_series))]


def complement(series,count,qmax):
    """Integrate the two leading omitted powers over the complement of the numerical rectangle."""
    x,w=np.polynomial.legendre.leggauss(12)
    L=np.arange(count)+.5
    # q=L*tan(theta), then t=sin(theta). The integrands in t are polynomials.
    t0=qmax/np.hypot(L,qmax)
    dt=(1-t0)/2
    t=t0[:,None]+dt[:,None]*(1+x)
    vf=1-((1+x)/2)**2
    values=[]
    for row in series:
        vals=[]
        for i,p in enumerate(row):
            nu=5+2*i; m=nu-2
            hn=count+.5+np.arange(512)
            end=hn[-1]+1
            # Euler–Maclaurin through B2, for this convergent Hurwitz zeta.
            zeta=np.sum(hn**(-m))+end**(1-m)/(m-1)+end**(-m)/2+m*end**(-m-1)/12
            u=1-t*t
            f=lambda v:v**(i+1)*p(v)
            vals.append((zeta*(f(vf)@w)+2*np.sum(L**(-m)*dt*(f(u)@w)))/(4*PI**2))
        values.append(vals)
    return np.array(values)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=['shot','bridge','optical-ern'],default='shot')
    parser.add_argument('--count',type=int,default=16)
    parser.add_argument('--qmax',type=float,default=16)
    parser.add_argument('--cells',type=int,default=1024)
    parser.add_argument('--order',type=int,default=8)
    parser.add_argument('--eta',type=float,help='flare of shot; refit end mass at the saved epsilon')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args();sys.path.insert(0,str(BASE))
    import mode_oracle as mode
    ld=mode.delta_loads
    target=None
    if args.case=='shot':
        ref=mode.metric_for(args.eta)
        ld=partial(ld,eta=args.eta,method='factorized')
        j=shot_jets(ref);ell=1.
        dseries=mode.laurent_polynomials(eta=args.eta)
        eta=ref['eta']; eps=ref['epsilon']; delta=eps/(360*PI)
        target=[-2*eta-delta,delta,j[0]+eta-1-delta,-2*eta]
    else:
        if args.eta is not None: parser.error('--eta is specific to the shot')
        import bridge_modes
        ld=bridge_modes.delta_loads
        j=bridge_jets(4) if args.case=='bridge' else (0.,.5,0.,-.5)
        # Primary input ℓ=M; express this in the physical bridge's throat units.
        ell=1/(2*2**.25) if args.case=='bridge' else 1.
        dseries=bridge_modes.laurent_polynomials()
    rem=integrate_pair(j,ld,mode.br_loads,args.count,args.qmax,args.cells,args.order)
    loc=local(j,ell)
    tail=complement(ultraviolet(j,dseries,mode.laurent_polynomials(True)),args.count,args.qmax)
    final=rem+loc+tail.sum(axis=1)
    est=components(final,invariants(j)[2])
    row=dict(case=args.case,jets=list(j),subtraction_length_over_a=ell,l_count=args.count,qmax=args.qmax,
             cells=args.cells,quadrature_order=args.order,local_addback=loc.tolist(),partial_remainder=rem.tolist(),
             finite_cutoff=components(rem+loc,invariants(j)[2]),
             added_complement_kminus5_kminus7=tail.tolist(),estimate=est,
             convention="Unit throat radius and local proper clock; a^4 <T>/hbar per scalar, zero extra finite curvature tensors; log(2 sigma/ell^2). UV completion by two leading powers, not a certified infinite sum.")
    if target is not None:
        keys=['rho','pr','pt','radial_null']
        source={k:8*PI*eps*est[k] for k in keys}
        row['metric']={k:ref[k] for k in ('d','epsilon','eta','normalized_N0','mass_slip')}
        row['geometry_required_8piGa2']=dict(zip(keys,target))
        row['computed_source_8piGa2']=source
        row['local_flare_from_source']=-source['radial_null']/2
        slope=parametrix(j)[0,0]/(4*PI**2)
        row['relative_null_mismatch']=(source['radial_null']-target[-1])/abs(target[-1])
        row['log_length_change_needed_if_gravity_frozen']=(target[-1]-source['radial_null'])/(8*PI*eps*slope) if slope else None
    s=json.dumps(row,indent=2,allow_nan=False)+'\n'
    if args.output:args.output.write_bytes(s.encode())
    else:print(s,end='')


if __name__=='__main__':main()
