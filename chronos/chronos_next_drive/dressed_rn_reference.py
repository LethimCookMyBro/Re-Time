"""First-order optical tests on a fixed-charge extremal RN reference; |Q|=G=c=1."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

PI = math.pi
NORM = 2880*PI**2
RULE = np.polynomial.legendre.leggauss(6)


def defect(z):
    """CT stress-density cocycle, ordered t, radial, angular; z=r-1>0."""
    z = np.asarray(z, dtype=float)
    if np.any(~np.isfinite(z)) or np.any(z <= 0):
        raise ValueError("positive finite inversion coordinate required")
    b, l, d = z**4-1, z*z*np.log(z), (1+z)**6
    return np.array([(b-40*z**3-72*l+40*z)/d, (b-16*z**3-24*l+16*z)/d,
                     (b+28*z**3+48*l-28*z)/d])


def quad(fun, lo, hi, knots=()):
    """Gauss integration split at every published interpolation vertex."""
    if hi < lo:
        raise ValueError("reversed integration interval")
    if hi == lo:
        return 0.
    k = np.asarray(knots)
    edges = np.unique(np.r_[lo, k[(lo < k) & (k < hi)], hi])
    a, d = edges[:-1], np.diff(edges)/2
    nodes = a[:, None] + d[:, None]*(1+RULE[0])
    return float(d @ (fun(nodes) @ RULE[1]))


def interp(curve, x):
    r,y = curve.T
    if np.any(np.asarray(x)<r[0]) or np.any(np.asarray(x)>r[-1]):
        raise ValueError("outside measured graph")
    return np.interp(x,r,y)


def far_optics(m, q, ell2):
    """s=R/N, U=(ds/dl_opt)^2; expansion through s^-3, not an interior solution."""
    if not all(map(math.isfinite,(m,q,ell2))) or m<=0 or ell2<0:
        raise ValueError("positive ADM mass and nonnegative n*G*hbar required")
    d = q*q-m*m
    return [-4*m, 3*d, 6*m*d-ell2*m/(5*PI)]


def transit(r1, r2, mu, lapse_tail, knots):
    """One-way optical coordinate time shift at fixed s endpoints vs equal ADM,Q RN."""
    if not 2 < r1 < r2:
        raise ValueError("use distinct endpoints on outer side of photon sphere")
    F=lambda r: (1-1/r)**2
    def boundary(r):
        h=lapse_tail(r)+mu(r)/(r*F(r))
        return -r*(r-1)/(r-2)*h/F(r)
    val=quad(lambda r: np.vectorize(lambda x:lapse_tail(x)/F(x)+2*mu(x)/(x*F(x)**2))(r),r1,r2,knots)
    return val+boundary(r2)-boundary(r1)


def path_coeff(s, p):
    """Action variation coefficients for diagonal metric variations at fixed Weyl factor."""
    z=np.exp(s); r=1+z; C=z/r**2
    if p is None:  # Exact inversion is an independent oracle for the same local variation.
        w,wp,wpp=-s,-1.,0.
    else:
        h=np.exp(p*s)
        w,wp,wpp=np.log1p(h)/p-s,-1/(1+h),p*h/(1+h)**2
    def coeff(u, endpoint):
        a,c=1/r+u*wp,z/r+u*wp
        k0=-(-C+u*wpp+a*(a-c)); k1=-a*c; k2=-(C+u*wpp); k3=1-c*c
        i,j,k=k0+2*k1,k0+2*k2,k1+k2+k3
        if endpoint:
            rr=i+j+2*k
            P,x,y,v,h=rr**2,4*rr,8*rr,8*rr,4*rr
        else:
            P=4*(k0*k0+2*k1*k1+2*k2*k2+k3*k3)-(i*i+j*j+2*k*k)
            x,y,v,h=8*k0-2*i-2*j,16*k1-4*i-4*k,16*k2-4*j-4*k,8*k3-4*k
        return np.array([[P,-((2*a-c)*x+c*y),-x],
                         [P-2*(k0*x+k1*y+k2*v)+2*c*c*h,a*x+c*v,0*s],
                         [P-h,-(a*y+c*v+2*c*h)/2,-v/2]])
    g,wg=np.polynomial.legendre.leggauss(3)
    bulk=sum(v*coeff((1+u)/2,False) for u,v in zip(g,wg))/2
    return C*(w*bulk-coeff(1,True)/12)


def local_defect(z,p,radius=.018):
    """Euler derivatives L0-L1'+L2'' using analytic Cauchy derivatives in log z."""
    z=np.asarray(z,dtype=float)
    if np.any((z<=0)|(z>1)) or not np.all(np.isfinite(z)) or (p is not None and not 1<=p<=12):
        raise ValueError("compact half interval 0<z<=1 and tested 1<=p<=12 required")
    s=np.log(z)
    E=path_coeff(s,p)[:,0]
    for phase in np.exp(2j*PI*np.arange(12)/12):
        l=path_coeff(s+radius*phase,p)
        E=E+(-l[:,1]/(radius*phase)+2*l[:,2]/(radius*phase)**2).real/12
    return E


def bridge_source(curves,knots,p,strokes):
    """Conformal Boulware-image state on a complete, prescribed two-ended geometry (M=Q=1)."""
    def stress(z):
        r=1+z
        om_inv=z/(1+z**p)**(1/p)
        original=np.array([interp(c,r) for c in curves])
        return om_inv**4*(original+local_defect(z,p)/(NORM*z*r*r))
    def density(z):
        t,pr,_=stress(z)
        R=(1+z)*(1+z**p)**(1/p)/z
        return -4*PI*R*(pr-t)*(1+z)**2/z**2
    v=quad(density,0,1,knots-1)
    throat=stress(np.asarray(1.)).tolist()
    a=2*2**(1/p)
    required_pr=(-1/a**2+1/a**4)/(8*PI)
    return dict(p=p,throat_radius=a,stress_mixed_t_r_angular_at_throat=throat,
                quantum_half_opening_per_nGhbar_over_M2=v,required_opening=1.,
                required_nGhbar_over_M2_from_opening=1/v,
                required_nGhbar_over_M2_from_throat_pressure=required_pr/throat[1],
                throat_radial_stroke_scale=strokes[1]/2**(4/p),
                opening_stroke_scale=(strokes[0]+strokes[1])*4*PI*quad(lambda z:
                    z*(1+z)**3/(1+z**p)**(3/p),0,1,knots-1))

def run(fig,ext):
    get=lambda v,k:np.array(fig[v]['curves'][k]['centerline'],dtype=float)
    cf='figure2_conformal'; mf='figure7_minimal_integrals'
    curves=[get(cf,k) for k in ('tt','rr','angular')]
    mt,lp=[get(mf,k) for k in ('multiplicative_M','R')]
    knots=np.unique(np.concatenate([v[:,0] for v in curves]))
    t=lambda r:interp(curves[0],r)
    delta=lambda r:interp(curves[1],r)-t(r)
    mum=lambda r:(1-1/(2*r))*interp(mt,r)
    psi=lambda r:interp(lp,r)
    muc=lambda r:-4*PI*quad(lambda u:u*u*t(u),1,r,knots)
    m2=muc(2.)
    # Exact integrals of the CT tensor defect; neither is a fitted large-r tail.
    dm=(19/80+12*math.log(2)/5)/(720*PI)
    dl=(-9+12*math.log(2))/(720*PI)
    mass=2*m2-dm
    lc=4*PI*quad(lambda z:(1+z)**3*z*delta(1+z),0,1,knots-1)+dl
    lm=lc+2*(m2-mum(2))
    psi_inf=psi(2)+lm
    def lc_r(r):
        return lc-4*PI*quad(lambda u:u*delta(u)/(1-1/u)**2,2,r,knots)
    # The plotting stroke is an indicative readout scale, not an error certificate.
    st=[fig[cf]['curves'][k]['half_stroke_in_ordinate'] for k in ('tt','rr','angular')]
    sm=4*PI*7/3*st[0]
    sl=4*PI*(st[0]+st[1])*quad(lambda z:z*(1+z)**3,0,1)
    residual={}
    for i,k in enumerate(('tt','rr','angular')):
        rr=np.linspace(2.01,6.,250)
        z=1/(rr-1)
        mapped=z**4*(interp(curves[i],1+z)+defect(z)[i]/(NORM*(1+z)**2))
        dev=np.abs(mapped-interp(curves[i],rr))
        idx=int(np.argmax(dev))
        residual[k]=dict(max_absolute=float(dev[idx]),r_at_max=float(rr[idx]),
                         max_in_combined_half_strokes=float(np.max(dev/(st[i]*(1+z**4)))))
    row=ext['runs'][-1]
    a,b=1+4/row['S'],1+8/row['S']
    ref=[mum(b)-mum(a),psi(a)-psi(b)]
    diff=[row['mass_total'],row['flare_total']]
    s7=fig[mf]['curves']['multiplicative_M']['half_stroke_in_ordinate']
    sR=fig[mf]['curves']['R']['half_stroke_in_ordinate']
    transit_rows=[]
    for left,right in [(2.5,3.5),(3.,5.)]:
        tc=transit(left,right,lambda r:muc(r)-mass,lc_r,knots)
        tm=transit(left,right,lambda r:mum(r)-mass,lambda r:psi_inf-psi(r),np.unique(np.r_[mt[:,0],lp[:,0]]))
        baseline=(right-left)+2*math.log((right-1)/(left-1))+1/(left-1)-1/(right-1)
        transit_rows.append(dict(seed_areal_endpoints=[left,right],fixed_optical_radii=[u*u/(u-1) for u in (left,right)],
                                 zeroth_order_one_way_time=baseline,conformal_correction_vs_equal_ADM_RN=tc,
                                 minimal_independent_profiles_vs_equal_ADM_RN=tm,abs_difference=abs(tc-tm)))
    return dict(units="Q=1; dimensionless coefficients per epsilon=nG*hbar/Q^2; asymptotic clock. Fixed finite couplings as in 2025 reference.",
        folded=dict(mu_conf_2=m2,mu_min_2=mum(2),mu_ADM=mass,psi_conf_inf_minus_2=lc,
                    psi_min_inf_minus_2=lm,psi_min_inf_horizon_gauge=psi_inf,wick_square_2=(m2-mum(2))/PI,
                    fractional_bcrit_shift_vs_4Q=lc+2*m2,
                    fractional_bcrit_shift_vs_equal_ADM_Q_RN=lc+2*(m2-mass),
                    mass_stroke_scale=2*sm,bcrit_stroke_scale=sl+2*sm),
        mapped_stress_vs_outer_figure=residual,transit=transit_rows,
        complete_conformal_bridges=[bridge_source(curves,knots,p,st) for p in (3,4,8)],
        exterior_minimal=dict(areal_interval=[a,b],reference_mass_flare=ref,state_difference=diff,
                              total_mass_flare=list(np.array(ref)+diff),
                              reference_visual_scales=[s7*(2-.5/a-.5/b),2*sR],
                              omitted_mode_bounds=ext['absolute_mode_tail_bounds']),
        far=dict(U_coefficients_equal_M_Q_nGhbar_1=far_optics(1,1,1),
                 geometry="fixed-ERN optical geometry instead has U=1-4M/s exactly"),
        scope="Graph reconstruction and vacuum-stress calculation, not measured effects, not a coupled two-ended solver. Transit is a difference of positive external light travel times, not earlier receipt.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    base=Path(__file__).resolve().parents[2]/'research-mission/dressed-rn-reference-verification'
    p.add_argument('--inputs',type=Path,default=base); p.add_argument('--output',type=Path)
    args=p.parse_args()
    result=run(*(json.loads((args.inputs/n).read_bytes()) for n in ('figure-results.json','exterior-results.json')))
    out=json.dumps(result,indent=2,allow_nan=False)+'\n'
    if args.output: args.output.write_bytes(out.encode())
    else: print(out,end='')
