"""Finite positive source with a retarded receiver, plus a fixed-cylinder control."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fkz_finite_core import quad
from shell_front import bisect

M, MP, Q, R0, A, B, OUTER = 1., 1.2, .8, 12., 4., 8., 20.
END = 40.
RP = M+math.sqrt(M*M-Q*Q)
RM = M-math.sqrt(M*M-Q*Q)
KAPPA = (RP-RM)/(2*RP**2)


def f(m, r):
    return 1-2*m/r+Q*Q/r**2


def tortoise(m, r):
    d = math.sqrt(m*m-Q*Q)
    outer, inner = m+d, m-d
    return r+(outer**2*math.log(r-outer)-inner**2*math.log(r-inner))/(2*d)


def rk4(fun, x, y, h):
    a = fun(x,y)
    b = fun(x+h/2,y+h*a/2)
    c = fun(x+h/2,y+h*b/2)
    d = fun(x+h,y+h*c)
    return y+h*(a+2*b+2*c+d)/6


def hermite(grid, values, slopes, x):
    i = min(int(np.searchsorted(grid,x,side="right"))-1,len(grid)-2)
    if i < 0 or x > grid[-1]:
        raise ValueError("outside interpolation domain")
    h = grid[i+1]-grid[i]
    u = (x-grid[i])/h
    y0,y1 = values[i:i+2]
    d0,d1 = slopes[i:i+2]
    a = 3*(y1-y0)-h*(2*d0+d1)
    b = 2*(y0-y1)+h*(d0+d1)
    return y0+u*(h*d0+u*(a+u*b)),d0+u*(2*a+3*u*b)/h


def source(n=3200, amplitude=.01):
    """Same reservoir in both branches; proper time s is zero before command."""
    w = ((1-Q*Q/R0**2)/math.sqrt(f(M,R0)*f(MP,R0))-1)/4
    e0 = R0*(math.sqrt(f(M,R0))-math.sqrt(f(MP,R0)))
    y0 = np.array([R0,0.,0.,0.,0.,e0])

    def velocities(y):
        r,u,dm,*_ = y
        bi,bo = math.sqrt(u*u+f(M+dm,r)), math.sqrt(u*u+f(MP,r))
        return bi,bo,1/(bi-u),1/(bo-u)

    def lum(s):
        return amplitude*math.sin(math.pi*(s-2)/3)**2 if 2<s<5 else 0.

    def rhs(s,y):
        r,u,dm,_,_,energy = y
        bi,bo,vi,vo=velocities(y)
        power = lum(s)
        pressure = w*energy/(4*math.pi*r*r)
        acc = ((8*math.pi*pressure-(bo-bi)/r-(MP-Q*Q/r)/(r*r*bo)
               +((M+dm-Q*Q/r)/r**2+power/r)/bi)/(1/bo-1/bi))
        return np.array([u,acc,power/vi,vi,vo,-power-8*math.pi*r*u*pressure])

    s = np.linspace(0,END,n+1)
    ys = [y0]
    for i in range(n):
        ys.append(rk4(rhs,s[i],ys[-1],s[i+1]-s[i]))
    y = np.asarray(ys)
    derivatives = np.asarray([rhs(x,z) for x,z in zip(s,y)])
    if not (np.all((y[:,0]>B)&(y[:,0]<OUTER)&(y[:,5]>0)&(y[:,2]<MP-M))
            and np.all(np.diff(y[:,3])>0) and np.all(np.diff(y[:,4])>0)):
        raise ValueError("source or stations leave the regular domain")
    r,u,dm = y[:,:3].T
    residual = y[:,5]-r*(np.sqrt(u*u+f(M+dm,r))-np.sqrt(u*u+f(MP,r)))

    def shell(sq):
        if sq<0:
            return np.array([R0,0.,0.,sq/math.sqrt(f(M,R0)),sq/math.sqrt(f(MP,R0)),e0])
        return hermite(s,y,derivatives,sq)[0]

    def mass(v):
        if v<=0:
            return 0.,0.
        if v>=y[-1,3]:
            return float(y[-1,2]),0.
        return hermite(y[:,3],y[:,2],derivatives[:,2]/derivatives[:,3],v)

    def radius(v):
        if v<=0:
            return R0
        return hermite(y[:,3],y[:,0],derivatives[:,0]/derivatives[:,3],v)[0]

    def weighted(sq):
        state = shell(sq)
        return math.exp(-KAPPA*state[3])*lum(sq)/velocities(state)[2]

    return {"shell":shell,"mass":mass,"radius":radius,"velocity":velocities,
            "source_max_constraint_residual":float(np.max(np.abs(residual))),
            "v_pulse_end":float(shell(5)[3]),"delta_m":float(y[-1,2]),"v_max":float(y[-1,3]),
            "weighted_flux":quad(weighted,2,5)}


def echo(d, x, h=.005, outer=False):
    """Fixed timelike station and ideal inner reflection at A, in units M=c=1."""
    y1 = d["shell"](x*math.sqrt(f(MP,R0)) if x<0
                    else bisect(lambda s:d["shell"](s)[4]-x,0,END)) if outer else None
    v0 = x if y1 is None else y1[3]
    def flow(r,y):
        dm, md = d["mass"](y[0])
        fc = f(M+dm,r)
        if fc<=0:
            raise ValueError("retarded echo encounters trapped region")
        return np.array([2/fc,4*md/(r*fc**2),2*math.sqrt(f(M+dm,B))/fc])

    y,r = np.array([v0,0.,0.]),A
    if not outer:
        while r<B:
            dz = min(h,B-r)
            y=rk4(flow,r,y,dz)
            r+=dz
        slope=math.exp(y[1])*math.sqrt(f(M+d["mass"](y[0])[0],B)/f(M+d["mass"](v0)[0],B))
        return float(y[2]),slope,float(y[0])

    while r<OUTER:
        z=rk4(flow,r,y,h)
        if z[0]>d["v_max"]:
            raise ValueError("shell trajectory stops before the retarded echo")
        if r+h>=d["radius"](z[0]):
            u=bisect(lambda dr: r+dr-d["radius"](rk4(flow,r,y,dr)[0]),0,h)
            y=rk4(flow,r,y,u)
            s3=(y[0]*math.sqrt(f(M,R0)) if y[0]<0
                else bisect(lambda s:d["shell"](s)[3]-y[0],0,END))
            y3=d["shell"](s3)
            _,_,vi1,vo1=d["velocity"](y1)
            bi3,bo3,_,_=d["velocity"](y3)
            vr=(y3[4]+2*(tortoise(MP,OUTER)-tortoise(MP,y3[0])))
            slope=math.exp(y[1])*vi1/vo1*(bi3+y3[1])/(bo3+y3[1])
            return (vr-x)*math.sqrt(f(MP,OUTER)),slope,float(vr)
        r+=h
        y=z
    raise ValueError("missed source-shell intersection")


def horizon(d,n=2400):
    """Past continuation of the final charged horizon inside this Vaidya domain."""
    dm = d["delta_m"]
    end=d["v_pulse_end"]
    delta=dm+(2*M*dm+dm**2)/(math.sqrt((M+dm)**2-Q*Q)+(RP-M))
    def slope(v,z):
        m,_=d["mass"](v)
        return (z*(RP-RM+z)-2*m*(RP+z))/(2*(RP+z)**2)
    for i in range(n):
        delta=rk4(slope,end*(1-i/n),delta,-end/n)
    linear=d["weighted_flux"]/(KAPPA*RP)
    return float(delta),linear


def frozen_rn_seed(w, v=0.):
    """FGM Eq. 23 tortoise normalization; half the nominal affine opening."""
    return RP*((RP-RM)/RM)**((RM/RP)**2)*math.exp(KAPPA*(v-2*RP))*w/2


def information_control(sigma):
    """Local smooth quotient diffeomorphism: sharp prefix is not a receiver record."""
    amp,alpha,L,c,center,ell=.08,1.75,1.7,2.,1.4,.5
    K=c/(24*math.pi)
    def jets(x):
        z=1-x*x
        b=-math.exp(1-1/z)
        p=-2*x/z**2
        pp=-2/z**2-8*x*x/z**3
        d=amp*sigma**(alpha-1)*b*p
        g0=amp*sigma**(alpha-2)*b*(pp+p*p)/(1+d)
        return (-K*(d+d*d/2)+K*g0*g0/2),g0
    bulk=lambda x:jets(x)[0]
    energy=sigma*quad(bulk,-1,1)
    W=lambda x:4/L*math.cos((center+sigma*x)/4)**2
    prefix=sigma*quad(lambda x:W(x)*bulk(x)-K/L*math.sin((center+sigma*x)/2)*jets(x)[1],-1,0)-K*W(0)*jets(0)[1]
    entropy=2*math.pi*sigma*quad(lambda x:(math.cos(sigma*x)-math.cos(ell))*bulk(x)
                              -K*math.sin(sigma*x)*jets(x)[1],-1,1)/math.sin(ell)
    # Receiver stops at the sharp cut q=center, inside the support of the state change.
    half=.25
    m=2*math.pi*sigma*quad(lambda x:(math.cos(half+sigma*x)-math.cos(half))*bulk(x)
                         -K*math.sin(half+sigma*x)*jets(x)[1],-1,0)/math.sin(half)
    d=-amp*sigma**alpha/2
    endpoint=-c/6*math.log1p(-2*math.sin(d/2)**2+math.sin(d)/math.tan(half))
    upto_cut=m+endpoint
    return {"sigma":sigma,"hard_prefix_delta_ane":prefix,"cylinder_excess_energy":energy,
            "receiver_arc_relative_entropy":entropy,
            "all_records_tv_bound":min(1.,math.sqrt(entropy/2)),
            "energy_only_tv_bound":min(1.,math.sqrt(math.pi*math.tan(ell/2)*energy)),
            "straddling_cut_modular_energy":m,"straddling_cut_endpoint_term":endpoint,
            "straddling_cut_tv_bound":min(1.,math.sqrt(upto_cut/2))}


def run(n=3200):
    on,off=source(n),source(n,0.)
    h=16/n
    def rows(labels,outer):
        out=[]
        for x in labels:
            a,slope,arrival=echo(on,x,h,outer)
            b,_,_=echo(off,x,h,outer)
            dh=1e-3
            _,_,plus=echo(on,x+dh,h,outer)
            _,_,minus=echo(on,x-dh,h,outer)
            if outer:
                fd=(plus-minus)/(2*dh)
            else:
                cv=lambda v:math.sqrt(f(M+on["mass"](v)[0],B))
                fd=(plus-minus)/(2*dh)*cv(arrival)/cv(x)
            out.append({"launch_v":x,"elapsed_proper":a,"control_elapsed_proper":b,
                        "excess_proper":a-b,"slope":slope,"slope_finite_difference_error":abs(slope-fd)})
        return out
    small=source(n,1e-5)
    tab=json.loads(Path(__file__).with_name("fgm_budget_results.json").read_text(encoding="utf-8"))
    rho_seed=frozen_rn_seed(tab["nominal"]["opening_w"])
    exit_sep,linear=horizon(on)
    small_sep,small_linear=horizon(small)
    beta0=math.sqrt(f(M,R0))
    beta_outer=math.sqrt(f(MP,R0))
    clock_outer=math.sqrt(f(MP,OUTER))
    first_affected_launch=(2/beta0-2*(tortoise(M,R0)-tortoise(M,A)))*beta0/beta_outer
    earliest_affected_receipt=(2/beta_outer+2*(tortoise(MP,OUTER)-tortoise(MP,R0)))*clock_outer
    flux_per_unit=beta0*quad(lambda s:math.exp(-KAPPA*s/beta0)*math.sin(math.pi*(s-2)/3)**2,2,5)
    gain=flux_per_unit/(KAPPA*RP)
    separation=2*tab["nominal"]["a"]
    tension_force=(tab["central_and_outer_conic_factors"][0]-tab["central_and_outer_conic_factors"][1])/4
    growth=math.sqrt(4*(M*M+Q*Q)/(M*separation**3))
    dwell=tab["nominal"]["nominal_required_clock_advance"]/(1-math.sqrt(f(M+.01,10)/f(M,10)))
    return {"status":"operational RN precursor control and fixed-cylinder information bound; no matched FGM evolution",
            "source":{"delta_m":on["delta_m"],"junction_max_error":on["source_max_constraint_residual"]},
            "inside_station":rows((-20,-8,0,4,8),False),
            "outside_station":rows((-30,-15,-5,0,4,8,16),True),
            "outer_onset":{"first_echo_launch_v_plus_at_support_boundary":first_affected_launch,
                           "earliest_affected_receipt_tau_from_v_plus_zero":earliest_affected_receipt},
            "conditional_exit":{"fgm_frozen_optimal_seed_r_minus_rp_at_fixed_local_v0":rho_seed,
                    "backward_integrated_threshold_r_minus_rp_at_v0":exit_sep,
                    "strong_pulse_exact_over_linear":exit_sep/linear,
                    "positive_pulse_threshold_over_frozen_seed":exit_sep/rho_seed,
                    "weak_pulse_exact_over_linear":small_sep/small_linear,
                    "linear_response_per_unit_positive_luminosity":gain,
                    "estimated_closure_luminosity_at_this_epoch":rho_seed/gain,
                    "estimated_delivered_mass_at_closure":rho_seed/gain*1.5*beta0},
            "constant_tension_weak_field_screen":{
                "dwell_frozen_proxy":dwell,"e_fold_length":1/growth,"e_folds_during_dwell":dwell*growth,
                "tension_force_fractional_mismatch":tension_force/((M*M+Q*Q)/separation**2)-1},
            "fixed_cylinder":[information_control(s) for s in (.1,.01,.001,1e-5)]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--steps",type=int,default=3200)
    a=p.parse_args()
    if a.steps<800:
        p.error("--steps must be >= 800")
    data=run(a.steps)
    a.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    e=data["outside_station"][-1]
    print(f"retarded outer echo: elapsed={e['elapsed_proper']:.9f} M, slope={e['slope']:.9f}; "
          "earlier independently selectable bit = NOT_DEMONSTRATED")
