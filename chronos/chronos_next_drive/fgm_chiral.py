"""Finite RN shell ray-map controls and deck-equivariant FGM chiral-energy tests."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fermion_forcing import envelope, quadrature
from shell_front import bisect, lapse


M, DM, Q, R0, R1, RAMP = 1., .01, .8, 10., 9., 100.
ALPHA = math.sqrt(lapse(M+DM,Q,R0)/lapse(M,Q,R0))
KAPPA = ALPHA*.6/1.6**2


def shell(s,returning=False):
    """Shell proper time on one leg, pressure reconstructed in the ordinary Israel branch."""
    u=s/RAMP
    width=R0-R1
    radius=R0-width*envelope(u,1) if not returning else R1+width*envelope(u,1)
    factor=width*(1 if returning else -1)
    velocity=factor*envelope(u,1,1)/RAMP
    accel=factor*envelope(u,1,2)/RAMP**2
    fi,fe=lapse(M,Q,radius),lapse(M+DM,Q,radius)
    di=2*M/radius**2-2*Q**2/radius**3
    de=2*(M+DM)/radius**2-2*Q**2/radius**3
    bi,be=np.sqrt(fi+velocity**2),np.sqrt(fe+velocity**2)
    bip=velocity*(di/2+accel)/bi
    bep=velocity*(de/2+accel)/be
    sigma=2*DM/(4*math.pi*radius**2*(bi+be))
    ratio=radius*((accel+di/2)/bi+(accel+de/2)/be)/(2*(bi+be))
    dsigma=-sigma*(2*velocity/radius+(bip+bep)/(bi+be))
    constraint=dsigma+2*velocity*sigma*(1+ratio)/radius
    return velocity,accel,bi,be,bip,bep,sigma,ratio,constraint


def mesh(n,eps):
    """Ray maps on the two ramps: logarithmic affine label, phase, log derivative and weights."""
    z,w=quadrature(12)
    starts=np.arange(n)*RAMP/n
    width=RAMP/n
    times=starts[:,None]+width*(1+z)/2
    gauss_weights=np.broadcast_to(width*w/2,times.shape)
    accumulated=np.zeros(2)
    blocks=[]
    clock_phase=0.

    def dx(s,returning):
        vel,_,bi,be,*_=shell(s,returning)
        xo=KAPPA/(be-eps*vel)
        df=KAPPA/(ALPHA*(bi-eps*vel))-xo
        return np.stack((xo,df),axis=-1)

    for returning in (False,True):
        vel,acc,bi,be,d_i,d_e,sigma,ratio,residual=shell(times,returning)
        speeds=dx(times,returning)
        full=np.einsum("j,ijk->ik",width*w/2,speeds)
        prior=np.vstack((np.zeros(2),np.cumsum(full,axis=0)[:-1]))+accumulated
        widths=(times-starts[:,None])/2
        part_times=starts[:,None,None]+widths[:,:,None]*(1+z)
        part_speeds=dx(part_times,returning)
        local=widths[:,:,None]*np.einsum("k,ijkm->ijm",w,part_speeds)
        xy=prior[:,None,:]+local
        xo,df=speeds[...,0],speeds[...,1]
        log_rate=np.log((be-eps*vel)/(ALPHA*(bi-eps*vel)))
        derivative=df+(d_e-eps*acc)/(be-eps*vel)-(d_i-eps*acc)/(bi-eps*vel)
        blocks.append((xy[...,0],xy[...,1],log_rate,derivative,xo,gauss_weights,
                       sigma,ratio,residual))
        accumulated+=np.sum(full,axis=0)
        r=R0-(R0-R1)*envelope(times,RAMP) if not returning else R1+(R0-R1)*envelope(times,RAMP)
        ti,te=bi/lapse(M,Q,r),be/lapse(M+DM,Q,r)
        clock_phase+=float(np.sum(gauss_weights*(ti/ALPHA-te)))
    return tuple(np.concatenate(x) for x in zip(*blocks)),accumulated,clock_phase


def image_tail(log_x):
    """Integral from exp(log_x) to infinity of (1+u^2)^-2."""
    if log_x>5:
        q=math.exp(-log_x)
        return q**3*sum((-1)**n*(n+1)*q**(2*n)/(2*n+3) for n in range(6))
    return (math.atan2(1,math.exp(log_x))-1/(2*math.cosh(log_x)))/2


def local_state(trace,x_start):
    """One positive-affine branch, normalized by the original negative half-line ANE magnitude."""
    (log_x,df,log_ratio,derivative,xrate,weights,*_),end,_=trace
    x=log_x+x_start
    y=x+df
    base_log=x-2*np.logaddexp(0,2*x)
    changed=2*(df+log_ratio)+2*(np.logaddexp(0,2*x)-np.logaddexp(0,2*y))
    image_diff=float(np.sum(weights*xrate*np.exp(base_log)*np.expm1(changed)))
    f=x_start+float(end[0])
    final_delta=float(end[1])
    image_diff+=math.exp(final_delta)*image_tail(f+final_delta)-image_tail(f)
    image_diff*=-4/math.pi
    anomaly=float(np.sum(weights*derivative*derivative*np.exp(-x)/xrate))/(3*math.pi)
    return {"image_change_over_abs_baseline":image_diff,"schwarzian_over_abs_baseline":anomaly,
            "total_over_abs_baseline":-1+image_diff+anomaly}


def deck_energy(eps,n=96):
    """Compact on one cylinder arc, extended periodically with period 2*pi."""
    nodes,w=quadrature(n)
    x=(1+nodes)/2
    lo,hi=.4,2.6
    q=lo+(hi-lo)*x
    coeff=(0,0,0,0,256,-1024,1536,-1024,256)
    d1,d2,d3=(eps*np.polynomial.polynomial.polyval(x,np.polynomial.polynomial.polyder(coeff,k))/(hi-lo)**k
              for k in (1,2,3))
    hp=1+d1
    if np.any(hp<=0):
        raise ValueError("not a positive ray-map lift")
    sch=d3/hp-1.5*(d2/hp)**2
    dt=-(4/(3*math.pi))*(2*d1+d1*d1+2*sch)*(hi-lo)/2
    weights=np.cos(q/4)**2
    plus,minus=float(np.dot(w,dt*weights)),float(np.dot(w,dt*(1-weights)))
    first=-.5/math.pi*np.dot(w,(hi-lo)/2*np.sin(q/2)*np.polynomial.polynomial.polyval(x,coeff))
    return {"positive_half_change_over_own_baseline":plus,"negative_half_change_over_own_baseline":minus,
            "complete_change_over_own_baseline":(plus+minus)/2,
            "analytic_first_variation_positive_half":float(first)}


def periodic_window(mode,depth):
    """Sharp magnitude of the lower weighted 2D cylinder energy / |uniform vacuum energy|."""
    if not isinstance(mode,int) or mode<1 or not 0<=depth<1:
        raise ValueError("need a positive periodic cosine weight")
    return 1+(mode*mode-1)*(1-math.sqrt(1-depth*depth))


def run():
    in_ray,out_ray=(mesh(32,eps) for eps in (1,-1))
    finer=(mesh(64,1),mesh(64,-1))
    starts=(-30,-18,-6,0,6)
    table=[[local_state(ray,t) for t in starts] for ray in (in_ray,out_ray)]
    comparisons=[abs(local_state(a,t)["total_over_abs_baseline"]
                     -local_state(b,t)["total_over_abs_baseline"])
                 for a,b in zip((in_ray,out_ray),finer) for t in starts]
    rows,end,phase=in_ray
    vi=lapse(M,Q,R1)
    q1=math.sqrt(lapse(M+DM,Q,R1)/vi)
    clock_rate=q1/ALPHA-1
    reaching=(626.82+phase)/(-clock_rate)
    scan=np.linspace(-36,12,161)
    extremal=[]
    for ray in finer:
        observed=np.array([local_state(ray,float(t))["total_over_abs_baseline"] for t in scan])
        j=int(np.argmin(observed))
        cutoff=bisect(lambda t:local_state(ray,t)["total_over_abs_baseline"],-36.,-24.)
        extremal.append({"minimum_on_grid":float(observed[j]),"minimum_start_log_U_over_L":float(scan[j]),
                         "zero_of_one_branch_ane":cutoff,
                         "nominal_frozen_throat_shortening_at_minimum":
                            2*math.log(-float(observed[j]))/(.6/1.6**2)})
    return {
        "scope":"exact spherical shell and one-branch chiral transport control; deck-equivariant complete generator theorem is separate; no driven 4D quotient geometry",
        "shell":{"m_minus":M,"delta_m":DM,"Q":Q,"radii":[R0,R1,R0],"ramp_proper_duration":RAMP,
                 "max_sampled_abs_pressure_over_density":float(np.max(np.abs(rows[-2]))),
                 "min_sampled_sigma":float(np.min(rows[-3])),
                 "max_shell_conservation_residual":float(np.max(np.abs(rows[-1]))),
                 "static_clock_scale":ALPHA,"retained_clock_phase_without_hold":phase,
                 "ingoing_and_outgoing_late_affine_log_dilation":[float(end[1]),float(out_ray[1][1])],
                 "forced_negative_side_derivative_if_using_one_global_deck_equivariant_map":
                    math.exp(-float(end[1])),
                 "positive_side_pre_drive_derivative":1.,
                 "hold_rate":clock_rate,"standalone_hold_for_clock_phase_minus_626_82":reaching},
        "positive_half_local_test":{"start_log_U_over_L":starts,
                                    "ingoing":table[0],"outgoing":table[1],
                                    "max_32_64_panel_disagreement":max(comparisons),
                                    "scan_grid":[-36,12,161],
                                    "finite_scan_ingoing_outgoing":extremal},
        "global_deck_compatible_test":{"positive_bump":deck_energy(.002),"negative_bump":deck_energy(-.002)},
        "normalized_negative_energy_bound_for_periodic_window_depth_point6":{
            str(mode):periodic_window(mode,.6) for mode in (1,2,3)},
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(data,encoding="utf-8",newline="\n")
    print(data,end="")
