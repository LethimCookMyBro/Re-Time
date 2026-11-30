"""Same-station null calibration in Fermi's fixed metric, not a field or matter solution.

Distances are divided by torus R, times by R/c, and affine momentum by -p_t.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path

import numpy as np

from ori_collar import run as ori_run
from ori_ltb import quadrature

PUBLISHED=(.09,10.)
WIDE=(.068,.4)
R0=2.
OMEGA=.009003


def profile(r,z):
    p=math.hypot(r-1,z)
    w=(.8-p)/.2
    if w<=0:
        return 0.,0.,0.
    if w>=1:
        return 1.,0.,0.
    f=1-w
    v=w**4*(35*f**3+21*w*f*f+7*w*w*f+w**3)
    dp=-700*w**3*f**3/p
    return v,dp*(r-1),dp*z


def kinematics(r,z,omega,metric=PUBLISHED):
    A,B=metric
    x,xr,xz=profile(r,z)
    u=1-x
    d=r*u*u+A*B*x*x
    plus=(r-omega)*u+(B*omega+A)*x
    minus=(r+omega)*u+(B*omega-A)*x
    e0=(plus+minus)/(2*d)
    e1=(plus-minus)/(2*d)
    f=plus*minus/(d*d)
    k=-2*r*u+2*A*B*x
    def grad(xx,xrad):
        pp=(B*omega+A-r+omega)*xx+u*xrad
        mm=(B*omega-A-r-omega)*xx+u*xrad
        return (pp*minus+plus*mm)/d**2-2*f*(k*xx+u*u*xrad)/d
    return f,grad(xr,1.),grad(xz,0.),(r*u*e0-A*x*e1)/d,(B*x*e0+u*e1)/d,e0


def plane(omega,n=192,metric=PUBLISHED):
    A,B=metric
    if not A/B<omega<.2:
        raise ValueError("this flat-turning branch requires a/b<omega<.2")
    flat=2*(math.sqrt(.2**2-omega**2)+math.sqrt(R0**2-omega**2)-math.sqrt(1.8**2-omega**2))
    phi=2*(math.asin(omega/.2)-math.pi/2+math.asin(omega/R0)-math.asin(omega/1.8))
    core_affine=2.4*A/math.sqrt((omega-A/B)*(omega+A/B))
    y=np.array([flat-core_affine/B**2,phi+core_affine*omega/A**2,flat+core_affine])
    nodes,w=quadrature(n)
    for left in (.2,1.6):
        for r,t in zip(left+.2*nodes,w):
            f,_,_,dt,dp,_=kinematics(float(r),0.,omega,metric)
            y += .4*t/math.sqrt(f)*np.array([dt,dp,1.])
    return tuple(map(float,y))


def all_azimuths_bound(omega_hi, relay_speed_fraction=.9):
    """Uniform planar upper time to a ring relay with all azimuths covered."""
    A,B=PUBLISHED
    if not A/B<omega_hi<=.01 or not 0<relay_speed_fraction<1:
        raise ValueError("outside the proved angular/subluminal relay domain")
    flat=2*(.2+(R0-1.8)/math.sqrt(1-(.01/1.8)**2))
    walls=.8*3/math.sqrt(1-(.01/.2)**2)
    core=-2.4*A/(B**2*math.sqrt((omega_hi-A/B)*(omega_hi+A/B)))
    return flat+walls+core+math.pi*R0/relay_speed_fraction


def variant_planar_bound():
    """Exact signed upper sum over the whole stated omega interval, not samples."""
    F=Fraction
    a,b,w0,w1=map(F,(".068",".4",".18495",".18505"))
    mesh=32
    def shape(r):
        x=(F(4,5)-abs(r-1))*5
        y=1-x
        return x**4*(35*y**3+21*x*y*y+7*x*x*y+x**3)
    def sqrt_down(r):
        grid=10**8
        return F(math.isqrt(r.numerator*grid**2//r.denominator),grid)
    half_wall=F(0)
    for start in (F(1,5),F(8,5)):
        for i in range(mesh):
            lo,hi=start+F(i,5*mesh),start+F(i+1,5*mesh)
            xl,xh=sorted((shape(lo),shape(hi)))
            ul,uh=1-xh,1-xl
            numer=hi**2*uh**2-a*a*xl*xl+w1*uh*xh*(b*hi+a)
            det=lo*ul**2+a*b*xl**2
            plus=(lo-w1)*ul+(b*w0+a)*xl
            minus=(lo+w0)*ul+(b*w0-a)*xl
            half_wall+=max(numer,0)/(5*mesh*det*sqrt_down(plus*minus))
    flat=2*(sqrt_down(F(1,25)-w0*w0)+F(1,10**8)
            +F(1,5)/sqrt_down(1-(w1/F(9,5))**2))
    core=-F(12,5)*a/(b*b*(sqrt_down(w1*w1-(a/b)**2)+F(1,10**8)))
    time=flat+core+2*half_wall
    record=time+F(44,7)/F(9,10)+1   # pi < 22/7; one R/c ancillary time.
    return {"omega_interval":[float(w0),float(w1)],"cells_per_wall":mesh,
            "exit_time_upper_over_Rc":math.nextafter(float(time),math.inf),
            "ring_record_time_upper_over_Rc":math.nextafter(float(record),math.inf)}


def rk4(f,y,h):
    a=f(y)
    b=f(y+h*a/2)
    c=f(y+h*b/2)
    d=f(y+h*c)
    return y+h*(a+2*b+2*c+d)/6


def shot(omega,beta,tol=1e-12,metric=PUBLISHED,z0=0.):
    """Deterministic sampled off-plane test. beta=p_z/(-p_t), not a Gaussian wave."""
    f0=1-(omega/R0)**2
    A,B=metric
    if not (A>0 and B>0 and A/B<omega<.2 and beta*beta<f0 and 0<tol<1e-6):
        raise ValueError("invalid incoming null initial data")
    def rhs(y):
        r,z,pr,pz,_,_=y
        f,fr,fz,dt,dp,_=kinematics(r,z,omega,metric)
        return np.array([pr,pz,fr/2,fz/2,dt,dp])
    y=np.array([R0,z0,-math.sqrt(f0-beta*beta),beta,0.,0.])
    s,h,max_err,deepest,min_energy=0.,.01,0.,R0,math.inf
    for _ in range(15000):
        move=max(abs(y[2]),abs(y[3]),.001)
        h=min(h,20.,.04/move,.15*y[0]/move)
        full=rk4(rhs,y,h)
        step=rk4(rhs,rk4(rhs,y,h/2),h/2)
        error=(step-full)/15
        local=float(np.max(np.abs(error)/(tol*(1+np.abs(step)))))
        ratio=2 if local<1e-14 else min(2,max(.15,.85*local**(-.2)))
        if local>1:
            h*=ratio
            continue
        new=step+error
        if new[0]>=R0 and new[2]>0:
            lo,hi=0.,h
            for _ in range(38):
                dt=(lo+hi)/2
                end=rk4(rhs,rk4(rhs,y,dt/2),dt/2)
                if end[0]>=R0:
                    hi=dt
                else:
                    lo=dt
            f,*_,e0=kinematics(end[0],end[1],omega,metric)
            max_err=max(max_err,abs(end[2]**2+end[3]**2-f))
            return {"t":float(end[4]),"phi":math.remainder(end[5],math.tau),"z":float(end[1]),
                    "min_r":float(deepest),"null_constraint_abs_max":float(max_err),
                    "min_future_tetrad_energy":float(min(min_energy,e0)),"outgoing_pr":float(end[2])}
        y=new
        f,*_,e0=kinematics(y[0],y[1],omega,metric)
        max_err=max(max_err,abs(y[2]**2+y[3]**2-f))
        deepest=min(deepest,y[0])
        min_energy=min(min_energy,e0)
        s+=h
        if s>3500:
            break
        h*=ratio
    raise ArithmeticError("no regular outward section hit within affine limit")


def collector(ray,phi0=-.5638311233,half_angle=.03,half_height=.015,source_azimuth_radius=0.):
    """Model: static cylindrical patch, positive read/forward latencies included."""
    if abs(math.remainder(ray["phi"]-phi0,math.tau))+source_azimuth_radius>half_angle or abs(ray["z"])>half_height:
        return {"state":"MISSED_PATCH"}
    # Arc+vertical to patch center and center-to-clock chord are both exterior.
    chord=2*R0*math.sin(abs(phi0)/2)
    min_r=R0*math.cos(phi0/2)
    assert min_r>1.8
    return {"state":"KINEMATIC_PATCH_HIT",
            "t_record_over_Rc":ray["t"]+(R0*half_angle+half_height+chord)/.9+1.,
            "min_r_on_center_relay_chord":min_r}


def scalar_mode_bracket(metric):
    """Hardy/core trial bounds on first possible positive scalar growth rate."""
    a,b=metric
    if min(a,b)<=0:
        raise ValueError("need nondegenerate positive Fermi parameters")
    w_min=a*b/(1.8+a*b)
    d_min=.2*a*b/(.2+a*b)
    w_negative_max=a*a/(.2*d_min)
    return {"hardy_lower_kappa_R":math.sqrt(w_min/(4*1.8**2*w_negative_max)),
            "core_trial_upper_kappa_R":b*math.sqrt(6)/.6,
            "trial_rayleigh_R_squared_at_one_pct_above_upper":6/.6**2*(1-1.01**2)}


def run():
    t,phi,s=plane(OMEGA)
    rays=[]
    for dw,beta in itertools.product((-1e-10,0.,1e-10),(-3e-9,0.,3e-9)):
        r=shot(OMEGA+dw,beta,1e-13)
        rays.append({"omega":OMEGA+dw,"p_z_over_minus_pt":beta,**r,**collector(r)})
    wide=[]
    for dw,beta,z0 in itertools.product((-.00005,0.,.00005),(-.01,0.,.01),(-.005,0.,.005)):
        r=shot(.185+dw,beta,1e-12,WIDE,z0)
        wide.append({"omega":.185+dw,"p_z_over_minus_pt":beta,"source_z_over_R":z0,
                     **r,**collector(r,.453,.228,.035,.02)})
    wt,wp,_=plane(.185,metric=WIDE)
    return {"ori_matching":ori_run(),
            "fermi_scope":"fixed negative-density exact metric; rays/ideal patch, no field readout",
            "planar_center":{"omega":OMEGA,"exit_t_over_Rc":t,"exit_azimuth_wrapped":math.remainder(phi,math.tau),
                             "affine_length_over_R":s,"stationary_exterior_frequency_ratio":1.},
            "guaranteed_planar_ring_example":{"omega_interval":[.0090005,.0090018],
                                            "latest_ideal_record_over_Rc":all_azimuths_bound(.0090018)},
            "sampled_offplane_shots":rays,
            "variant_metric_params_a_b":WIDE,
            "variant_plane":{"t":wt,"phi":math.remainder(wp,math.tau)},
            "variant_certified_planar_interval":variant_planar_bound(),
            "variant_sampled_offplane_shots":wide,
            "axisymmetric_scalar_mode_bounds":{"published":scalar_mode_bracket(PUBLISHED),
                                              "wide":scalar_mode_bracket(WIDE)},
            "refinement_center":[{"tolerance":e,**shot(OMEGA,0.,e)} for e in (1e-11,1e-12,1e-13)],
            "offplane_late_control":shot(OMEGA,1e-6,1e-13)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(data,encoding="utf-8",newline="\n")
    print(data,end="")

