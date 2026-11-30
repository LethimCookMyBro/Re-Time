"""Exact classical dihole optics and conditional FGM first-order signal budget."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np

from fermion_forcing import quadrature


@dataclass(frozen=True)
class Dihole:
    m: float
    a: float
    b: float
    alpha: float

    def __post_init__(self):
        if not (0<self.b<=self.m<self.a and 0<self.alpha<=1):
            raise ValueError("nonextremal rods and nonnegative central string deficit required")

    @property
    def gamma_den(self):
        return self.alpha*8*self.b**2*(self.a**2-self.m**2)**2

    @property
    def alpha_out(self):
        return self.gamma_den/(8*self.a**2*self.b**2*(self.a**2-self.b**2))

    @property
    def surface_gravity(self):
        a,b,m=self.a,self.b,self.m
        return self.alpha*b*(a-m)**2/(a*(a-b)*(m+b)**2)

    def field(self,rho,z):
        f,n,_=self.potentials(rho,z)
        return f,n

    def potentials(self,rho,z):
        """Emparan–Teo static single exterior; positive-string normalization."""
        m,a,b=self.m,self.a,self.b
        Rp,Rm=np.hypot(rho,z+a+b),np.hypot(rho,z-a-b)
        rp,rm=np.hypot(rho,z+a-b),np.hypot(rho,z-a+b)
        D=a*a-b*b
        kq=math.sqrt((a*a-m*m)*(m*m-b*b))
        ab=a*b
        Rsum,rsum=Rp+Rm,rp+rm
        Rdiff,rdiff=Rp-Rm,rp-rm
        prod=m**4+ab**2
        A=(-Rdiff*rdiff*((a*a+b*b)*prod-4*m*m*ab**2)
           -2*D*(Rp*Rm+rp*rm)*(m**4-ab**2)+D*Rsum*rsum*prod)
        B=4*m*D*ab*((Rsum+rsum)*ab-(Rsum-rsum)*m*m)
        C=4*kq*ab*((Rdiff+rdiff)*(a*a-m*m)*b-(Rdiff-rdiff)*(b*b-m*m)*a)
        numerator=(A+B)*(A-B)+C*C
        if np.any(numerator<=0):
            raise ValueError("optical evaluation outside the regular static domain")
        f=numerator/(A+B)**2
        n=np.sqrt(numerator/(Rp*Rm*rp*rm))/self.gamma_den/f
        return f,n,-C/(A+B)

    def axis_f(self,z):
        a,b,m=self.a,self.b,self.m
        A=(a*a-b*b)*(a+m)/(a-m)
        return (((a+b)**2-z*z)*((a-b)**2-z*z))/(A-z*z)**2

    def axis_time(self,left,right):
        a,b,m=self.a,self.b,self.m
        p,q=a+b,a-b
        if not -q<left<=right<q:
            raise ValueError("axis interval must be between, not on, the horizons")
        A=(a*a-b*b)*(a+m)/(a-m)
        nearest=(A-q*q)**2/(p*p-q*q)
        farther=-(A-p*p)**2/(p*p-q*q)
        return (right-left+nearest/q*(math.atanh(right/q)-math.atanh(left/q))
                +farther/p*(math.atanh(right/p)-math.atanh(left/p)))/self.alpha

    def bow_time(self,z0,rho0,height,n=32):
        """Admissible same-azimuth trial path, no global optimality assertion."""
        if not (0<z0<self.a-self.b and rho0>=0 and height>=0):
            raise ValueError("require a gap-crossing exterior trial path")
        if not (rho0 or height):
            return self.axis_time(-z0,z0)
        nodes,w=quadrature(n)
        edges=np.linspace(0,z0,17)
        widths=np.diff(edges)/2
        z=(edges[:-1]+widths)[:,None]+widths[:,None]*nodes
        phase=math.pi*z/(2*z0)
        rho=rho0+height*np.cos(phase)
        derivative=-height*math.pi/(2*z0)*np.sin(phase)
        _,idx=self.field(rho,z)
        return float(2*np.sum(widths*((idx*np.hypot(1,derivative))@w)))


def tortoise(m,b,r):
    p,q=m+b,m-b
    if not 0<b<m or r<=p:
        raise ValueError("require a charged, nonextremal RN exterior")
    return r+(p*p*math.log((r-p)/p)-q*q*math.log((r-q)/q))/(2*b)


def angular_green(beta,theta):
    """Unit-sphere Green function of -Laplace+beta, finite away from the source."""
    if not (beta>0 and 0<theta<=math.pi):
        raise ValueError("finite-angle massive Green function required")
    if beta>.25:
        inv=1/(4*math.cosh(math.pi*math.sqrt(beta-.25)))
    else:
        # Rationalized 1/2-sqrt(1/4-beta) avoids subtracting near beta=0.
        inv=1/(4*math.sin(math.pi*beta/(.5+math.sqrt(.25-beta))))
    z=math.cos(theta/2)**2
    term=total=1.0
    for n in range(1,20001):
        term*=((n-1)*n+beta)*z/(n*n)
        total+=term
        if term/(1-z)<1e-15*total and n>=beta:
            return inv*total
    raise ValueError("angular series unresolved this close to the string")


def log_opening(m,b,xmid,theta,gc):
    """FGM round response with a proper-area delta for the 2D string source."""
    p,q=m+b,m-b
    k=b/p**2
    H=2*p*p*angular_green(2*k*p,theta)
    B=(math.pi*gc/16)*(q/p**3)*((p-q)/q)**(1-(q/p)**2)*(H/p**2)
    return math.log(2)+2*k*p-k*xmid+math.log(B)


def uniform_limit(beta,theta):
    return 4*math.pi*beta*angular_green(beta,theta)


def throat_cut_time(k,logw,sA,sB):
    return sA+sB-2*(logw-math.log(2))/k


def frozen_dwell(k,logw,rate,sA,sB,external,features):
    """Conditional minimum and dwell threshold if the opening is frozen while A's clock is slowed."""
    if not (k>0 and 0<rate<1 and external>0 and features>=0):
        raise ValueError("require positive exterior rate and a slower mouth A")
    z=1/(1+rate)
    v=(logw+math.log(z))/k
    u=-(logw+math.log1p(-z))/k
    margin=u+sB-(v-sA)/rate+external+features
    return {"z_over_w":z,"zero_dwell_margin":margin,
            "critical_dwell":margin*rate/(1-rate),
            "relative_stationary_HH_chiral_mismatch":1-rate**2}


def run():
    m,b,alpha=1,.6,.998
    p,q=m+b,m-b
    k=b/p**2
    gc=1e-8
    cut,theta=4,.4
    scales=[]
    for a in (30,100,300,1000):
        dh=Dihole(m,a,b,alpha)
        z=a-cut
        half=dh.axis_time(0,z)
        offset=tortoise(m,b,m+cut)
        x0=offset+half
        w=log_opening(m,b,x0,theta,gc)
        ht=throat_cut_time(k,w,offset,offset)
        scales.append({"weyl_center_separation":2*a,"axis_exterior":2*half,"axis_shapiro_excess_over_chord":2*half-2*z,
                       "matched_xmid":x0,"log_opening":w,"nominal_throat":ht,
                       "nominal_throat_over_weyl_center_separation":ht/(2*a)})
    dh=Dihole(m,100,b,alpha)
    clock_r=m+cut
    zz=dh.a-cut*math.cos(theta)
    rho=math.sqrt((clock_r-p)*(clock_r-q))*math.sin(theta)
    lapse=math.sqrt(float(dh.field(rho,zz)[0]))
    heights=(0.,.5,1.,2.,4.,8.,16.,32.)
    ext=[dh.bow_time(zz,rho,h) for h in heights]
    refine=[dh.bow_time(zz,rho,h,64) for h in heights]
    best=min(refine)
    xmid=scales[1]["matched_xmid"]
    match_scan=[tortoise(m,b,m+s)+dh.axis_time(0,dh.a-s) for s in (3,4,6,8)]
    logw=log_opening(m,b,xmid,theta,gc)
    offset=tortoise(m,b,clock_r)
    htime=throat_cut_time(k,logw,offset,offset)
    beta=2*k*p
    crit=uniform_limit(beta,theta)
    geom_mass_late=crit*gc*k/16
    geom_mass_early=geom_mass_late*math.exp(-k*xmid)
    f=1-2*m/10+(m*m-b*b)/100
    shell_rate=math.sqrt(1-2*.01/(10*f))
    B,decode=1.,.25
    return {
        "scope":"exact classical dihole trial-path times, plus conditional leading round RN FGM opening; no dynamical matching or measured time travel",
        "dimensionless_applicability":{"G_times_c_over_m2":gc,"G_N_mu":(1-alpha)/4,
                                       "mu_times_m2":(1-alpha)/(2*gc),"round_kappa":k,
                                       "kappa_center_separation_for_nominal_case":2*dh.a*k},
        "scales":scales,"central_and_outer_conic_factors":[dh.alpha,dh.alpha_out],
        "nominal":{"a":dh.a,"m":m,"b":b,"rn_cut_proxy":clock_r,"theta":theta,
                   "rho":rho,"z_abs":zz,"clock_lapse":lapse,
                   "exact_classical_killing_surface_gravity":dh.surface_gravity,
                   "bow_heights":heights,"trial_return_times":refine,
                   "max_32_64_node_time_difference":max(abs(x-y) for x,y in zip(ext,refine)),
                   "shortest_examined_return":best,"matched_midpoint_tortoise_values":match_scan,
                   "opening_w":math.exp(logw),"nominal_throat_time":htime,
                   "last_feature_budget":B,"decode_budget":decode,
                   "nominal_required_clock_advance":htime+best+B+decode,
                   "nominal_required_clock_advance_station_proper":lapse*(htime+best+B+decode)},
        "positive_uniform_affine_pulse":{"beta":beta,"critical_ratio_nominal_angle":crit,
                                        "angles":(.25,.4,math.pi/2,math.pi),
                                        "critical_total_affine_I_over_string_magnitude":[uniform_limit(beta,x) for x in (.25,.4,math.pi/2,math.pi)],
                                        "extra_throat_time_at_half_local_closure":2*math.log(2)/k,
                                        "narrow_killing_mass_to_close_early":geom_mass_early,
                                        "narrow_killing_mass_to_close_late":geom_mass_late,
                                        "critical_early_leak_fraction_of_shell_dm":geom_mass_early/.01},
        "frozen_physical_anchor_control":{"standalone_RN_static_shell_rate":shell_rate,"R":10,
                                          "delta_m":.01,
                                          **frozen_dwell(k,logw,shell_rate,tortoise(m,b,clock_r),
                                                         tortoise(m,b,clock_r),best,B+decode)},
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    out=p.parse_args().output
    report=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if out:
        out.write_text(report,encoding="utf-8",newline="\n")
    print(report,end="")
