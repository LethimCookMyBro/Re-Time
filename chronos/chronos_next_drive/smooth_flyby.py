"""A smooth one-exterior flyby handle, its first loop and its required stress."""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ori_ltb import quadrature
from shell_front import bisect
from fgm_precursor_gate import rk4


def rotate2(v):
    return np.array([-v[1],v[0]])


def bump(x):
    x=np.asarray(x)
    y=1-x*x
    return np.where(y>0,np.exp(-1/np.maximum(y,1e-100)),0.)


@dataclass(frozen=True)
class Flyby:
    radius: float=1.
    half_length: float=.5
    taper: float=.35
    beta: float=.6
    separation: float=5.
    phase: float=15.

    def __post_init__(self):
        R,H,d,b,D=self.radius,self.half_length,self.taper,self.separation,self.phase
        if not (0<d<H<R and 0<self.beta<1 and b>2*R and
                D>2*(R+H)*self.coth and all(map(math.isfinite,(R,H,d,b,D)))):
            raise ValueError("outside the nonintersecting, one-direction flyby family")

    @property
    def gamma(self):
        return 1/math.sqrt((1-self.beta)*(1+self.beta))

    @property
    def coth(self):
        return (self.gamma+1)/(self.gamma*self.beta)

    @property
    def q(self):
        return self.gamma*self.beta

    def throat(self,l,order=48):
        """r, r', r'' with a C-infinity transition and open exactly-flat collars."""
        nodes,weights=quadrature(order)
        d,H=self.taper,self.half_length
        norm=d*float(weights@bump(nodes))
        z=np.abs(np.asarray(l))
        w=np.minimum(z,d)
        t=nodes*w[...,None]
        weight=bump(t/d)*(w[...,None]*weights)/norm
        r0=self.radius-H+d*d*float(weights@(nodes*bump(nodes)))/norm
        r=r0+np.sum(weight*(z[...,None]-t),axis=-1)
        rp=np.sign(l)*np.sum(weight,axis=-1)
        rpp=bump(z/d)/norm
        r=np.where(z>=d,self.radius-H+z,r)
        rp=np.where(z>=d,np.sign(l),rp)
        return r,rp,rpp

    def enclosure(self,T,forward=True):
        """Future causal pair of equal adjusted labels requires this center vector causal."""
        R,H,D=self.radius,self.half_length,self.phase
        if forward:
            e=R-H
            return np.array([(self.gamma-1)*T+(self.gamma+1)*e,
                             self.q*(T+e)-D,self.separation])
        e=R+H
        return np.array([-(self.gamma-1)*T+(self.gamma+1)*e,
                          -self.q*(T-e)+D,-self.separation])

    def threshold(self):
        g=self.gamma
        D,b,R,H=self.phase,self.separation,self.radius,self.half_length
        sc=D*self.coth/2
        rad=(D/2+(R-H)*self.coth)**2-b*b/(2*(g-1))
        if rad<0:
            return None
        T=sc-math.sqrt(rad)
        C=self.enclosure(T)
        n=C[1:]/C[0]
        kB=np.array([g*(n[0]-self.beta),n[1]])
        gain=g*(1-self.beta*n[0])
        m=-kB/gain
        # Fixed orientation reversing sphere isometry; z is unchanged.
        O=np.column_stack((n,rotate2(n)))@np.diag([1.,-1.])@np.column_stack((m,rotate2(m))).T
        L=(b/2-R*n[1])/n[1]
        station=(R+L)*n
        sA,sB=T+H,T-H
        A=R*n
        B=np.array([-D+self.q*sB+g*R*m[0],b+R*m[1]])
        tB=g*sB+self.q*R*m[0]
        chord=float(np.linalg.norm(B-A))
        nominal=sA+L
        assert C[0]>0 and R<station[1]<b-R and chord>L
        assert np.linalg.norm(O@m-n)<1e-12
        assert abs(tB-sA-chord)<1e-10
        return dict(T=T,upper_enclosure_T=sc+math.sqrt(rad),sA=sA,sB=sB,station=station,
                    normal=n,mB=m,O=O,chronal_time=nominal,
                    doppler=gain,radical=rad,chord=chord,station_to_A=L,boundary_B=B,
                    alpha=math.atan2(n[0],n[1]))

    def propagate(self,write,alpha,critical,order=48):
        """One free transmitted null ray. First B intersection; no mirror or relay."""
        R,H,b,D,g=self.radius,self.half_length,self.separation,self.phase,self.gamma
        x,y=critical["station"]
        c,s=math.cos(alpha),math.sin(alpha)
        p=np.array([g*(x+D-self.beta*write),y-b])
        w=np.array([g*(s-self.beta),c])
        E=g*(1-self.beta*s)
        dot=float(p@w)
        disc=dot*dot-E*E*(float(p@p)-R*R)
        if c<=0 or dot>=0 or disc<=0:
            raise ValueError("ray misses transverse B entry")
        # This form avoids subtracting nearly equal positive roots.
        time=(float(p@p)-R*R)/(-dot+math.sqrt(disc))
        m=(p+time*w)/R
        if time<=0 or float(m@w)>=0:
            raise ValueError("nonfuture or outward B hit")
        sb=g*(write-self.beta*(x+D))+E*time
        O=critical["O"]
        u,v=O@m,O@(w/E)
        j=R*float(rotate2(u)@v)
        if abs(j)>=float(self.throat(0.)[0]):
            raise ValueError("angular barrier before A")
        nodes,weights=quadrature(order)
        # Use exact interface between curved core and flat collars as quadrature split.
        path=[]
        for a,c1 in ((0.,self.taper),(self.taper,H)):
            r=self.throat(a+(c1-a)*nodes,order)[0]
            d=2*(c1-a)*weights/np.sqrt(1-(j/r)**2)
            path.append((float(np.sum(d)),float(d@(j/r**2))))
        travel=sum(k[0] for k in path)
        angle=sum(k[1] for k in path)
        n=math.cos(angle)*u+math.sin(angle)*rotate2(u)
        out=math.sqrt(1-(j/R)**2)*n+j/R*rotate2(n)
        if out[1]<=0 or standoff(y,n,R)<=0:
            raise ValueError("ray does not exit toward station line")
        ext=standoff(y,n,R)/out[1]
        return dict(receive=sb+travel+ext,miss_x=float(R*n[0]+ext*out[0]-x),j=j,
                    entry_label=sb,exit_label=sb+travel,flight_B=time,bridge=travel,flight_A=ext,
                    doppler=E,alpha=alpha)

    def aim(self,write,q,order=48):
        center=q["alpha"]
        lo,hi=center-.08,center+.08
        ray=lambda a:self.propagate(write,a,q,order)
        a=bisect(lambda a:ray(a)["miss_x"],lo,hi)
        r=ray(a)
        return dict(r,write=write,advance=write-r["receive"])

    def source(self,order=64):
        """Exact Einstein stress in the bridge; 8πG normalization indicated explicitly."""
        R,H,d=self.radius,self.half_length,self.taper
        x,w=quadrature(order)
        l=d*x
        r,p,pp=self.throat(l,order)
        r0,_,pp0=map(float,self.throat(0.,order))
        # 4πG times radial averaged Tkk, k=(1,1,0,0) in the bridge.
        direct=-2*d*float(w@(pp/r))
        integral2=2*d*float(w@((p/r)**2))+2*(1/(R-H+d)-1/R)
        rho=(1-p*p-2*r*pp)
        trans=d*float(w@(1-p*p-r*pp))
        rho0=(1-2*r0*pp0)/r0**2
        return dict(r0=r0,scaled_rho_center_8piG=rho0,
                    scaled_radial_anec_4piG=direct,anec_by_parts=-2/R-integral2,
                    net_proper_energy_times_G=d*float(w@rho),
                    negative_proper_energy_times_G= -d*float(w@np.minimum(rho,0.)),
                    transverse_nec_volume_times_G=trans,
                    transverse_nec_boundary_rule=self.half_length-R,
                    minimum_average_lapse_if_transverse_nec=R/H,
                    thin_sigma_times_G=-1/(2*math.pi*R),
                    radial_instability_eta_zero=1/R)

    def monodromy(self,q,steps=800):
        """One out-of-plane screen transfer at the periodic radial null orbit."""
        R,H,d=self.radius,self.half_length,self.taper
        x,w=quadrature(64)
        I=2*d*float(w@(1/self.throat(d*x)[0]**2))+2*(1/(R-H+d)-1/R)
        bridge=np.array([[1+R*I,R*R*I],[2/R+I,1+R*I]])
        flat=np.array([[1.,q["chord"]],[0.,1/q["doppler"]]])
        transfer=bridge@flat
        def jacobi(l,z):
            r,_,rpp=self.throat(l)
            return np.array([z[1],(rpp/r)*z[0]])
        y=np.eye(2)
        dt=2*H/steps
        for i in range(steps):
            y=rk4(jacobi,-H+i*dt,y,dt)
        return dict(bridge=bridge.tolist(),one_lap=transfer.tolist(),
                    eigenvalues=np.linalg.eigvals(transfer).tolist(),
                    rk4_max_error=float(np.max(abs(bridge-y))),
                    energy_gain=q["doppler"])


def standoff(y,n,R):
    return y-R*n[1]


def run():
    f=Flyby()
    q=f.threshold()
    t=q["chronal_time"]
    rows=[f.aim(t+d,q) for d in (-.04,-.02,0.,.02,.04,.08,.12)]
    dr=(f.aim(t+1e-4,q)["receive"]-f.aim(t-1e-4,q)["receive"])/2e-4
    check=f.aim(t+.08,q,order=80)
    mat=f.source()
    mono=f.monodromy(q)
    ratio=rows[-1]["advance"]/f.radius
    c,G=299792458.,6.67430e-11
    R_si=13*c/ratio
    scale13=dict(outer_mouth_radius_m=R_si,
                 magnitude_proper_mass_equivalent_kg=abs(mat["net_proper_energy_times_G"])*c*c*R_si/G,
                 scope="scaling of this selected ray, not an optimized cost or ADM mass")
    assert abs(mat["scaled_radial_anec_4piG"]-mat["anec_by_parts"])<1e-9
    assert abs(mat["transverse_nec_volume_times_G"]-mat["transverse_nec_boundary_rule"])<1e-9
    print(f"exact closed-null T={q['T']:.12g}; station t={t:.12g}; per-lap energy factor={q['doppler']:.12g}",flush=True)
    for x in rows:
        print(f"write={x['write']:.12g} receive={x['receive']:.12g}; advance={x['advance']:+.9g}; "
              f"miss_x={x['miss_x']:+.3g}",flush=True)
    print(f"d(receive)/d(write)={dr:.10g}, inverse Doppler={1/q['doppler']:.10g}; "
          f"quad delta={check['receive']-rows[-2]['receive']:+.3g}",flush=True)
    print(f"4pi G radial ANEC={mat['scaled_radial_anec_4piG']:.10g}; "
          f"G times net proper energy={mat['net_proper_energy_times_G']:.10g}; "
          f"G times transverse NEC volume={mat['transverse_nec_volume_times_G']:.9g}",flush=True)
    print(f"screen factors={mono['eigenvalues']}; RK4 error={mono['rk4_max_error']:.3g}; "
          f"13 s scaled radius={R_si:.8g} m",flush=True)
    return dict(scope="exact smooth Einstein geometry with required exotic stress, no matter action or bit dynamics",
                parameters=f.__dict__,threshold={k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in q.items()},
                rays=rows,derivative=dr,high_order_receive=check["receive"],source=mat,
                monodromy=mono,fixed_ray_scale_13_s=scale13)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n","utf-8")
