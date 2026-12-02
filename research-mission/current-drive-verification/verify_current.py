"""Source conservation, finite-cut transfer, and a distinct supported clock control."""
import argparse
import json
import math as M
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from current_drive import arm, stress_weight, synchronized_control, terminal_trace, tortoise

MU, ETA = .001, .02
R1, R2 = 5., 8.
T_PULSE = 6.
X_FAR = 150.


def bump(r):
    if not R1<r<R2:
        return 0., 0.
    u=(r-R1)/(R2-R1)
    return 4*u*(1-u),4*(1-2*u)/(R2-R1)


NORM=MU/(4*M.pi*quad(lambda r:r*r*bump(r)[0]**2,R1,R2,epsabs=2e-14)[0])
def material(r, nu=None):
    b,db=bump(r)
    rho=NORM*b*b
    k=ETA*rho*b
    nu=1/(r*(r-1)) if nu is None else nu
    P=ETA*rho*r/2*(3*db+(2/r+nu)*b)
    return rho,k,P


def rest_support(inner_mass):
    """Exact spherical scaffold: tangential stress, zero radial pressure."""
    def mass(r):
        return inner_mass+4*M.pi*quad(lambda q:q*q*material(q)[0],R1,r,epsabs=5e-17)[0]
    def lapse_force(r):
        m=mass(r)
        H=1-2*m/r+1/r**2
        return H,(m-1/r)/(r*r*H)
    delta=quad(lambda r:4*M.pi*r*material(r)[0]/lapse_force(r)[0],R1,R2,epsabs=5e-17)[0]
    ceiling=inner_mass+MU
    Hmin=(1-1/R1)**2-2*max(0.,ceiling-1)/R1
    assert Hmin>0
    circ_bound=ceiling/(R1*Hmin)
    PTmax=ETA*(R2*6/(R2-R1)+1+circ_bound/2)
    assert circ_bound<1 and max(ETA,circ_bound/2+PTmax)<1
    ref=[0.,0.]
    for r in np.linspace(R1+.001,R2-.001,145):
        _,nu=lapse_force(r)
        rho,k,Pt=material(r,nu)
        ref[0]=max(ref[0],abs(k)/rho)
        ref[1]=max(ref[1],r*nu/2+abs(Pt)/rho)
    return dict(total_added_mass=mass(R2)-inner_mass, inner_lapse_multiplier=M.exp(-delta),
                certified_max_total_stress_per_rho=max(ETA,circ_bound/2+PTmax),
                sampled_max_radial_tangential_stress_per_rho=ref)


def source(r):
    _,k,p=material(r)
    return r*r*p-2*k/(6/r-4/r**2)


def static():
    k=lambda r:material(r)[1]
    m=quad(lambda r:stress_weight(r)*k(r),R1,R2,epsabs=1e-16)[0]
    direct=quad(lambda r:arm(r)[3]*source(r),R1,R2,epsabs=1e-16)[0]
    bare=quad(lambda r:arm(r)[3]*r*r*material(r)[2],R1,R2,epsabs=1e-16)[0]
    signed=quad(lambda r:(r-1)*material(r)[2],R1,R2,epsabs=1e-16)[0]
    assert abs(signed)<1e-15 and m>0 and abs(direct/m-1)<1e-12 and bare>m
    assert m<=MU*stress_weight(R1)/(4*M.pi*R1**2)
    rows=[]
    for off in (.4,.1,.05,.025,.0063,.003,.001,.0001):
        r=1+off
        f,_,u,_,du,_=arm(r)
        h=M.sqrt(f)*du
        v,crit=terminal_trace(r,0.,m)
        base,_=terminal_trace(r,h,m)
        assert abs(base/(-3*m*u)-1)<2e-12
        near,_=terminal_trace(r,crit+.01,m)
        rows.append(dict(radial_offset=off, neumann_physical_Z=-4*M.pi*v,
                         horizon_regular_physical_Z=-4*M.pi*base, near_zero_stiffness_gain=near/v,
                         critical_load=crit, passive_to_regular_gain=v/base,
                         normalized_passive_amplitude=-v/(m*off**2),
                         exterior_inward_front_t=tortoise(R1)-tortoise(r)))
    assert abs(rows[-1]['normalized_passive_amplitude']/5-1)<1e-3
    return dict(weighted_current_balance=signed,physical_moment=m,bare_current_only_moment=bare,
                support_correction_fraction=1-m/bare,rows=rows)


def waveform(t):
    return M.sin(M.pi*t/T_PULSE)**4 if 0<t<T_PULSE else 0.


def continuum_laplace(k,rout,rc):
    """Independent continuum RHS and vacuum DtN, exact reflecting far truncation."""
    def vacuum(r,y):
        f,V,*_=arm(r)
        return y[1]/f,(k*k+f*V)*y[0]/f
    ray=solve_ivp(vacuum,(rout,rc),(0.,-1.),rtol=3e-11,atol=5e-12,
                  max_step=.25,dense_output=True)
    assert ray.success
    mom=quad(lambda r:ray.sol(r)[0]*source(r),R1,R2,epsabs=1e-15,epsrel=1e-9)[0]
    pulse=quad(lambda t:M.exp(-k*t)*waveform(t),0,T_PULSE,epsabs=1e-13)[0]
    return mom*pulse/ray.y[1,-1]


def pulse(n,rout,exact,rc):
    """Cold finite pulse in tortoise coordinate; inward terminal Neumann, outer cut far."""
    xin=tortoise(rc)
    x=np.linspace(xin,X_FAR,n+1)
    dx=float(x[1]-x[0]); dt=.43*dx
    # Last value pinned to zero; the first reflected characteristic is after stop.
    r=np.array([rc]+[brentq(lambda r:tortoise(r)-p,rc,rout,xtol=5e-14) for p in x[1:-1]])
    w=np.full(n,dx);w[0]/=2
    u=np.zeros(n);prev=u.copy()
    data=np.array([arm(ri)[:2] for ri in r])
    V=data[:,0]*data[:,1]
    J=-w*data[:,0]*np.array([source(ri) for ri in r])
    diag=2/dx+w*V; diag[0]-=1/dx
    assert dt*dt*(4/dx**2+max(V))<4
    tin=tortoise(R1)-xin
    stop=tin+80.
    assert 2*X_FAR-tortoise(R2)-xin>stop
    peak=precursor=ebal=energy=work=drate=at_peak=0.
    ps=np.array([.2,.32]); hs=np.zeros(2); ep=np.ones(2)
    mul=np.exp(-dt*ps)
    rec=[]
    for step in range(1,int(stop/dt)):
        t=step*dt
        Ku=diag*u
        Ku[:-1]-=u[1:]/dx; Ku[1:]-=u[:-1]/dx
        phi=J*waveform(t)
        nxt=2*u-prev+dt*dt*(phi-Ku)/w
        v=(nxt-u)/dt
        E=(np.dot(w,v*v)+np.dot(nxt,Ku))/2
        work+=np.dot(phi,nxt-prev)/2
        energy=max(energy,E); ebal=max(ebal,abs(E-work))
        if abs(u[0])>peak:
            peak,at_peak=abs(float(u[0])),t
        drate=max(drate,abs(float(v[0])))
        if t<.8*tin:precursor=max(precursor,abs(float(u[0])))
        ep*=mul
        hs+=ep*dt*u[0]
        if step % max(1,round(.45/dt))==0:
            rec.append([float(t),float(-4*M.pi*u[0])])
        prev,u=u,nxt
    err=abs(hs/exact-1)
    assert peak>0 and energy>0 and ebal/energy<1e-10 and precursor/peak<1e-5
    return dict(cells=n,time_step=dt,peak_physical_Z=4*M.pi*peak,
                peak_t=at_peak, peak_station_proper_rate_Z=4*M.pi*drate/M.sqrt(data[0,0]),
                precursor_peak_relative=precursor/peak, energy_work_error=ebal/energy,
                laplace_relative_errors=err.tolist(), samples=rec)


def static_echo(moment):
    """Local Majumdar-Papapetrou regular dipole; clocks anchored to lapse levels."""
    lam=8*M.pi*moment  # Z=(3/2) λ u and inner solution has Z=12π moment u.
    near,far=.05,1.
    hs,hm=1+1/near,1+1/far
    def echo(l):
        def tip(h):
            return 2/((h-1)+M.sqrt((h-1)**2-4*l))
        return 2/hs*quad(lambda x:(1+1/x+l*x)**2,tip(hs),tip(hm),epsabs=5e-14)[0]
    before,north,south=map(echo,(0.,lam,-lam))
    predicted=2*lam*((1+far)**3-(1+near)**3)/hs
    assert 0<south<before<north and abs((north-south)/2/predicted-1)<1e-7
    return dict(lambda_amplitude=lam, background_isotropic_radii=[near,far], anchor_H=[hs,hm],
                undriven_echo=before, north_echo=north, south_echo=south,
                linear_signed_delay=predicted,
                scope='Local stationary electrovac calibration, matched to source only at order one. Not a switching experiment or a loop through both mouths.')


def run():
    # Distinct exact thin-shell synchronized comparator, not a perturbation
    # solution for the active dipole or the true common exterior.
    f_tip=.01
    shell=rest_support(1-f_tip/2)
    synced=synchronized_control(f_tip,M.sqrt(f_tip)*shell['inner_lapse_multiplier'],M.sqrt(f_tip),.01)
    assert synced['same_clock_echo_at_a']>0 and synced['surface_density']<0
    rout=brentq(lambda r:tortoise(r)-X_FAR,50,200)
    rows=[]
    for rc,grids in ((1.05,(3600,7200)),(1.0063,(6400,12800))):
        exact=np.array([continuum_laplace(s,rout,rc) for s in (.2,.32)])
        assert np.all(exact<0)
        coarse,fine=[pulse(n,rout,exact,rc) for n in grids]
        assert max(fine['laplace_relative_errors'])<.025
        assert max(fine['laplace_relative_errors'])<max(coarse['laplace_relative_errors'])
        assert abs(fine['peak_physical_Z']/coarse['peak_physical_Z']-1)<.025
        rows.append(dict(physical_radius_cut=rc,front_t=tortoise(R1)-tortoise(rc),
                         reflecting_outer_r=rout,laplace_s=[.2,.32],laplace_continuum_W=exact.tolist(),
                         grids=[{k:v for k,v in g.items() if k!='samples'} for g in (coarse,fine)],
                         fine_trace=fine['samples']))
    assert rows[1]['grids'][-1]['peak_physical_Z']>rows[0]['grids'][-1]['peak_physical_Z']/2
    dc=static()
    return dict(scale='G=c=|Q|=1; radii/time in charge units',
                actuator=dict(source_interval=[R1,R2],amplitude_fraction=ETA,pulse_duration=T_PULSE,
                              exact_static_scaffold_on_a_single_arm=rest_support(1.)),
                static=dc,retarded=rows,matched_local_static_echo=static_echo(dc['physical_moment']),
                separate_synchronized_BR_RN_control=synced,
                scope='RN exterior response with specified local mechanical stress, not a closed constitutive actuator or two-cut perturbative join. Separate supported two-ended static reference has no common exterior shortcut.')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,required=True); args=cli.parse_args()
    ans=run()
    args.output.write_bytes((json.dumps(ans,indent=2,allow_nan=False)+'\n').encode())
    print('Balanced moment, positive preload, finite-cut retarded propagation and separate common-clock control verified.')
    print('Laplace errors at both cuts:',[row['grids'][-1]['laplace_relative_errors'] for row in ans['retarded']])
    print('Local signed delay:',ans['matched_local_static_echo']['linear_signed_delay'])
    print('Separate supported echo:',ans['separate_synchronized_BR_RN_control']['same_clock_echo_at_a'])
