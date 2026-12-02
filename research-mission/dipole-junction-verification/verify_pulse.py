"""Retarded free-cut dipole benchmark and exact-cut mismatch controls."""
import argparse
import json
import math as M
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh_tridiagonal

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from dipole_junction import cut_coefficients,cut_pair,normal_load,robin_transfer
from recoil_drive import required_luminosity,dust

DURATION=6.
AMP=2.e-16


def shape(t):
    if not 0<t<DURATION:return 0.,0.
    s,c=M.sin(M.pi*t/DURATION),M.cos(M.pi*t/DURATION)
    return s**4*(5*c*c-s*s),M.pi/DURATION*(20*s**3*c**3-16*s**5*c)


def finite_pulse(rho,gamma,n):
    """Mass-lumped weak form with actual Robin terms at both endpoints."""
    X=M.atan(rho); eta=M.hypot(1,rho); dx=2*X/n
    x=np.linspace(-X,X,n+1); w=np.full(n+1,dx); w[[0,-1]]*=.5
    V=6/np.cos(x)**2
    dual_edges=np.r_[x[0],(x[:-1]+x[1:])*.5,x[-1]]
    d=6*np.diff(np.tan(dual_edges))+2/dx
    d[[0,-1]]-=1/dx+eta*gamma
    off=np.full(n,-1/dx)
    emin=float(eigh_tridiagonal(d/w,off/np.sqrt(w[1:]*w[:-1]),select='i',select_range=(0,0),eigvals_only=True)[0])
    if emin<=0:raise ArithmeticError('discrete Robin operator is not positive')
    def K(u):
        ans=d*u
        ans[:-1]-=u[1:]/dx
        ans[1:]-=u[:-1]/dx
        return ans
    dt=.45*dx; end=20
    if dt**2*(4/dx**2+max(V))>=4:raise ArithmeticError('unsafe step')
    prev=np.zeros_like(x);u=prev.copy(); work=0.
    maxabs=[0.,0.]; before_peak=0.; energy_max=0.; balance=0.; t_peak=0.
    svalues=(1.,1.5)
    hats=np.zeros((len(svalues),2)); ep=np.ones(len(svalues)); mult=np.exp(-dt*np.array(svalues))
    samples=[]
    for k in range(1,int(end/dt)):
        t=k*dt;F=eta*shape(t)[0]
        ku=K(u); rhs=-ku.copy();rhs[0]+=F
        nxt=2*u-prev+dt*dt*rhs/w
        v=(nxt-u)/dt
        E=(np.sum(w*v*v)+np.dot(nxt,ku))*.5
        work+=F*(nxt[0]-prev[0])*.5
        energy_max=max(energy_max,E);balance=max(balance,abs(E-work))
        ep*=mult
        hats+=ep[:,None]*u[[0,-1]][None,:]*dt
        if abs(u[-1])>maxabs[1]:t_peak=t
        maxabs=[max(a,abs(float(b))) for a,b in zip(maxabs,u[[0,-1]])]
        if t<.8*(2*X):before_peak=max(before_peak,abs(float(u[-1])))
        if k%max(1,round(.04/dt))==0:
            samples.append([float(t),float(u[0]),float(u[-1])])
        prev,u=u,nxt
    assert energy_max>0 and maxabs[1]>0 and balance/energy_max<1e-6
    checks=[]
    for s,y in zip(svalues,hats):
        f=quad(lambda t:M.exp(-s*t)*shape(t)[0],0,DURATION,epsabs=1e-13)[0]
        exact=np.array(robin_transfer(rho,s,gamma))*f
        checks.append(dict(s=s,exact=exact.tolist(),measured=y.tolist(),
                           relative_errors=abs(y/exact-1).tolist()))
    return dict(interval_cells=n,positive_first_eigenvalue=emin,time_step=dt,peaks=maxabs,
                numerical_far_peak_before_80pct_front=before_peak,
                far_peak_T=t_peak,
                relative_energy_work_error=balance/energy_max,
                laplace=checks,samples=samples)


def run():
    a=1.; r=1.0063; d=10000.; ell=8*d/M.pi
    m=1-.25/ell**2; mstar=1-.5/ell**2
    f,gamma,p=cut_coefficients(r,m,a,a)
    rho=M.sqrt((ell*f/a)**2-1)
    L=2*M.atan(rho)
    rows=[]
    for k in (0.,.2,1.,4.):
        diag,off=normal_load(rho,k)
        l,b=robin_transfer(rho,k,gamma)
        rows.append(dict(s=k,dtn_diagonal=diag,dtn_cross=off,
                         free_cut_left=l,free_cut_right=b,ratio=b/l))
    assert rows[0]['dtn_diagonal']-abs(rows[0]['dtn_cross'])>gamma
    grid=[finite_pulse(rho,gamma,n) for n in (1600,3200,6400,12800)]
    gb,gc=grid[-2:]
    assert max(q for q in gc['laplace'][-1]['relative_errors'])<.015
    assert max(gc['laplace'][-1]['relative_errors'])<max(gb['laplace'][-1]['relative_errors'])
    assert abs(gc['peaks'][1]/gb['peaks'][1]-1)<.15
    assert gc['numerical_far_peak_before_80pct_front']/gc['peaks'][1]<1e-7

    margin=1.000001
    def rhs(t,y):
        q=m*M.exp(-y[0]); a0,da=shape(t)
        luminosity,_=required_luminosity(a,q,AMP*a0,AMP*da/ell)
        return [ell*margin*luminosity/q]
    ode=solve_ivp(rhs,(0,DURATION),[0.],rtol=5e-10,atol=1e-22,max_step=1/128,dense_output=True)
    assert ode.success
    mf=m*M.exp(-float(ode.y[0,-1])); assert mf>mstar
    largest_flux=0.
    for T in np.linspace(0,DURATION,257):
        mass=m*M.exp(-float(ode.sol(T)[0])); a0,da=shape(T)
        A=AMP*a0; jerk=AMP*da/ell; luminosity,zw=required_luminosity(a,mass,A,jerk)
        assert dust(a,mass,A,jerk,margin*luminosity,zw)>=-1e-28
        for z in (-1.,0.,1.,zw):
            D=f*f-2*(mass-m)/r-2*A*z*(r+2*a*a/r)
            largest_flux=max(largest_flux,dust(a,mass,A,jerk,margin*luminosity,z)/(4*M.pi*r*r*D))
    rigid=cut_pair(r,m,a,a,AMP,0.)
    adapted=cut_pair(r,m,a,a,AMP,-AMP*r*r)
    a_load=adapted[1]/adapted[0]
    assert a_load>max(row['dtn_diagonal'] for row in rows)*100
    return dict(model='Leading product electrovac dipole operator; compatible with neutral through-dust l=1 but not a complete matter/Israel join. Free cut obeys only magnetic scalar, dual pullback and angular normal-trace relations.',
                a=a,r_cut=r,ell=ell,rho=rho,proper_lapse_at_cut=f,front_lower_T=L,front_lower_in_d=ell*L/d,
                signed_acceleration_peak=AMP,free_cut_gamma=gamma,force_coefficient=p,
                recoil_mass_initial=m,recoil_mass_floor=mstar,recoil_mass_final=mf,
                relative_lapse_squared_drift=2*(m-mf)/(r*f*f),
                sampled_max_abs_material_T_NU=largest_flux,
                rigid_target_pair=rigid,adapted_target_pair=adapted,
                adapted_outward_load=a_load,laplace_rows=rows,
                grid=[{k:v for k,v in g.items() if k!='samples'} for g in grid],
                forced_response_time_series=gc['samples'],
                physical_scale_for_trace=-p*AMP,
                scope='Traces at the second cut are not an actual time-of-flight detector, external scattering, or an earlier same-station bit.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    a.output.write_bytes((json.dumps(run(),indent=2,allow_nan=False)+'\n').encode())
    print('Derived Robin pulse, positive stiffness, work balance and matching discriminators checked.',flush=True)
