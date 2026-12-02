"""Decision sweep of physical-meridian modes in the leading flat exterior and frozen ports."""
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'chronos/chronos_next_drive'))
from magnetic_return import passive_length_floor, prepare, solve
from mmp_massive_return import dipole_arc


def z(row):return complex(*row["amplitude"])


def scan(q,m,n,nx,b,R,s,far,energies):
    p=prepare(q,m,n,nx,b,R,s,far)
    rows=[solve(p,E) for E in energies]
    for row in rows:
        E=complex(*row['E'])
        if E.real==0 and E.imag>0:
            assert abs(z(row).imag)<5e-10 and 0<z(row).real<=math.exp(-E.imag*p['min_gap'])+1e-10
    print('sector',q,m,'grid',p['n'],p['nx'],'b',b,'R',R,
          [round(r['returned'],7) for r in rows],flush=True)
    return dict(q=q,m=m,n=n,nx=nx,b=b,r_cap=R,cap_strength=s,far=far,actual_grid=[p['n'],p['nx']],rows=rows)


def force_trial(q,m,T,refine):
    # Euclidean return through the two-dimensional operator, only the chiral seam is closed.
    p=prepare(q,m,64+32*refine,256+128*refine,4.,7.+3*refine,5.,8+4*refine if m<4 else 0)
    D=p['min_gap'];x,w=np.polynomial.legendre.leggauss(12+4*refine);U=24.
    u=U*(1+x)/2;k=u/(T+D)
    v=np.array([z(solve(p,1j*v)).real for v in k])
    assert np.all((v>0)&(v<np.exp(-k*D)+1e-10))
    a=v*np.exp(-k*T)
    ratio=float(12/math.pi**2*U/2*np.sum(w*u*a/(1+a)))
    print('force',q,m,T,refine,ratio,flush=True)
    ideal_arc=dipole_arc(2*m/q,1.,p['h_lead'])
    return dict(q=q,m=m,T_over_d=T,n=p['n'],nx=p['nx'],d_over_port_radius=math.exp(p['b']),
                reference_arc=ideal_arc,unit_chiral_gain_force_ratio=ratio,
                ideal_arc_force_ratio=((T+D)/(T+ideal_arc))**2,
                normalized_max_tail=12/math.pi**2*(U+1)*math.exp(-U),
                k=k.tolist(),transmission=v.tolist())


def run():
    p=prepare(12,5.5,32,80,3.,5.,4.,5)
    controls=[]
    for E in (.25,.9,.33j,.8j):
        t=z(solve(p,E,uniform=True))
        a=1j*E*p['h_lead']*p['dx'][:,0]/2
        err=abs(t-np.prod((1+a)/(1-a)))
        assert err<3e-13
        exact=np.exp(2j*p['b']*E*p['h_lead'])
        controls.append(dict(E=[complex(E).real,complex(E).imag],cayley_residual=err,continuum_error=abs(t-exact)))
    grid=[]
    for m in (8.5,14.5):
        for n,nx,b in ((48,192,4.),(96,384,4.),(128,640,4.),(92,480,3.),(112,640,5.)):
            grid.append(scan(16,m,n,nx,b,7.,4.,0,[0.,.15,.35,.7,1.,.12j,.35j]))
    for q,m in ((64,32.5),(128,64.5)):
        grid.append(scan(q,m,144,528,4.,8.,4.,0,[0.,.35,.7,1.,.12j,.35j]))
    for R,n,nx,s,far in ((6.,64,288,5.,10),(8.,80,352,5.,14),(12.,96,416,5.,18),(12.,96,416,8.,18)):
        grid.append(scan(16,3.5,n,nx,4.,R,s,far,[.15,.35,.7,1.,.12j,.35j]))
    for m,Rlist in ((.5,(18.,28.)),(1.5,(8.,18.))):
        for j,R in enumerate(Rlist):
            grid.append(scan(16,m,64+16*j,288+64*j,4.,R,5.,10+4*j,[.15,.35,.12j,.35j]))
    core=grid[:3]
    assert max(abs(v['returned']-1) for r in core for v in r['rows'][:5])<2e-8
    assert max(abs(z(a)-z(b)) for a,b in zip(core[-2]['rows'],core[-1]['rows']))<2e-4
    timings=[]
    for m in (3.5,8.5,14.5):
        p=prepare(16,m,96,432,4.,10.,5.,14 if m<4 else 0)
        d=.002
        ea=solve(p,d);eb=solve(p,-d);es=solve(p,1j*d);e0=solve(p,0.)
        assert abs(z(eb)-np.conj(z(ea)))<3e-11
        ta=np.angle(z(ea)/z(eb))/(2*d)
        ts=-math.log((z(es)/z(e0)).real)/d
        assert abs(ta-ts)<.05*abs(ta)
        timings.append(dict(q=16,m=m,real_phase_delay=ta,euclidean_delay=ts,zero_energy_return=e0,
                            point_completed_delay=ta+2*p['h_lead'],dipole_arc=dipole_arc(2*m/16,1.,p['h_lead'])))
    forces=[force_trial(16,m,8.,f) for m in (3.5,8.5,14.5) for f in (0,1)]
    for a,b in zip(forces[::2],forces[1::2]):
        assert abs(a['unit_chiral_gain_force_ratio']-b['unit_chiral_gain_force_ratio'])<.01
    floors=[dict(d0_over_D=x,minimum_stationary_T_over_D=passive_length_floor(x)) for x in (0.,.01,.1,1.,10.)]
    best=max(abs(v['flux_error']) for r in grid for v in r['rows'])
    assert best<1e-10
    return dict(model='Massless charged Weyl pair; static flat opposite point-monopole Maxwell exterior, d=1. Local frozen chiral ports (not RN matched), symmetric absorbing layer to approximate exterior. No true-loop holonomy fixed.',
        definitions='Real returned=unit source to receiving LLL flux in the leading finite-domain model; far absorption is numerical, not for unconverged fringe. Force ratios conditional on AP closure of these chiral modes alone.',
        controls=controls,grid=grid,timings=timings,conditional_force_trials=forces,passive_floor=floors,max_discrete_flux_error=best,
        caveat='No exact 3D radiation bound for the real edge branches, no physical seam phase, no fully self-consistent Casimir pressure profile on a driven mouth.')


if __name__=='__main__':
    data=run()
    (HERE/'exterior-results.json').write_bytes((json.dumps(data,indent=2,allow_nan=False)+'\n').encode())
