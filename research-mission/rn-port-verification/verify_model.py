"""Reproduce the leading Weyl port comparison and the two-cut NEC control."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from magnetic_return import prepare,solve
from rn_dirac_port import finite_load,ports,profile,spherical_modes
from spherical_clock_gate import opening_support,radial_nec_margin


def exterior():
    rows=[]; a=1e-4; ell=8/math.pi
    def run(q,m,b,n,nx,cap,far,energies):
        p=prepare(q,m,n,nx,b,r_cap=cap,far=far)
        modes=spherical_modes(p); c=profile(b,a,ell,steps=64)
        D=p['min_gap']; L=c['optical_depth']
        for E in energies:
            old=solve(p,E); new=solve(p,E,ports=ports(modes,c,E))
            _,_,log_t,bound=finite_load(modes['lam'],E,c['ds'],c['dx'],c['max_h'])
            assert abs(new['amplitude'][1])<2e-7 if complex(E).imag else new['returned']<=1+2e-7
            assert new['returned']*math.exp(-2*complex(E).imag*L)<=math.exp(-2*complex(E).imag*(D+L))+2e-6
            rows.append(dict(q=q,m=m,b=b,n_actual=p['n'],nx_actual=p['nx'],cap=cap,far=far,E=new['E'],
                             r_b=c['rb'],zero_mode_overlap=modes['zero_mode_overlap'],
                             azimuthal_gauge_difference_over_q=modes['monopole_gauge_error'],
                             optical_cycle_lower=D+L,throat_optical=L,ext_distance=D,
                             frozen_return=old['returned'],matched_return=new['returned'],
                             complete_turn_power=new['returned']*math.exp(-2*complex(E).imag*L),
                             delta_return=new['returned']-old['returned'],
                             high_mode_log10=float(max(log_t)/math.log(10)),
                             high_mode_upper_log10=float(max(bound)/math.log(10)),
                             exterior_current_residual=new['flux_error'],
                             collar_sink=new['collar_off_lll_absorption'],
                             absorption=new['far_absorption'],reciprocity_residual=new['midplane_gram_error']))
    for m in (3.5,8.5):
        for b in (3.,4.,5.):
            run(16,m,b,48,192,6,8,(.35,.7,.1j,.35j))
        run(16,m,4.,64,256,10,12,(.35,.7,.1j,.35j))
    # Edge and larger-charge controls are probes, not a full mode sum.
    run(16,.5,4.,48,192,6,8,(.35,.7,.1j))
    run(16,.5,4.,64,256,10,12,(.35,.7,.1j))
    for m in (12.5,32.5):
        run(64,m,4.,64,256,10,12,(.35,.7,.1j))
    ctrial=[]
    for scale in (.5,1.,2.):
        for steps in (32,64,128,256):
            c=profile(4.,a,ell,scale,steps)
            r,t,log,bound=finite_load([math.sqrt(17)],.7,c['ds'],c['dx'],c['max_h'])
            ctrial.append(dict(overlap=scale,steps=steps,inner_radius_over_a=1+c['rho_m'],
                               optical_depth=c['optical_depth'],reflection=[float(r[0].real),float(r[0].imag)],
                               log10_through=float(log[0]/math.log(10))))
    # Exercise a visible higher-mode reinjection on a short, deliberately synthetic collar.
    p=prepare(4,2.5,20,54,3.,r_cap=4,far=4); s=spherical_modes(p); ds=np.array([.01])
    r,t,_,_=finite_load(s['lam'],.3,ds,ds)
    ans=solve(p,.3,ports=(s['u'],s['V'],s['z'],r,t,float(s['lam'][-1])))
    assert abs(t[-1])>.99 and ans['midplane_gram_error']<2e-7
    return dict(a_over_d=a,ell_over_d=ell,ports=rows,inner_cut_controls=ctrial,
                synthetic_reinjection_gram_error=ans['midplane_gram_error'])


def vaidya():
    # Fixed charge, prescribed positive ingoing neutral null dust; not a wormhole.
    rA,rB,Q=3.,4.2,1.
    def M(v):
        z=min(1.,max(0.,(v-.4)/3.))
        return 1+.1*z**4*(35+z*(-84+z*(70-20*z))),(.1/3)*140*z**3*(1-z)**3

    def trial(start,pulse):
        def lapse(v,r):
            m=M(v)[0] if pulse else 1.
            return 1-2*m/r+(Q/r)**2
        def rhs(v,y):
            r,k,I=y
            m,dm=M(v) if pulse else (1.,0.)
            return lapse(v,r)/2,-(m/r**2-Q**2/r**3)*k,dm*k/r
        def target(v,y):
            return y[0]-rB
        target.terminal=True
        target.direction=1
        def ray(v):
            f=lapse(v,rA)
            sol=solve_ivp(rhs,(v,v+16),(rA,2/math.sqrt(f),0.),events=target,rtol=2e-11,atol=2e-13,max_step=.05)
            if not sol.t_events[0].size:raise ArithmeticError('outgoing front missed fixed receiver')
            return sol.t_events[0][0],sol.y_events[0][0]
        def clock(r,lo,hi):
            return quad(lambda v:math.sqrt(lapse(v,r)),lo,hi,epsabs=5e-12,epsrel=5e-12,
                        points=[v for v in (.4,3.4) if lo<v<hi])[0]
        end,(_,k,I)=ray(start)
        fA=math.sqrt(lapse(start,rA)); fB=math.sqrt(lapse(end,rB))
        eps=1e-3
        rate=clock(rB,ray(start-eps)[0],ray(start+eps)[0])/clock(rA,start-eps,start+eps)
        omega=fB*k/2
        # Outgoing focusing and independent finite differences of the proper clocks.
        direct=opening_support(fA,fB,1/omega)
        assert abs(direct+I)<5e-9 and abs(rate*omega-1)<2e-7
        echo=clock(rA,start,end) # the ingoing reflected ray is v=constant
        assert echo>0
        return dict(pulse=pulse,v_emit=start,v_reflect=end,proper_echo=echo,
                    transfer_rate_from_clocks=rate,transfer_rate_from_affine=1/omega,
                    integrated_positive_focus=I,affine_residual=direct+I,clock_residual=rate*omega-1)
    rows=[trial(v,p) for p in (False,True) for v in (.55,1.15,2.15,4.)]
    lhs=math.sqrt(1-2*1.1/rA+(Q/rA)**2)-math.sqrt(1-2/rA+(Q/rA)**2)
    rhs=quad(lambda v:-M(v)[1]/(rA*math.sqrt(1-2*M(v)[0]/rA+(Q/rA)**2)),.4,3.4,epsabs=1e-13)[0]
    assert abs(lhs-rhs)<2e-13
    f=1-2*M(1.9)[0]/rA+(Q/rA)**2; j=M(1.9)[1]/(4*math.pi*rA**2*f)
    B=-4*math.pi*rA*j
    assert radial_nec_margin(2*B,B,rA,0,0)==0
    return dict(q=Q,r_A=rA,r_B=rB,echoes=rows,fixed_r_mixed_geometry=lhs,
                fixed_r_mixed_flux=rhs,inadmissible_frozen_cut_mismatch=abs(rhs))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('part',choices=('exterior','vaidya'))
    cli.add_argument('--output',type=Path,required=True)
    args=cli.parse_args()
    d=exterior() if args.part=='exterior' else vaidya()
    args.output.write_bytes((json.dumps(d,indent=2,allow_nan=False)+'\n').encode())
    print(args.part,'verified; wrote',args.output.name,flush=True)
