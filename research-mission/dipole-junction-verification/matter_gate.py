"""The outgoing recoil source needs upstream matter; test the omitted monopole response."""
import argparse
import json
import math as M
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

from verify_pulse import AMP, DURATION, shape


def upstream(p):
    x=M.atan(p['rho']); length=2*x
    a,r,ell,mi=(p[k] for k in ('a','r_cut','ell','recoil_mass_initial'))
    assert M.isclose(a/M.cos(x),ell*p['proper_lapse_at_cut'],rel_tol=2e-14)
    assert M.isclose(length,p['front_lower_T'],rel_tol=1e-14)
    # For frozen-cut normalization, H=8π T_vv^(l=1)=2 ell²/r²*(3mA-2Q² A').
    shape_slope=(M.pi/DURATION)*(2.5+16*5**2.5/6**3)
    h_bound=2*ell*ell/r**2*AMP*(3*mi+2*a*a*shape_slope/ell)
    assert h_bound<1 and max(abs(shape(t)[1]) for t in np.linspace(0,DURATION,1025))<=shape_slope
    # Fixed-sphere control: g^{TT}<0 and no counter-propagating path beats this bound.
    max_shift=2*h_bound*(x+M.sin(2*x)/2)/(1-h_bound)
    assert max_shift<length*1e-5
    return dict(dust_direction='right to left, outgoing at the recoiling left cut',
                left_output_support_T=[0,DURATION],required_right_input_support_T=[-length,DURATION-length],
                exclusive_left_start_at_T_zero_possible=False,transit_lead_T=length,
                normalized_dipole_H_bound=h_bound,
                signed_dipole_counterpropagating_shift_bound_T=max_shift,
                signed_dipole_relative_shift_bound=max_shift/length,
                scope='Pressure and velocity for transmitted single-stream source-free dust at leading cuts. The signed l=1 part alone is not NEC matter; exact fixed-sphere Kundt cannot support positive angular average.')


def monopole():
    # G=c=|Q|=1. On T=v-atan(y)=0 the entire segment is still cold.
    start,end=.9,1.4
    assert M.pi/4<start<end<M.pi/2
    def src(v):
        return M.sin(M.pi*(v-start)/(end-start))**2 if start<v<end else 0.
    def kernel_test(y):
        v=2*M.atan(y)
        if v<=start:return 0.
        hp=-quad(lambda s:src(s)*M.sin(v-s),start,min(v,end),epsabs=1e-13)[0]
        h=-quad(lambda s:src(s)*(1-M.cos(v-s)),start,min(v,end),epsabs=1e-13)[0]
        return -2*(-6*y*y*hp-2*y**3*h)/(1+y*y)**2
    derivative=quad(kernel_test,0.,1.,points=[M.tan(start/2),M.tan(end/2)],epsabs=1e-12)[0]
    assert derivative<0
    eps_values=(1.e-3,2.5e-4,6.25e-5)
    rows=[]
    for eps in (0.,)+eps_values:
        def rates(v,state):
            b,c,w=state
            cp=((b-1)*(b+1)/b**2-2*c*w-c*c)/(2*b)
            return w,cp,-cp-eps*src(v)/b
        sol=solve_ivp(rates,(start,2.),(1.,0.,0.),rtol=3e-13,atol=1e-15,max_step=.005,dense_output=True)
        assert sol.success
        def lapse(v,y):
            if v<start:return 1+y*y
            b,c,w=sol.sol(v)
            cp=rates(v,(b,c,w))[1]
            R=b+c*y
            return 1+y*y/(b*b*R*R)-2*cp*y*y/R
        # Bootstrap on max(|b-1|,|c|,|w|)<=.05 yields velocity growth <=1.3 delta+epsilon*src/.95.
        delta=eps*(end-start)/2/.95*M.exp(1.3*(2-start))
        assert delta<.05
        lapse_error=max(1/((1-delta)*(1-2*delta))**2-1,1-1/((1+delta)*(1+2*delta))**2)
        lapse_error+=2*1.3*delta/(1-2*delta)
        assert lapse_error<.02  # guarantees F>0 and timelike d(v-atan y), not a grid test
        ray=solve_ivp(lambda y,v:[2/lapse(v[0],y)],(0.,1.),(0.,),
                      rtol=1e-12,atol=1e-14,max_step=.01)
        t=float(ray.y[0,-1])
        assert ray.success and 0<t<2.
        rows.append(dict(epsilon=eps,round_trip_lab_proper_time=t,
                         difference_quotient=(t-M.pi/2)/eps if eps else None,
                         certified_max_abs_lapse_error=lapse_error))
    errors=[abs(row['difference_quotient']-derivative) for row in rows[1:]]
    assert abs(rows[0]['round_trip_lab_proper_time']-M.pi/2)<1e-11
    assert 0<errors[-1]<1e-4 and all(b<a/3 for a,b in zip(errors,errors[1:]))
    return dict(pulse_support_v=[start,end],mirror_affine_position=1.,lab_y=0.,launch_v=0.,
                unperturbed_round_trip=M.pi/2,first_order_proper_time_derivative=derivative,
                refinements=rows,difference_quotient_absolute_errors=errors,
                scope='Exact conserved NEC dust on local classical Einstein-Maxwell segment with specified inflow; numerical rays and independent linear quadrature. Not a two-ended join.')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--pulse',type=Path,default=Path(__file__).with_name('pulse-results.json'))
    cli.add_argument('--output',type=Path,required=True); a=cli.parse_args()
    result=dict(upstream=upstream(json.loads(a.pulse.read_bytes())),positive_monopole=monopole())
    a.output.write_bytes((json.dumps(result,indent=2,allow_nan=False)+'\n').encode())
    print('Dust inlet lead:',result['upstream']['transit_lead_T'],'T; signed dipole time-change bound:',result['upstream']['signed_dipole_counterpropagating_shift_bound_T'],'T.')
    print('NEC monopole local proper round-trip derivative:',result['positive_monopole']['first_order_proper_time_derivative'],'; no early arrival.')
