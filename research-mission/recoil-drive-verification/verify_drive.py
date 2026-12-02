"""Reproduce the angular stress, fixed-cut and compact recoil comparisons."""
import argparse
import json
import math as M
from pathlib import Path
import sys

from scipy.integrate import quad,solve_ivp

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from recoil_drive import compact_clock_budget,dust,lapse_floor,required_luminosity

NORM=2*(5/6)**2.5/(6**.5)
CREST=M.asin(M.sqrt(5/6))/M.pi


def cycle(q,cut,m0,m_floor,stroke,peak,refine):
    def shape(x):
        s,c=M.sin(M.pi*x),M.cos(M.pi*x)
        return (2*s**5*c/NORM,2*M.pi*s**4*(5*c*c-s*s)/NORM,
                2*M.pi**2*(20*s**3*c**3-16*s**5*c)/NORM)
    # This is an auxiliary flat vertex trajectory, not the proper time of the cut.
    out=quad(lambda x:M.sinh(peak*shape(x)[0]),0,.5,epsabs=1e-19,epsrel=1e-11)[0]
    back=quad(lambda x:M.sinh(peak*shape(x)[0]),.5,1,epsabs=1e-19,epsrel=1e-11)[0]
    duration=stroke/out
    time_advance=duration*quad(lambda x:2*M.sinh(peak*shape(x)[0]/2)**2,0,1,epsabs=1e-25)[0]
    closure_residual=duration*(out+back)
    def motion(x):
        s,ds,dds=shape(x)
        return peak*s,peak*ds/duration,peak*dds/duration**2
    maximum_a=2*M.pi*peak/(NORM*duration)
    f_bound=lapse_floor(q,m0,cut,maximum_a)
    if f_bound<=0:raise ArithmeticError('fixed cut no longer certified timelike for this drive')
    margin=1.000001
    def rhs(x,y):
        m=m0*M.exp(-y[0]);_,a,j=motion(x)
        return [duration*margin*required_luminosity(q,m,a,j)[0]/m]
    max_cost=M.log1p((m0-m_floor)/m_floor)
    def floor_cross(x,y):return max_cost-y[0]
    floor_cross.direction=-1
    sol=solve_ivp(rhs,(0,1),[0.],dense_output=True,events=floor_cross,rtol=3e-11,atol=2e-18,
                  max_step=1/refine)
    if not sol.success:raise ArithmeticError(sol.message)
    cost=float(sol.y[0,-1]); final=m0*M.exp(-cost)
    accel_total=4*peak
    accel_quad=duration*quad(lambda x:abs(motion(x)[1]),0,1,points=[CREST,1-CREST],epsabs=1e-25)[0]
    assert abs(accel_quad-accel_total)<1e-15
    ratio_bound=stroke*cost/(4*max(M.sqrt(3),3-6*q*q*maximum_a/final))
    assert time_advance<=ratio_bound and abs(closure_residual)<1e-11*stroke
    max_mixed_load=0.; worst_nec=0.; max_maxwell_pullback=0.
    for n in range(257):
        x=n/256
        m=m0*M.exp(-float(sol.sol(x)[0]));_,a,j=motion(x)
        L,z0=required_luminosity(q,m,a,j)
        worst_nec=min(worst_nec,dust(q,m,a,j,margin*L,z0))
        for z in (-1.,0.,1.,z0):
            f=((cut-q)/cut)**2-2*(m-q)/cut-2*a*z*(cut+2*q*q/cut)
            rho=(dust(q,m,a,j,margin*L,z)+q*q*a*a*(1-z*z))/(4*M.pi*cut*cut)
            max_mixed_load=max(max_mixed_load,abs(rho/f))
        max_maxwell_pullback=max(max_maxwell_pullback,abs(q*a))
    assert worst_nec>=-1e-28
    where=sol.t_events[0]
    return dict(rapidity_peak=peak,proper_parameter_duration=duration,auxiliary_clock_lag=time_advance,
                total_acceleration=accel_total,peak_acceleration=maximum_a,
                log_mass_loss=cost,m_final=final,delta_x=closure_residual,
                branch_floor_cross_fraction=float(where[0]) if where.size else None,
                fixed_cut_lower_bound=f_bound,auxiliary_lag_upper_bound_for_this_mass_loss=ratio_bound,
                max_abs_radial_mixed_stress_at_samples=max_mixed_load,
                max_du_wedge_dz_em_pullback_coefficient_at_samples=max_maxwell_pullback)


def run():
    q=1.; d=10_000.; ell=8*d/M.pi
    cut=1.0063; excursion=d/4
    mf=1-1/(2*ell*ell)
    budget=compact_clock_budget(q,cut,mf,excursion)
    m0=(budget['static_mass_ceiling']+mf)/2
    rows=[]
    for peak in (5e-7,1e-6):
        a=cycle(q,cut,m0,mf,2*excursion,peak,192)
        b=cycle(q,cut,m0,mf,2*excursion,peak,384)
        assert abs(a['log_mass_loss']-b['log_mass_loss'])<4e-13
        if b['branch_floor_cross_fraction'] is not None:
            assert abs(a['branch_floor_cross_fraction']-b['branch_floor_cross_fraction'])<1e-7
        assert b['auxiliary_clock_lag']<d*.001
        rows.append(dict(refined=b,log_mass_refinement_error=abs(a['log_mass_loss']-b['log_mass_loss'])))
    assert rows[0]['refined']['branch_floor_cross_fraction'] is None
    assert rows[1]['refined']['branch_floor_cross_fraction'] is not None
    cuts=[(r,compact_clock_budget(q,r,mf,excursion)['auxiliary_clock_lag_ceiling']/d)
          for r in (1.00315,cut,1.0126,1.0252,1.05,1.1)]
    return dict(model='Exact source-free Maxwell plus neutral null-dust recoil collar, not a coupled throat. Clock is an auxiliary flat vertex label. No actual time offset inferred.',
                q=q,d=d,ell=ell,cut=cut,excursion_radius=excursion,starting_mass=m0,
                conditional_budget=budget,clock_lag_ceiling_over_d=budget['auxiliary_clock_lag_ceiling']/d,
                separate_static_flat_exterior_gap_over_d=M.tanh(2),cut_sweep_r_and_lag_over_d=cuts,drives=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    args.output.write_bytes((json.dumps(run(),indent=2,allow_nan=False)+'\n').encode())
    print('Charged recoil: exact angular budget and two finite drives checked.',flush=True)
