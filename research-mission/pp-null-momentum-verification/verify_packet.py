"""Propagate a real in-Fock mode in the wall and check its integrated flux.

Numbers are fixed-background numerical tests, not source preparation measurements.
"""
import argparse
import json
from math import pi
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import cumulative_simpson, quad, solve_ivp

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos'/'chronos_next_drive'))
from pp_null_momentum import localized_floor, plane_charge, squeeze_moments, squeezed_vv

RMS=.42
SQUEEZE=.7
PHASE=pi
U_OUT=.54


def step(t):
    if t <= 0:
        return 0.
    if t >= 1:
        return 1.
    return np.exp(-1/t)/(np.exp(-1/t)+np.exp(-1/(1-t)))


def wall(r):
    z=np.linspace(0,1,8193)
    bump=np.zeros_like(z)
    bump[1:-1]=np.exp(-1/(z[1:-1]*(1-z[1:-1])))
    cdf=cumulative_simpson(bump,x=z,initial=0)
    cdf/=cdf[-1]
    p=np.log(.125)+np.log(8)*np.interp(2*(r-.5),z,cdf)
    return np.where(r<=.5,-7.,np.where(r>=1.,0.,1-np.exp(-p)))


def packet(nodes, box_radius, grid, steps):
    t,w=np.polynomial.legendre.leggauss(nodes)
    # p in [1,3]. A C^3 positive-p sine-power envelope gives a smooth spacetime packet.
    p=t+2
    profile=np.cos(pi*t/2)**4
    profile/=np.sqrt(np.dot(w,profile**2))
    pweights=w*profile**2
    n,m=squeeze_moments(SQUEEZE,PHASE)
    expected=plane_charge(p,n*pweights)
    q_mean=np.dot(pweights,1/p)/(2*RMS**2)
    floor=localized_floor(n,RMS,n*q_mean)
    assert 0<floor<expected
    dx=2*box_radius/grid
    y=np.arange(grid)*dx-box_radius
    r=np.hypot(y[:,None],y[None,:])
    ref_wave=np.exp(-r*r/(2*RMS**2))/(np.sqrt(pi)*RMS)
    psi=np.broadcast_to(ref_wave,(nodes,grid,grid)).copy().astype(complex)
    phase_v=-1j*w*np.sqrt(p/(4*pi))*profile

    def observe():
        z=phase_v[:,None]*psi.reshape(nodes,-1)
        gram=(z.conj()@z.T)*dx*dx
        pair=(z@z.T)*dx*dx
        dp=p[:,None]-p[None,:]
        sp=p[:,None]+p[None,:]
        windows=[]
        for width in (12.,20.,32.):
            norm_piece=2*width*np.sum(gram*np.sinc(dp*width/pi)).real
            anomalous=2*width*np.sum(pair*np.sinc(sp*width/pi))
            windows.append(float(2*n*norm_piece+2*np.real(m*anomalous)))
        v=np.linspace(-4,4,1025)
        dv_mode=np.exp(-1j*v[:,None]*p[None,:]) @ (phase_v*psi[:,grid//2,grid//2])
        data=squeezed_vv(dv_mode,SQUEEZE,PHASE)
        i=int(np.argmin(data))
        return dict(finite_window_flux_hbar=windows,
                    axis_min_Tvv_hbar=float(data[i]),axis_min_v=float(v[i]),
                    transverse_edge_norm=float(np.max(np.sum((np.abs(psi[:, r>box_radius-1])**2),axis=1)*dx**2)),
                    max_transverse_norm_error=float(np.max(np.abs(np.sum(np.abs(psi)**2,axis=(1,2))*dx**2-1.))))

    before=observe()
    h=wall(r)
    q=2*pi*np.fft.fftfreq(grid,d=dx)
    Q2=q[:,None]**2+q[None,:]**2
    du=U_OUT/steps
    kinetic=np.exp(-.5j*du*Q2[None,...]/p[:,None,None])
    shift=.25j*du*p[:,None,None]*h[None,...]
    for i in range(steps):
        u=(i+.5)*du
        screen=step(u/.16)*step((1-u)/.16)
        pot=np.exp(screen*shift)
        psi=pot*np.fft.ifft2(kinetic*np.fft.fft2(pot*psi,axes=(-2,-1)),axes=(-2,-1))
    after=observe()
    for sample in (before,after):
        assert sample['max_transverse_norm_error']<2e-10,sample
        assert sample['transverse_edge_norm']<2e-5,sample
        assert abs(sample['finite_window_flux_hbar'][-1]-expected)<2e-5,(expected,sample)
    assert before['axis_min_Tvv_hbar']<0 and after['axis_min_Tvv_hbar']<0,after
    return dict(grid=grid,transverse_box_half_side=box_radius,positive_p_nodes=nodes,steps=steps,
                squeeze_number=float(n),spectral_Pv_hbar=expected,flat_Pu_hbar=float(n*q_mean),
                localization_floor_Pv_hbar=floor,incoming=before,wall_plateau=after)


def maxwell_control():
    # Gaussian units. F_vx = a sqrt(chi/G), chi=4*pi*G*T_vv in the Rosen chart.
    chi = lambda v: .75*np.exp(4-1/(v*(1-v))) if 0<v<1 else 0.

    def solve(tolerance, max_step):
        ode=solve_ivp(lambda t,z:(z[1],-chi(t)*z[0]),(0.,1.),(1.,0.),
                      method='DOP853',rtol=tolerance,atol=tolerance/10,max_step=max_step,dense_output=True)
        assert ode.success
        a,d=ode.y[:,-1]
        moment=quad(lambda t:chi(t)*ode.sol(t)[0],0,1,epsabs=1e-13,epsrel=1e-12)[0]
        assert a>0 and d<0 and abs(d+moment)<2e-11,(a,d,moment)
        return np.array([a,d,moment,1-a/d])

    a,b=solve(2e-10,.04),solve(2e-12,.015)
    assert np.max(np.abs(a-b))<3e-9
    return dict(chi_peak=.75,a_out=float(b[0]),da_dv_out=float(b[1]),
                positive_weighted_flux_for_G_times_4pi=float(b[2]),
                future_Rosen_coordinate_caustic=float(b[3]),
                max_refinement_change=float(np.max(np.abs(a-b))),
                scope='Exact Einstein-Maxwell plane sandwich with infinite transverse front; numerical optical ODE, no clock return.')


def run(reference):
    old=json.loads(reference.read_bytes())['pp_comparator']
    rs=np.array([0.,.5,.625,1.,1.5])
    hs=wall(rs)
    assert hs[0]==old['core_H'] and hs[-1]==0 and -.75>hs[2]>-7
    expected=1-1/(.125*np.exp(np.log(8)*quad(lambda z:np.exp(-1/(z*(1-z))),0,.25)[0]/
                quad(lambda z:np.exp(-1/(z*(1-z))),0,1)[0]))
    assert abs(hs[2]-expected)<2e-9,(hs,expected)
    low,high=packet(44,6.5,128,56),packet(64,8.,192,96)
    high_loc=high['wall_plateau']['axis_min_Tvv_hbar']
    diff=abs(low['wall_plateau']['axis_min_Tvv_hbar']-high_loc)
    assert diff/max(abs(high_loc),1e-12)<.06,(low,high,diff)
    pp=maxwell_control()
    return dict(scope='Analytic null-charge no-go tested by a positive-p squeezed wavepacket and an exact source-backed optical control.',
                previous_wall_radii=list(rs),previous_wall_H_samples=list(hs),old_exterior_Tuu_fixture=old['vacuum_T_uu_units_N_hbar_over_L4'][2],
                longitudinal_incoming_p_support=[1,3],incoming_transverse_RMS=RMS,u_sample=U_OUT,
                v_windows_half_widths=[12,20,32],lowest_grid=low,refined_grid=high,
                wall_axis_min_resolution_difference=diff,maxwell_optical=pp,
                conformal_cap_extra_trace_magnitude_floor_per_flux_line_for_deltaH_7_and_width_1=49/(480*pi*pi))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--reference',type=Path,default=Path(__file__).resolve().parents[1]/'krasnikov-qei-verification'/'results.json')
    cli.add_argument('--output',type=Path,required=True)
    args=cli.parse_args()
    result=run(args.reference)
    args.output.write_bytes((json.dumps(result,indent=2,allow_nan=False)+'\n').encode())
    fine=result['refined_grid']; optic=result['maxwell_optical']
    print(f"Incoming squeezed axis T_vv/hbar = {fine['incoming']['axis_min_Tvv_hbar']:.12g}; complete P_v/hbar = {fine['spectral_Pv_hbar']:.12g}.")
    print(f"Wall axis min T_vv/hbar = {fine['wall_plateau']['axis_min_Tvv_hbar']:.12g}; finite-window charge (-32,32) = {fine['wall_plateau']['finite_window_flux_hbar'][-1]:.12g}.")
    print(f"Finite-size incoming floor P_v/hbar = {fine['localization_floor_Pv_hbar']:.12g}.")
    print(f"Positive Maxwell optical control: a(1) = {optic['a_out']:.12g}; a'(1) = {optic['da_dv_out']:.12g}; flat outgoing Rosen expansion is nonzero.")
