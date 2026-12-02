"""State optimization for one crossing in the exact AdS2×S2 product control."""
import json
import math
from pathlib import Path

import numpy as np


def block(ell,count,n,trajectory=False):
    """C normal diagonal and B anomalous matrix for a centered one-crossing average."""
    g=ell*(ell+1)+(1-n)/3
    lam=math.sqrt(n)
    delta=.5+math.sqrt(.25+g/n)
    a=np.arange(count)
    omega=lam*(a+delta)
    f=np.zeros(count);fx=f.copy()
    for j in range(count):
        # Gegenbauer norm of the unnormalized radial factor before the KG coefficient.
        h=(math.log(math.pi)+(1-2*delta)*math.log(2)+math.lgamma(j+2*delta)
           -math.lgamma(j+1)-math.log(j+delta)-2*math.lgamma(delta))
        m=j//2
        A=(-1)**m*math.exp((math.log(lam/(2*omega[j]))-h)/2
                            +math.lgamma(m+delta+j%2)-math.lgamma(m+1)-math.lgamma(delta))
        if j%2:fx[j]=2*lam*A
        else:f[j]=A
    z=omega**2; xi=1/6
    C=((1+2*xi)*z*f*f-2*xi*g*f*f+(1-2*xi)*fx*fx)/(4*math.pi)
    # Only same-parity elements survive the two radial nulls' symmetric mean.
    # (i+j)/2 is integer on all nonzero entries; use exact parity to avoid sin(integer*pi) leakage.
    ij=a[:,None]+a
    phase=np.where((ij//2)%2,-1.,1.)
    window=phase*math.sin(math.pi*(delta-round(delta)))*((-1.)**round(delta))/(math.pi*(delta+ij/2))
    cm=((1-2*xi)*(np.outer(fx,fx)-np.outer(omega*f,omega*f))
        +2*xi*(z[:,None]+z-g)*np.outer(f,f))/(4*math.pi)
    B=cm*window
    assert np.all(C>0)
    if trajectory:
        cp=cm+(1-2*xi)*np.outer(omega*f,omega*f)/(2*math.pi)
        np.testing.assert_allclose(np.diag(cp),C,rtol=2e-14)
        return C,B,delta,omega,cp,cm
    return C,B,delta


def lower_bound(C,B):
    """Cauchy–Schwarz on particle vectors, valid for any excited state in these modes."""
    k2=float(np.sum(B*B/(C[:,None]*C)))
    if k2>=1: raise ValueError('the implemented bound is inconclusive')
    J=float(np.sum(B*B/C[:,None]))
    return -J/(1+math.sqrt(1-k2)),k2


def at_duration(w,cp,cm,T):
    normal=cp*np.sinc((w[:,None]-w)*T/(2*math.pi))
    pair=cm*np.sinc((w[:,None]+w)*T/(2*math.pi))
    return normal,pair


def dense_bound(normal,pair):
    L=np.linalg.cholesky(normal)
    Lbinv=np.linalg.solve(L,pair)
    k2=float(np.sum(np.linalg.solve(L,Lbinv.T)**2))
    if k2>=1: raise ValueError('the implemented bound is inconclusive')
    return -float(np.sum(Lbinv**2))/(1+math.sqrt(1-k2))


def trial(C,B,w,deg):
    # One rotationally invariant vacuum+pair state for each ell, in a real harmonic basis.
    S=-B/(C[:,None]+C)
    Z=1+deg*np.sum(S*S)/2
    return S,Z,-deg*np.sum(B*B/(C[:,None]+C))/Z,deg*(w @ np.sum(S*S,axis=1))/Z


def run():
    for ell in range(8):
        c,b,de=block(ell,20,1.)
        assert de==ell+1 and np.array_equal(b,np.zeros_like(b))
        assert lower_bound(c,b)[0]==0
    c,b,_=block(0,5,1.)
    np.testing.assert_allclose(c[:2],[1/(3*math.pi**2),1/(3*math.pi**2)],rtol=1e-13)
    # The one oscillator bound is tight; test a measurable squeezing of the same matrix.
    a=.4; z=.2
    expect=a*(math.sqrt(1-(z/a)**2)-1)
    assert abs(lower_bound(np.array([a]),np.array([[z]]))[0]-expect)<1e-15
    n=1+1/180000
    window=math.pi/math.sqrt(n)
    source=Path(__file__).resolve().parents[1]/'optical-rn-gate-verification/shoot-results.json'
    row=json.loads(source.read_bytes())['runs'][4]
    actual_T=row['round_trip_proper_time_at_R2_test_mirror']*row['normalized_N0']/(2*row['R2_lapse'])
    windows=[actual_T,window*.99,window*1.01]
    runs=[]
    eps=math.pi/1000
    for L,J in [(0,8),(4,16),(16,32),(32,64),(64,128),(160,320)]:
        low=av=energy=k2max=perturbed_av=0.
        fractions=np.array([0.,.15,.3,.45,.49,.50])
        values=np.zeros_like(fractions)
        for l in range(L+1):
            C,B,_,w,cp,cm=block(l,J,n,True); deg=2*l+1
            lower,k2=lower_bound(C,B); S,Z,moment,E=trial(C,B,w,deg)
            assert lower*deg <= moment+3e-15
            low+=deg*lower; av+=moment; energy+=E; k2max=max(k2max,k2)
            if L==160:
                N=S@S.T
                ca,ba=at_duration(w,cp,cm,actual_T)
                perturbed_av+=2*deg/Z*np.sum(ca*N+ba*S)
                ca0,ba0=at_duration(w,cp,cm,window)
                assert abs(2*deg/Z*np.sum(ca0*N+ba0*S)-moment)<8e-15
                for i,t in enumerate(fractions*window):
                    values[i]+=2*deg/Z*np.sum(cp*N*np.cos((w[:,None]-w)*t)+cm*S*np.cos((w[:,None]+w)*t))
        runs.append(dict(ell_max=L,radial_modes_per_ell=J,lower_bound=low,example_pure_state_average=av,
                         example_energy_above_vacuum=energy,max_k_squared=k2max,
                         maximum_clock_frequency=float(w[-1]),loop_parameter_at_band_edge=float(eps*w[-1]**2),
                         example_samples=[list(pair) for pair in zip(fractions,values)] if L==160 else None,
                         same_example_at_shot_duration=perturbed_av if L==160 else None))
    capped=[]
    for cap in [.01,.1,1.]:
        lo=0.;modes=0
        others=np.zeros(len(windows))
        freq=math.sqrt(cap/eps)
        for l in range(math.ceil(freq)+1):
            C,B,_,w,cp,cm=block(l,math.ceil(freq)+1,n,True)
            j=int(np.count_nonzero(w<=freq))
            if j:
                lo+=(2*l+1)*lower_bound(C[:j],B[:j,:j])[0]
                modes+=(2*l+1)*j
                for i,T in enumerate(windows):
                    others[i]+=(2*l+1)*dense_bound(*at_duration(w[:j],cp[:j,:j],cm[:j,:j],T))
        capped.append(dict(max_epsilon_omega_squared=cap,modes=modes,lower_bound=lo,
                           lower_bounds_at_other_durations=others.tolist()))
    return dict(geometry='Fast-falloff global AdS2(L=1/sqrt(n)) times S2(a=1), not two asymptotically flat scattering regions.',
                center_ADS2_inverse_radius_squared=n,BR_exact_one_crossing_lower_bound=0.,
                proper_crossing_window=window,runs=runs,loop_scale_cuts=capped,
                alternative_durations=windows,alternative_durations_definition=['R=2 to R=2 on saved shot, center-normalized time, but evaluate state on the product','product window minus 1%','product window plus 1%'],
                comparison_required_per_field=-2/32768/(8*math.pi*eps),
                scope='Solid-angle mean and symmetric radial nulls at center, any finite-band state with remaining modes in invariant product vacuum. Numerical evaluation of the analytic bound; not a proof as cutoffs increase, not a dynamical state on the actual shoot.')


if __name__=='__main__':
    result=run()
    Path(__file__).with_name('crossing-state-results.json').write_bytes((json.dumps(result,indent=2)+'\n').encode())
    for row in result['runs']: print(row)
