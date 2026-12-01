"""Domain and same-clock causal-envelope returns of the fixed driven Galileon ring."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from fgm_precursor_gate import rk4
from galileon_mass import L, ramp_bounds
from shell_front import bisect

A, DURATION, ETA, BETA = 3.5, 80., .3, .75
S = math.hypot(1., 2*ETA)
MODES = ((1+S)/2, (1-S)/2)


def profile(t):
    z = min(1., max(0., t/DURATION))
    return (A*z**3*(10-15*z+6*z*z),
            30*A*z*z*(1-z)**2/DURATION,
            60*A*z*(1-z)*(1-2*z)/DURATION**2)


def envelope(theta, t):
    """dt/dtheta of the fastest right characteristic, theta=t+x on the cover."""
    a, d, dd = profile(t)
    c, s = math.cos(theta), math.sin(theta)
    def branch(lam):
        q = 1-lam*d*s
        p = 1+lam*a*c
        return p/(q+math.sqrt(q*q+lam*dd*c*p))
    return min(map(branch, MODES))


def station_slope(x, t):
    """Independent parameterization: compute dx/dsigma from Z in (sigma,x)."""
    a, d, dd = profile(t)
    c, s = math.cos(t+x), math.sin(t+x)
    def speed(lam):
        tt = -1-lam*a*c
        tx = lam*(a*c+d*s)
        xx = 1+lam*((dd-a)*c-2*d*s)
        qq = tt+2*BETA*tx+BETA**2*xx
        qx = tx+BETA*xx
        return (qx-math.sqrt(qx*qx-qq*xx))/qq
    return 1/max(map(speed, MODES))-BETA


def turn(slope, start, t, n, *, euler=False):
    h = L/n
    for i in range(n):
        x = start+i*h
        t = t+h*slope(x,t) if euler else rk4(slope,x,t,h)
    return t


def periodic_at(slope, n):
    return bisect(lambda t: turn(slope,0.,t,n)-t,50.,55.)


def bounds():
    """Conservative inequalities used in the analytic uniqueness/geometry proof."""
    lam = MODES[0]
    m = 1.55
    a, d, dd, ddd = 3.794, .089, .00343, .000445
    assert (lam*A<a and lam*15*A/(8*DURATION)<d
            and lam*10*math.sqrt(3)*A/(3*DURATION**2)<dd
            and lam*60*A/DURATION**3<ddd)
    root_lo = (1-d)**2-dd*(1+a)
    root_hi = (1+d)**2+dd*(1+a)
    assert 1.8<2*math.sqrt(root_lo)<2*math.sqrt(root_hi)<2.20
    assert max(a-1,1+d+dd/4)/(1-d+math.sqrt(root_lo))<m
    mean_error = 2/math.pi*(d*m+dd*m*m/2)
    assert mean_error<.091
    assert profile(40+math.pi)[0] < math.pi/S*(1-2*.091)
    assert profile(65-math.pi)[0] > math.pi/S*(1+2*.091)
    assert min(profile(t)[1] for t in (40.,65.))>.030
    cut = .048
    assert (15*A/(8*DURATION))/(profile(40)[0]-dd/(4*lam))<cut
    side = math.sqrt(1-cut*cut)
    contraction = (-lam*.030/2.20*2*side+d/1.8*4*(1-side)
                   +4*(2*dd*m+ddd*m*m)/1.8)
    single_mode = -(1-d/2)**2+d*a*(1+d/2)/2+dd*a*a/4
    assert contraction<-.003 and single_mode<-.72
    lt = (d+2*dd*m+ddd*m*m)/1.8
    lu = (a+2*d*m+dd*m*m)/1.8
    return dict(integrated_log_gap_upper=contraction,
                single_mode_temporal_norm_upper=single_mode,
                lipschitz_t=lt,lipschitz_theta=lu,max_abs_slope=m,
                **ramp_bounds(A,ETA,DURATION))


def numerical(n):
    phase_start = periodic_at(envelope,n)
    station = periodic_at(station_slope,n)
    h = L/n
    t = phase_start
    minimum = maximum = (t,0.)
    for i in range(n):
        t = rk4(envelope,i*h,t,h)
        minimum = min(minimum,(t,(i+1)*h))
        maximum = max(maximum,(t,(i+1)*h))
    eps = .001
    slope = (turn(envelope,0.,phase_start+eps,n)
             -turn(envelope,0.,phase_start-eps,n))/(2*eps)
    returns = []
    for write in (45.,50.,52.5,53.,55.,80.):
        read = turn(station_slope,0.,write,n)
        returns.append(dict(write=write,earliest_one_winding=read,delay=read-write,
                            read_in_domain=read<station))
    return dict(n=n,phase_fixed_point=phase_start,orbit_residual=t-phase_start,
                station_x0=station,minimum_t_and_phase=minimum,maximum_t_and_phase=maximum,
                phase_return_slope_fd=slope,returns=returns)


def run():
    cert = bounds()
    coarse, fine = numerical(2048), numerical(8192)
    n = 131072
    lt, lu, m = (cert[key] for key in ("lipschitz_t","lipschitz_theta","max_abs_slope"))
    err = (L/n)*L*(lu+m*lt)*math.exp(lt*L)/2
    brackets = [(t,turn(envelope,0.,t,n,euler=True)-t) for t in (52.21,52.24)]
    assert brackets[0][1]>err and brackets[1][1]<-err
    return dict(parameters=dict(L=L,final_amplitude=A,ramp_duration=DURATION,eta=ETA),
                proof_bounds=cert,euler=dict(n=n,truncation_bound=err,delta=brackets,
                rounding="IEEE float; analytic bound excludes floating-point rounding"),
                coarse=coarse,fine=fine,
                scope="Combined cone envelope, prescribed background. No post-horizon PDE or detector response.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    result = run()
    print("proof bounds:",result["proof_bounds"])
    print("Euler bracket:",result["euler"])
    for name in ("coarse","fine"):
        result_n = result[name]
        print(f'{name}: theta seam={result_n["phase_fixed_point"]:.9f}; x=0={result_n["station_x0"]:.9f}; '
              f'min/max={result_n["minimum_t_and_phase"][0]:.8f}/{result_n["maximum_t_and_phase"][0]:.8f}; '
              f'phase multiplier={result_n["phase_return_slope_fd"]:.8f}')
    for row in result["fine"]["returns"]:
        print(f'{row["write"]:g} -> {row["earliest_one_winding"]:.9f}; '
              f'delay={row["delay"]:+.9f}; read in D+={row["read_in_domain"]}')
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
