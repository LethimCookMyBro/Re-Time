"""Two compensated Schwarzschild mouths in one flat exterior, with an Israel shell drive."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from mmp_shell_phase import integral, shape

THROAT, PARKED, SKIN, SEPARATION = 5.,30.,45.,100.
M0, ADDED = 1.,.15


def lapse(r,m):
    return 1-2*m/r


def optical(r,m):
    return r+2*m*np.log(r-2*m)


def actuator(r,v,acc,added):
    """Ordinary increasing-r normal on both sides; stresses multiplied by G."""
    fm,fp=lapse(r,M0),lapse(r,M0+added)
    if not (0<added and np.all(fp>0)):
        raise ValueError("ordinary actuator outside both Schwarzschild horizons required")
    bm,bp=np.sqrt(fm+v*v),np.sqrt(fp+v*v)
    d=2*added/(r*(bm+bp))
    sigma=d/(4*math.pi*r)
    ps=(r/2)*((acc+M0/r**2)/(bm*bp)+d/(2*bp*r))
    return bm,bp,fm,fp,sigma,ps


def construction(added):
    if not (0<added<5.):
        raise ValueError("shell minimum radius must exceed outer horizon")
    m1=M0+added
    c=float(math.sqrt(lapse(SKIN,m1)))
    k=float(math.sqrt(lapse(PARKED,m1)/lapse(PARKED,M0)))
    gap=SEPARATION-2*SKIN
    half=c*(optical(SKIN,m1)-optical(PARKED,m1)+
            (optical(PARKED,M0)-optical(THROAT,M0))/k)
    return c,k,gap,float(half)


def throat_curvature(a,eta):
    """Poisson-Visser radial V'' at a symmetric fixed-mass throat, eta=dp/dsigma."""
    m=M0/a
    if not 0<m<.5:
        raise ValueError("throat must lie on the outer Schwarzschild branch")
    return -2*(2*m+m*m/(1-2*m)+(1+2*eta)*(1-3*m))/a**2


def screen(added,r,v,acc):
    c,k,_,_=construction(added)
    bm,bp,fm,_,sigma,ps=actuator(r,v,acc,added)
    a=THROAT
    e1=c
    wA=e1/(bp-v)
    e0=wA*(bm-v)
    eplusB=k*e0
    out=eplusB/c
    throat=-math.sqrt(lapse(a,M0))/(2*math.pi*a)
    shield=(c-1)/(4*math.pi*SKIN)
    sigmaB=actuator(PARKED,0.,0.,added)[-2]
    terms=[shield,float(sigma*wA),float(throat*e0/math.sqrt(lapse(a,M0))),
           float(sigmaB*e0/math.sqrt(lapse(PARKED,M0))),float(shield*out)]
    optical_form=(1/SKIN+e1*(1/r-1/SKIN)+e0*(2/a-1/r-1/PARKED)
                   +eplusB*(1/PARKED-1/SKIN)+out/SKIN)
    return dict(affine_ANEC_times_G=float(sum(terms)),raychaudhuri_times_G=float(-optical_form/(4*math.pi)),
                contributions_times_G=terms,E_out_over_in=float(out),incoming_lower_cost=float((c/a+(1-c)/SKIN)/(4*math.pi)),
                shell_pressure_over_density=float(ps),shell_energy_ratio=float(sigma))


def evaluate(hold=18000.,dt=.5,added=ADDED):
    if not (hold>=0 and dt in (.5,.25) and hold%dt==0):
        raise ValueError("unsupported hold duration or sampling step")
    c,k,gap,half=construction(added)
    base=2*half+gap
    s=np.arange(0,hold+780+dt/2,dt)
    r,v,a=shape(s,hold=hold)
    bm,bp,fm,fp,sig,ps=actuator(r,v,a,added)
    rate1=bp/fp
    t1=integral(rate1,dt)
    t0=integral(bm/fm,dt)
    phase=c*integral(bm/(fm*k)-rate1,dt)
    xm=optical(r,M0)-optical(THROAT,M0)
    xp=optical(r,M0+added)-optical(SKIN,M0+added)
    emitted=c*(t1+xp)
    reverse_emitted=c*(t0-xm)/k-half-gap
    returned=c*(t0+xm)/k+half+gap
    reverse_returned=c*(t1-xp)
    delay=returned-emitted
    reverse_delay=reverse_returned-reverse_emitted
    if not (np.all(np.diff(emitted)>0) and np.all(np.diff(returned)>0)
            and np.all(np.diff(reverse_emitted)>0) and np.all(np.diff(reverse_returned)>0)):
        raise ArithmeticError("nonmonotone future null map")
    local_cost=c*((optical(r,M0)-optical(PARKED,M0))/k-
                  (optical(r,M0+added)-optical(PARKED,M0+added)))
    end=int((520+hold)/dt)
    test=int(620/dt)+int(hold/dt)
    # Absorber/reflector control: keep the same first mouth but do not traverse the neck.
    inward_throat=t0+xm
    outward_throat=t0-xm
    if not outward_throat[0]<inward_throat[test]<outward_throat[-1]:
        raise ArithmeticError("closure control falls outside recorded interval")
    reflect=float(np.interp(inward_throat[test],outward_throat,reverse_returned)-emitted[test])
    rs=float(r[0])
    c0=screen(added,rs,0.,0.)
    ch=screen(added,12.,0.,0.)
    drive_phase=float(phase[end])
    plateau_slope=float((bp[int(360/dt)]/bm[int(360/dt)])/k)
    def tie(level):
        idx=np.flatnonzero(delay<=level)
        if not len(idx):
            return None
        i=idx[0]
        root=float(np.interp(level,[delay[i],delay[i-1]],[emitted[i],emitted[i-1]]))
        root_s=float(np.interp(root,emitted,s))
        return dict(emission_time=root,shell_proper_time=root_s,
                    in_constant_hold=bool(360<root_s<360+hold),
                    return_map_slope=float((returned[i]-returned[i-1])/(emitted[i]-emitted[i-1])))
    residual=np.gradient(sig*r*r,dt)+2*r*v*ps*sig
    throat_mass=-2*THROAT*math.sqrt(lapse(THROAT,M0))
    shield_mass=SKIN*(c-1)
    update=lambda n: math.ceil(math.log(n)/-math.log(plateau_slope))
    return dict(hold=hold,dt=dt,added=added,base_loop=base,phase_after=drive_phase,
                one_way_arrival_at_B=float(returned[test]-gap),emitted=float(emitted[test]),
                returned_same_clock=float(returned[test]),final_loop=float(delay[test]),
                min_loop=float(min(delay)),reverse_min=float(min(reverse_delay)),
                reflector_control=reflect,radial_null_equal=tie(0.),radial_direct_tie=tie(2*gap),
                pre_drive_control=float(delay[int(160/dt)]),
                decomposition_error=float(max(abs(delay-(base+phase+local_cost)))),
                last_phase_error=abs(float(delay[test])-(base+drive_phase)),
                min_local_optical_correction=float(min(local_cost)),
                max_abs_pressure_over_density=float(max(abs(ps))),min_actuator_sigma_G=float(min(sig)),
                conservation_relative=float(max(abs(residual))/max(abs(2*r*v*ps*sig))),
                shield_proper_mass_each=shield_mass,throat_proper_mass=throat_mass,
                initial_radial_stress=c0,hold_radial_stress=ch,hold_slope=plateau_slope,
                hold_frequency_gain=1/plateau_slope,windings_for_1000x_eikonal_gain=update(1000.))


def run():
    short=evaluate(600.)
    long=evaluate()
    fine=evaluate(dt=.25)
    answer=[]
    for added in (.15,.05,.015):
        rr=evaluate(600.,added=added)
        c,k,_,_=construction(added)
        per_hold=c*(1/math.sqrt(lapse(12.,M0))/k-1/math.sqrt(lapse(12.,M0+added)))
        exact_hold=600-(rr["base_loop"]+rr["phase_after"])/per_hold
        answer.append(dict(added=added,settled_critical_hold=exact_hold,
                           positive_actuator_energy_density=rr["min_actuator_sigma_G"],
                           throat_negative_proper_mass=rr["throat_proper_mass"]))
    radial={str(e):math.sqrt(-throat_curvature(THROAT,e)/2) for e in (0.,1.)}
    return dict(short=short,long=long,fine=fine,hold_scan=answer,throat_local_growth_proper=radial,
        scope="exact ideal Israel history, not a controlled bit protocol or a supported physical wormhole")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    s=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    print(s,flush=True)
    a.output.write_text(s,encoding="utf-8")
