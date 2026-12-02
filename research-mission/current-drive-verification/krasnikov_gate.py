"""Explicit formed-tube loop and a source requirement for a smooth finite wall."""
import argparse
import json
import math as M
from pathlib import Path

from scipy.integrate import quad


def run():
    # Units c=G=1. Stationary geometry, not a time-dependent formation solution.
    L, cap, separation, delta = 12.,1.,3.,.25
    r0,r1=.5,1.
    assert 0<delta<1 and L>2*cap and separation>2*r1
    axial_integral=L+(delta-2)*(L-cap)  # any symmetric smooth cap ramp has mean 1/2
    null_budget=2*axial_integral+2*separation
    axial_slack, bridge_stretch=.1,1.1
    legs=[axial_integral+axial_slack*L, bridge_stretch*separation]*2
    # dX/ds=-1, dt/ds=k+slack; negative squared norm and negative g(v,∂t).
    axis_max_norm=-(delta+axial_slack)*axial_slack
    axis_max_orientation=-delta/2-axial_slack
    connector_norm=1-bridge_stretch**2
    assert axis_max_norm<0 and axis_max_orientation<0 and connector_norm<0 and sum(legs)<0
    # Identical oriented parameter rates along the two would-be fast flat legs.
    assert delta-1+axial_slack<0

    def bump(u):
        return M.exp(-1/(u*(1-u))) if 0<u<1 else 0.
    norm=quad(bump,0.,1.,epsabs=1e-14)[0]
    amp=M.log(2/delta)
    width=r1-r0
    def stress(r):
        q=(r-r0)/width
        if not 0<q<1:
            return 0.,0.,0.
        dp=amp*bump(q)/(norm*width)
        d2p=dp*(1-2*q)/(width*q*q*(1-q)**2)
        lap=d2p+dp/r
        # At the stationary straight plateau: p=ln(1+k), K=∂t, -N·K=1.
        return (-4*lap-dp*dp)/(32*M.pi),-2*lap/(8*M.pi),dp
    area=quad(lambda r:2*M.pi*r*stress(r)[0],r0,r1,epsabs=1e-13)[0]
    square=-quad(lambda r:r*stress(r)[2]**2,r0,r1,epsabs=1e-13)[0]/16
    bound=-amp*amp/(16*M.log(r1/r0))
    assert abs(area-square)<1e-12 and area<bound<0
    at=r0+width*.25
    local_energy,local_nec,_=stress(at)
    assert local_energy<0 and local_nec<0
    return dict(scope='Prescribed smooth formed pair; no stress source, formation or bit intervention solution.',
                geometry=dict(length=L, cap_length=cap, axis_separation=separation, delta=delta,
                              radii=[r0,r1], null_route_delta_t=null_budget,
                              strict_future_timelike_leg_delta_t=legs,
                              same_station_proper_time_difference=sum(legs),
                              max_axial_squared_norm=axis_max_norm,
                              max_axial_inner_product_with_future_K=axis_max_orientation,
                              connector_squared_norm=connector_norm,
                              axial_null_threshold_delta=2-(L+separation)/(L-cap)),
                wall=dict(transverse_density_integral=area, square_identity=square,
                          profile_independent_upper_bound=bound, sample_radius=at,
                          density_for_static_geodesic=local_energy,
                          null_contraction_for_unit_K_energy=local_nec))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,required=True); args=cli.parse_args()
    d=run()
    args.output.write_bytes((json.dumps(d,indent=2,allow_nan=False)+'\n').encode())
    print('Formed-pair same-clock interval:',d['geometry']['same_station_proper_time_difference'])
    print('Wall transverse density integral and upper bound:',d['wall']['transverse_density_integral'],d['wall']['profile_independent_upper_bound'])
