"""Replay the fixed-congruence projection, chronology thresholds and same-clock controls."""
from argparse import ArgumentParser
from dataclasses import asdict, replace
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from kerr_schild_core import (controls, eigen_sources, exterior_return, inward_access, orbit,
                             projection_exposure_floor, projection_floor, smooth_deposit_ceiling, strongest_ray,
                             thresholds, time_norms)


def main(destination):
    inner, outer = controls()
    p, q, a = .2*inner.join, inner.join, inner.a
    ray = strongest_ray(a,p,q)
    b, A = ray['b'], ray['sharp_infimum']
    moment = dict(p=p,q=q,**ray,
                  equator=projection_floor(p,q,0.),axis=projection_floor(p,q,a),
                  both_signs=projection_floor(p,q,b,ratio=1.),
                  optical_exposure_floor_at_worst_peak_ray=projection_exposure_floor(p,q,b),
                  worst_optical_exposure_floor_at_equator=projection_exposure_floor(p,q,0.),
                  quadrature=[strongest_ray(a,p,q,n=n) for n in (48,96,192)],
                  smooth=[smooth_deposit_ceiling(p,q,b,e,n=512) for e in (.05,.01,.002,.0005)],
                  smooth_balanced=[smooth_deposit_ceiling(p,q,b,e,ratio=1.,n=512)
                                   for e in (.05,.01,.002,.0005)])
    scale = []
    for aa in (.01,.02,.05,.10,.20):
        z = controls(aa)[0].join
        entry = strongest_ray(aa,.2*z,z)
        scale.append(dict(a=aa,q=z,**entry,scaled_floor=entry['sharp_infimum']*z**3))
    by_model={}
    for key, profile in (('subinner',inner),('horizonless',outer)):
        th, o = thresholds(profile), orbit(profile)
        mid = replace(profile,depth=(th['ks_slice']+th['chronology'])/2)
        normals = [float(x) for x in time_norms(mid,th['ks_slice_r'])]
        r, left = o['radius'], profile.center-profile.width
        rho, xi = map(float,eigen_sources(profile,r,0.))
        gpp = r*r+a*a+2*float(profile.jets(r)[0])/r*a*a
        density_floor = 3*r*(1+(r/a)**2)/(r**3-left**3)
        grid=np.linspace(left,r,1001)
        density_control=float(np.max(-eigen_sources(profile,grid,0.)[0]))
        assert gpp<0 and density_control>density_floor
        assert normals[0]>0>normals[1]
        by_model[key]=dict(profile=asdict(profile),thresholds=th,orbit=o,
                           between_thresholds_norms=normals,orbit_gphiphi=gpp,
                           at_orbit=dict(eight_pi_rho=rho,Xi=xi),
                           peak_negative_eight_pi_rho_strict_floor=density_floor,
                           sampled_negative_eight_pi_rho_lower_estimate=density_control)
        print(f"{key}: KS slicing {th['ks_slice']:.13g}, chronology {th['chronology']:.13g}; "
              f"local station delta tau={o['station_proper_shift']:.13g} M; "
              f"equatorial negative density floor={density_floor:.13g} M^-2",flush=True)
    incoming=inward_access(inner,4.)
    returned=exterior_return(outer,4.)
    assert abs(incoming['norm_residual'])<1e-9
    assert returned['station_proper_shift']<0 and returned['radial_norm_upper']<0
    assert max(abs(x['sharp_infimum']/A-1) for x in moment['quadrature'])<1e-12
    assert 1<moment['smooth'][-1]['ceiling']/A<1.011
    print(f"subinner arrival tau={incoming['elapsed_tau']:.13g} M; outward Kerr slab trapped",flush=True)
    print(f"horizonless r=4M: {returned['turns']} turns, "
          f"proper delta tau={returned['station_proper_shift']:.13g} M",flush=True)
    print(f"sharp ray floor={A:.13g} M^-2 at |cos theta|={ray['cos_theta']:.13g}; "
          f"finite smoothing ceiling={moment['smooth'][-1]['ceiling']:.13g} M^-2",flush=True)
    print(f"optical exposure floor at equator={moment['worst_optical_exposure_floor_at_equator']:.13g} M^-2",flush=True)
    result=dict(units='G=c=M=1',moment=moment,small_spin=scale,
                models=by_model,inward_access=incoming,exterior_return=returned,
                scope='stationary geometry and necessary classical stress only; no source law or common preparation')
    destination.write_bytes((json.dumps(result,indent=2,allow_nan=False)+'\n').encode('utf-8'))
    print('KERR_SCHILD_REPLAY_PASS',flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    main(parser.parse_args().output)
