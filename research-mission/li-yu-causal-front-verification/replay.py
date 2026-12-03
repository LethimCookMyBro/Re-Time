"""Reproduce optical provenance at named clocks and a forward same-clock control."""
from argparse import ArgumentParser
import json
from math import pi
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from kerr_packet_gate import Kerr,gauss
from li_yu_causal_front import front_labels,polar_jacobian_floor,station_front


def main(path):
    cases=[]
    for name,a,r0,r,clock in (
        ('Schwarzschild',0.,3.,4.,'static'),
        ('small-spin analogue',.05,3.,4.,'static'),
        ('large-spin comparison',.94,1.5,5.,'static'),
        ('near-extremal stress-test',.9999,1.021,2.7,'zamo'),
    ):
        label=np.linspace(0,pi/2,93)
        sample=front_labels(a,r0,r,label,steps=256)
        angle=[station_front(a,r0,r,x,steps=256,clock=clock) for x in (0.,pi/6,pi/4,pi/3,pi/2)]
        numerical=float(min(sample['polar_jac']))
        lower=polar_jacobian_floor(a,r0)
        spread=float(sample['advance_from_pole'][-1])
        hi=a*a/2*(1/r0-1/r)
        lo=float(gauss(lambda x:a*a/(2*(x*x+a*a)),r0,r))
        if not (numerical+1e-13>=lower and lo-1e-12<=spread<=hi+1e-12):
            raise ArithmeticError('analytic shadow bounds did not contain replay')
        print(f'{name}: equatorial front t={angle[-1]["t"]:.12g} M, '
              f'clock tau={angle[-1]["tau"]:.12g} M; polar delay={spread:.12g} M, '
              f'min J={numerical:.12g} (lower {lower:.12g})',flush=True)
        cases.append(dict(name=name,a=a,r_cut=r0,r_station=r,angle=angle,
                         pole_equator_t_spread=spread,spread_lower=lo,spread_upper=hi,
                         smallest_sampled_jacobian=numerical,uniform_jacobian_lower=lower))

    k=Kerr(.05)
    r0,rs,rm,eta=3.,4.,4.2,1.1
    front=cases[1]['angle'][-1]
    send=.4*front['t']
    elapsed=2*eta*float(gauss(lambda x:x/np.sqrt(k.delta(x)*(1-2/x)),rs,rm))
    ret=send+elapsed
    assert 0<send<ret<front['t']
    scale=np.sqrt(1-2/rs)
    forward=dict(r_cut=r0,r_station=rs,r_turn=rm,eta=eta,send_t=send,
                 return_t=ret,return_proper_after_send=elapsed*scale,
                 before_front_margin_proper=(front['t']-ret)*scale)
    print(f'forward same-clock control: return-send={forward["return_proper_after_send"]:.12g} M; '
          f'until Kerr-subset front at return={forward["before_front_margin_proper"]:.12g} M',flush=True)
    target=dict(cases=cases,forward_itinerary=forward,
                note='Kerr reference optical front from canonical exterior Cauchy subset, not chronology onset; no sourced signal simulation.')
    path.write_bytes((json.dumps(target,indent=2,allow_nan=False)+'\n').encode('utf-8'))
    print('LI_YU_CAUSAL_FRONT_REPLAY_PASS',flush=True)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--output',required=True,type=Path)
    main(p.parse_args().output)
