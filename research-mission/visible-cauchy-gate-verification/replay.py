"""Reproduce the exposed Cauchy boundary and the two late same-clock routes."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from visible_cauchy_gate import Intake,preloaded_shift,regular_echo,slit_echo,visible_front


def main(path):
    p=Intake()
    z=[visible_front(p,eps=.1,steps=n) for n in (384,768,1536)]
    f=visible_front(p,eps=.05,steps=3072)
    assert z[-1]['rk_seed_v_interval'][0]<f['v_hit']<z[-1]['rk_seed_v_interval'][1]
    z0=regular_echo(p,f,.8)
    z1=slit_echo(p,f)
    shift=preloaded_shift(p,steps=3072)
    assert 0<z0['send_after_front_proper'] and z0['return_after_send_proper']>0
    assert z1['entire_bank_late_and_outside_old_domain'] and z1['read_after_front_proper']>0
    assert z1['sharp_station_infimum_proper']<z1['return_minus_send_proper']<0
    assert shift['cut_proper_difference']>shift['lower_cut_proper_difference']>0
    print(f'visible H+: r(1)={f["r_at_v1"]:.13g} L; R=1 hit v={f["v_hit"]:.13g} L, tau={f["tau_hit"]:.13g} L')
    print(f'uncut echo: return-send={z0["return_after_send_proper"]:.13g} L (post-D+)')
    print(f'imposed banks: tau_read-tau_send={z1["return_minus_send_proper"]:.13g} L; '
          f'station infimum {z1["sharp_station_infimum_proper"]:.13g} L; '
          f'read after D+ exit by {z1["read_after_front_proper"]:.13g} L')
    print(f'changed initial annulus: delta tau_H={shift["cut_proper_difference"]:.13g} L; '
          f'proven floor {shift["lower_cut_proper_difference"]:.13g} L')
    res=dict(units='G=c=1, L = intake advanced-time duration',final_mass=p.final,front=f,
             seed_and_refinement=z,uncut=z0,slit=z1,preloaded=shift,
             scope='exact Einstein-null-dust comparator; topology imposed after D+, not a selected extension or bit experiment')
    path.write_bytes((json.dumps(res,indent=2,allow_nan=False)+'\n').encode('utf-8'))
    print('VISIBLE_CAUCHY_GATE_REPLAY_PASS')


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--output',required=True,type=Path)
    main(parser.parse_args().output)
