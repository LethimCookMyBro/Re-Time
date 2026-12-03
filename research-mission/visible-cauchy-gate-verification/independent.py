"""Independently approach the earliest outgoing tip ray from finite Minkowski seeds."""
from math import exp
from pathlib import Path
import sys

from scipy.integrate import solve_ivp

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from visible_cauchy_gate import Intake,visible_front


def main():
    for a in (-.02,0.,.02):
        p=Intake(.025,a)
        r0=visible_front(p,eps=.04,steps=4000)['r_at_v1']
        values=[]
        for rho in (1e-3,1e-5,1e-7,1e-9):
            sol=solve_ivp(lambda v,r:[.5-p.mass(v)/r[0]],(0.,1.),[rho],
                          method='DOP853',rtol=3e-13,atol=3e-14,max_step=.016)
            assert sol.success,sol.message
            delta=float(sol.y[0,-1])-r0
            assert rho-2e-12<delta<rho*exp(32*p.final)+2e-12
            values.append(delta)
        assert all(a>b>0 for a,b in zip(values,values[1:]))
        print(f'shift {a:+.3g}: center seed excess = '+', '.join(f'{x:.12g}' for x in values))
    print('VISIBLE_CAUCHY_INDEPENDENT_ORACLE_PASS')


if __name__=='__main__':
    main()
