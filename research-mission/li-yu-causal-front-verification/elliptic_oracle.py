"""Independent closed elliptic angular solution and adaptive time integral."""
from math import atan2, cos, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import ellipj

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from li_yu_causal_front import front_labels


def oracle(a,r0,r,b):
    # Use direct Carter potentials, not the ingoing atlas or BL pole-time code.
    s0,c0=sin(b),cos(b)
    m=s0*s0
    def potential(x):
        S=x*x+a*a
        delta=x*x-2*x+a*a
        return S,sqrt(S*S-a*a*delta*m)
    def angle(x):
        phase=quad(lambda y:a/potential(y)[1],r0,x,epsabs=2e-13,epsrel=2e-13)[0]
        sn,cn,dn,_=ellipj(phase,m)
        return atan2(s0*cn,c0),-a*s0*c0*sn/dn
    def advance(x):
        S,D=potential(x)
        p=angle(x)[1]
        return a*a*m/(S+D)-p*p/D
    value=quad(advance,r0,r,epsabs=2e-13,epsrel=2e-13)[0]
    return np.array((*angle(r),value))


def main():
    for a,r0,r in ((.05,3.,4.),(.87,2.04,10.),(.9999,1.021,30.)):
        b=np.linspace(0.,pi/2,15)
        expected=np.stack([oracle(a,r0,r,x) for x in b],axis=1)
        errors=[]
        for steps in (64,128,256):
            f=front_labels(a,r0,r,b,steps=steps)
            actual=np.stack([f['theta'],f['dt_dtheta'],f['advance_from_pole']])
            errors.append(float(np.max(np.abs(actual-expected))))
        print(f'a={a:.5g} cut={r0:.6g} station={r:.5g}: '
              'max absolute error (64,128,256) = '+', '.join(f'{x:.3g}' for x in errors))
        assert errors[-1]<2e-10 and errors[-1]<=errors[0]+1e-14
    print('ELLIPTIC_ORACLE_PASS')


if __name__=='__main__':
    main()
