"""Unconditioned finite-band reception in the open-test exterior, not a signal front."""
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'chronos/chronos_next_drive'))
from magnetic_return import prepare,solve


def pulse(q,m,n,nx,rcap,far,nn):
    model=prepare(q,m,n,nx,4.,rcap,6.,far)
    x,w=np.polynomial.legendre.leggauss(nn)
    # Two spectral intervals for the same differentiable input; no postselection.
    par=np.linspace(.17,.97,3);sep=np.diff(par)/2
    omega=(par[:-1,None]+sep[:,None]*(1+x)).ravel()
    w=(sep[:,None]*w).ravel()
    env=np.sin(math.pi*(omega-.17)/.8)**4
    normal=float(w@(env*env));norm=math.sqrt(normal);env/=norm
    points=[solve(model,om) for om in omega]
    t=np.array([complex(*r["amplitude"]) for r in points])
    P=float(w@(abs(env*t)**2))
    L=float(w@((env**2)*np.array([r["far_absorption"] for r in points])))
    assert abs(P+L-1)<2e-10
    # Continuous finite-band packet: temporal tails at all times. Peaks are not fronts.
    tm=np.linspace(-12,35,1201)
    basis=np.exp(-1j*tm[:,None]*omega)/math.sqrt(2*math.pi)
    inp=abs(basis@(w*env))**2
    out=abs(basis@(w*env*t))**2
    main=int(np.argmax(out))
    return dict(q=q,m=m,n=model['n'],nx=model['nx'],r_cap=rcap,order_per_panel=nn,band_over_d_unit=[.17,.97],
                omega=omega.tolist(),spectrum_power=(abs(t)**2).tolist(),
                integrated_received_flux=P,integrated_numerical_absorption=L,
                input_display_peak=float(tm[np.argmax(inp)]),output_display_peak=float(tm[main]),
                output_power_not_rescaled=float(out[main]))


if __name__=='__main__':
    rows=[pulse(16,m,n,nx,r,far,k) for m in (3.5,8.5) for n,nx,r,far,k in
          [(72,320,8,12 if m<4 else 0,8),(96,416,12,18 if m<4 else 0,12)]]
    assert abs(rows[3]['integrated_received_flux']-1)<2e-8
    assert abs(rows[0]['integrated_received_flux']-rows[1]['integrated_received_flux'])<.12
    doc=dict(support="Fixed leading test field, unit source LLL with exactly the stated band, total flux over all times; no window/heralding selection. Numerical absorption is not a measured o(1) continuum error. FFT tails are not a retarded causal front.",rows=rows)
    (HERE/'packet-results.json').write_bytes((json.dumps(doc,indent=2,allow_nan=False)+'\n').encode())
    print([(r['m'],r['r_cap'],r['integrated_received_flux'],r['output_display_peak']) for r in rows])
