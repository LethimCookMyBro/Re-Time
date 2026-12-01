"""Pilot for an eternal Galileon ring: exact massless spectral control."""
import math

import numpy as np

from fgm_precursor_gate import rk4
from shell_front import bisect


def monodromy(amp, mix, kappa, k_perp, steps):
    mat=np.array([[1.,mix],[mix,0.]])
    I=np.eye(2)
    dx=2*math.pi/steps
    def flow(u,y):
        return 1j*(kappa*amp*math.cos(u)*mat-(k_perp**2/(4*kappa))*I)@y
    y=I.astype(complex)
    for i in range(steps):
        y=rk4(flow,i*dx,y,dx)
    exact=np.exp(-1j*k_perp**2*2*math.pi/(4*kappa))*I
    return float(np.max(abs(y-exact)))


def ideal_relay(amp,mix):
    """One winding with imposed perfect conversion, not driven field response."""
    lo,hi=np.linalg.eigvalsh([[1.,mix],[mix,0.]])
    L=2*math.pi
    # Integral of min(lo*f'',hi*f'',0) from u=0 to u, in [0,2L].
    ends=(math.pi/2,3*math.pi/2,5*math.pi/2,7*math.pi/2,2*L)
    def integrated(u):
        start=out=0.
        for i,end in enumerate(ends):
            stop=min(end,u)
            out+=(lo if i%2==0 else hi)*(math.sin(stop)-math.sin(start))
            if u<=end:
                break
            start=end
        return amp*out
    u=bisect(lambda u:u-integrated(u)-2*L,0.,2*L)
    return u-L


if __name__=="__main__":
    mix=.3
    threshold=math.pi/math.sqrt(1+4*mix*mix)
    for a in (2.,threshold,3.5):
        print(f"ideal converter amp={a:.12g}: delta t/L={ideal_relay(a,mix)/(2*math.pi):+.12g}")
    assert ideal_relay(2.,mix)>0 and abs(ideal_relay(threshold,mix))<1e-12 and ideal_relay(3.5,mix)<0
    for kappa in (1.3,2.7):
        a=monodromy(3.5,mix,kappa,.9,4000)
        b=monodromy(3.5,mix,kappa,.9,8000)
        assert b<1e-8 and b<a/8
        print(f"kappa={kappa}: |U-exact| max, 4000/8000 = {a:.6g}, {b:.6g}")
