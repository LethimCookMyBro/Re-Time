"""Independent finite differences of the exact manufactured precursor."""
import math

import numpy as np

from galileon_mass import first_conversion, ramp_bounds


duration,a_final,eta=80.,3.5,.3
s=math.hypot(1.,2*eta)
bound=ramp_bounds(a_final,eta,duration)
def P(t,x):
    z=min(1.,max(0.,t/duration))
    return -a_final*z**3*(10-15*z+6*z*z)*math.cos(t+x)

def d1(f,h):
    return (f(-2*h)-8*f(-h)+8*f(h)-f(2*h))/(12*h)

def d2(f,h):
    return (-f(-2*h)+16*f(-h)-30*f(0)+16*f(h)-f(2*h))/(12*h*h)

h=.001
err=0.
for t in (-1.,4.,22.,53.,77.,81.):
    z=min(1.,max(0.,t/duration))
    a=a_final*z**3*(10-15*z+6*z*z)
    a1=a_final*30*z*z*(1-z)**2/duration
    a2=a_final*60*z*(1-z)*(1-2*z)/duration**2
    for x in np.linspace(0,2*math.pi,25)[:-1]:
        u=t+x
        tt=d2(lambda h1:P(t+h1,x),h)
        xx=d2(lambda h1:P(t,x+h1),h)
        tx=d1(lambda h1:d1(lambda h2:P(t+h1,x+h2),h),h)
        box=xx-tt
        det=tt*xx-tx*tx
        ex_box=a2*math.cos(u)-2*a1*math.sin(u)
        ex_det=-a*a2*math.cos(u)**2-a1*a1*math.sin(u)**2
        err=max(err,abs(box-det-ex_box+ex_det),abs(eta*(det-ex_det)))
        for lam in ((1+s)/2,(1-s)/2):
            C=np.array([[-1-lam*xx,lam*tx],[lam*tx,1-lam*tt]])
            n=np.array([1.,.75])
            assert n@C@n<=bound["n_contraction_upper"]+1e-7
            assert 1+lam*box>=bound["transverse_lower"]-1e-7
            assert np.linalg.det(C)<=bound["det_upper"]+1e-7
assert err<5e-7
print(f"Independent manufactured source residual (144 events): {err:.8g}")

t,a,n=-1.3,3.5,1
L=2*math.pi
u=t+n*L
N=40000
nodes=u*(np.arange(N)+.5)/N
raw=t-n*L-(1+s)/2*a*math.sin(u)+s*a*np.sin(nodes)
fd=.4**2*eta*np.sum(np.maximum(raw,0.))*u/(16*s*N)
err=abs(fd-first_conversion(t,a,eta,.4)[n])
assert err<1e-10
print(f"Causal-volume convolution midpoint difference ({N} points): {err:.8g}")
