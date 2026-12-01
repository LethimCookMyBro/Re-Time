"""Cartesian spinor shooting check independent of the main Prüfer transport."""
import math
import numpy as np

from dirac_loading import metric
from shell_front import bisect

grid = np.r_[np.arange(0,4,.025),np.linspace(4,3600,3001)]
edge_u = grid[::-1]


def coeff(x):
    f,k = metric(x)
    return np.c_[k/f,1/f,1/f**2]


def project(x,w,sign,trace=False):
    coeffs = coeff(x)
    mid = coeff((x[1:]+x[:-1])/2)
    a,b,e = coeffs[0]
    e *= w
    eigen = sign*math.sqrt(a*a+b*b-e*e)
    u,v = a-e,b+eigen
    size = math.hypot(u,v)
    u,v = u/size,v/size
    log_amp = 0.
    path = [(u,v,0.)] if trace else None
    def slope(z,u,v):
        a,b,e = z
        return -b*u+(a-w*e)*v,(a+w*e)*u+b*v
    for h,l,m,r in zip(np.diff(x),coeffs[:-1],mid,coeffs[1:]):
        j,k = slope(l,u,v)
        b,c = slope(m,u+h*j/2,v+h*k/2)
        d,e = slope(m,u+h*b/2,v+h*c/2)
        f,g = slope(r,u+h*d,v+h*e)
        u += h*(j+2*b+2*d+f)/6
        v += h*(k+2*c+2*e+g)/6
        size = math.hypot(u,v)
        u,v = u/size,v/size
        if trace:
            log_amp += math.log(size)
            path.append((u,v,log_amp))
    return np.asarray(path) if trace else (u,v)


def det(w):
    x,y = project(-edge_u,w,1),project(edge_u,w,-1)
    return x[0]*y[1]-x[1]*y[0]


w = bisect(det,111.75,112.)
left,right = project(-edge_u,w,1,True),project(edge_u,w,-1,True)
u,v,left_s = left[:-1].T
t,z,right_s = right[::-1].T
ds = np.r_[u*u-v*v,t*t-z*z]
ps = 2*np.r_[u*v,t*z]
s = np.r_[left_s-left[-1,2],right_s-right[-1,2]]
xx = np.r_[-edge_u[:-1],grid]
f,ir = metric(xx)
S = np.exp(2*(s-max(s)))
A = np.trapezoid(S*(2*w/f**4*ir**2+ds/f**3*ir**3+ps/f**3*ir**2),xx)/np.trapezoid(S/f**2,xx)
assert abs(w-111.8833433)<1e-5 and abs(A+3.59015)<3e-4
print(f"Cartesian spinor match: omega={w:.10f}; determinant={det(w):+.3g}; normalized Eq.113 ANEC={A:.9f}")
