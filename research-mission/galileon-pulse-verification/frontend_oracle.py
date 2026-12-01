"""Outward interval Euler certificate for the compact source's lift gate."""
import math
from dataclasses import dataclass


def rounded(lo, hi):
    return Interval(math.nextafter(lo,-math.inf),math.nextafter(hi,math.inf))


@dataclass(frozen=True, slots=True)
class Interval:
    lo: float
    hi: float

    def __add__(a,b):
        return rounded(a.lo+b.lo,a.hi+b.hi)

    def __neg__(a):
        return Interval(-a.hi,-a.lo)

    def __sub__(a,b):
        return a+-b

    def __mul__(a,b):
        p = a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi
        return rounded(min(p),max(p))

    def __truediv__(a,b):
        assert b.lo>0
        return a*rounded(1/b.hi,1/b.lo)

    def sqrt(a):
        assert a.lo>0
        q = rounded(math.sqrt(a.lo),math.sqrt(a.hi))
        assert (point(q.lo)*point(q.lo)).hi<=a.lo
        assert (point(q.hi)*point(q.hi)).lo>=a.hi
        return q


def point(n):
    return Interval(n,n)


def decimal(n):
    # Inputs with a non-binary decimal representation are rounded outward.
    return rounded(float(n),float(n))


PI = Interval(3.141592653589793,3.141592653589794)
HALF_PI = PI/point(2)
L = point(2)*PI
root = decimal("1.36").sqrt()
modes = tuple((point(1)+r)/point(2) for r in (root,-root))
eps = Interval(-1e-17,1e-17)


def trig(xx):
    q = round((xx.lo+xx.hi)/math.pi)
    r = xx-point(q)*HALF_PI
    assert max(abs(r.lo),abs(r.hi))<=.8
    r2 = -(r*r)
    s, c = r, point(1)
    u, v = s, c
    for j in range(1,9):
        u = (u*r2)/point((2*j)*(2*j+1))
        v = (v*r2)/point((2*j-1)*(2*j))
        s, c = s+u,c+v
    s,c = s+eps,c+eps  # sine degree 17, cosine degree 16
    return ((s,c),(c,-s),(-s,-c),(-c,s))[q%4]


def sector(t, s, c, lam):
    z = t/point(80)
    assert z.lo>0 and z.hi<1
    one = point(1)
    z2 = z*z
    a = (point(3.5)*z2*z)*(point(10)+z*(point(-15)+point(6)*z))
    ad = point(1.3125)*z2*(one-z)*(one-z)
    add = decimal(".0328125")*z*(one-z)*(one-point(2)*z)
    p = one+lam*a*c
    q = one-lam*ad*s
    return p/(q+(q*q+lam*add*c*p).sqrt())


def minimum(xs):
    return Interval(min(x.lo for x in xs),min(x.hi for x in xs))


def discrepancy(td, n, steps=65536, one_switch=False):
    # At sigma=49.90, x=1.20 starts a comparison ray ahead of the entire source.
    # Even at left speed -5 it remains x>0.06 until the last launch sigma=50.09.
    if not one_switch:
        t, x = decimal("49.955"), decimal(".06")
    else:
        t, x = point(49), decimal("1.20")
    start = t+x-point(8)*L
    span = td+point(n-8)*L-start
    h = span/point(steps)
    sf,cf = trig(h)
    exact,last = [t,t],[t,t]
    for i in range(steps):
        if i%512==0:
            s,c = trig(start+point(i)*h)
        if one_switch:
            # A change at the end of this cell is the other unswitched state.
            exact = [x+h*sector(x,s,c,lam) for x,lam in zip(exact,modes)]
            carry = [x+h*sector(x,s,c,lam) for x,lam in zip(last,modes)]
            last = [minimum((carry[k],exact[1-k])) for k in (0,1)]
        else:
            t = t+h*minimum([sector(t,s,c,lam) for lam in modes])
        s,c = s*cf+c*sf,c*cf-s*sf
    # (1.18/.057)(exp(.057 span)-1) is below these integers
    # on the listed phase windows; use conservative bounds, not math.exp.
    max_span, factor = {1:(6.5,10),2:(13.1,24),3:(19.5,45)}[n]
    if one_switch:
        max_span,factor = 6.7,22  # <13h truncation + <9h rounding switch phase
        t = minimum(last)
    assert span.hi<max_span
    err = (point(factor)*h).hi
    return t-td+Interval(-err,err)


if __name__=="__main__":
    for n,clock,sign in ((1,"50.19",1),(1,"50.20",-1),(2,"50.43",1),(3,"50.55",1)):
        v = discrepancy(decimal(clock),n)
        assert v.lo>0 if sign==1 else v.hi<0, v
        print(f"n={n}, t={clock}: phase discrepancy [{v.lo:+.9g}, {v.hi:+.9g}]",flush=True)

    v = discrepancy(decimal("50.55"),1,one_switch=True)
    assert v.lo>0,v
    print(f"at most one conversion: virtual-ray discrepancy [{v.lo:+.9g}, {v.hi:+.9g}]",flush=True)
