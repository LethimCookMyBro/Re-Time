"""Independent integer-state graph and selection-bound oracle."""
from fractions import Fraction
from itertools import product
import math

import numpy as np


def b(s,k):
    return (s>>(2-k))&1


# Direct truth table for W, integer labels ABC; independent of process_clock.
W = (0,4,1,1,2,4,2,0)
profiles = tuple(product(range(4),repeat=3))  # f(0),f(1) in the high/low bit.


def steps(fs,s):
    output = sum(((f>>(1-b(s,k)))&1)<<(2-k) for k,f in enumerate(fs))
    target = W[output]
    return tuple(s^((b(s,k)^b(target,k))<<(2-k)) for k in range(3))


cores = []
for fs in profiles:
    adjacency = {s:set(steps(fs,s))-{s} for s in range(8)}
    assert sum(not edges for edges in adjacency.values())==1
    left = set(range(8))
    while sinks := {s for s in left if not adjacency[s]&left}:
        left -= sinks
    if left:
        cores.append(fs)
assert cores==[(1,1,1),(2,2,2)],cores
print("Independent integer-state graph: 62 acyclic profiles; feedback cores III and NNN.")

for code,turn in ((1,1),(2,-1)):
    fs = (code,)*3
    lam = (.3,1.7,.9)
    q = np.zeros((7,7))
    for start in range(1,8):
        for k,target in enumerate(steps(fs,start)):
            if target!=start:
                q[start-1,start-1] -= lam[k]
                if target:
                    q[start-1,target-1] += lam[k]
    for s in (.05,.8,2.):
        expected = (s+sum(lam))*(math.prod((s+lam[i]+lam[(i+turn)%3])*(s+lam[i])
                                          for i in range(3))-math.prod(lam)**2)
        np.testing.assert_allclose(np.linalg.det(s*np.eye(7)-q),expected,rtol=3e-15)
print("Unequal-rate full transient determinant: both orientations match the analytic polynomial.")

# Exact sharp selection controls on equally probable sealed records.
for k0,k1 in ((2,2),(3,3),(3,4),(4,4)):
    max_tv = Fraction()
    options = tuple(product((0,1),repeat=4))
    for a,c in product(options,repeat=2):
        if sum(a)!=k0 or sum(c)!=k1:
            continue
        tv = sum(abs(Fraction(x,k0)-Fraction(y,k1)) for x,y in zip(a,c))/2
        max_tv = max(max_tv,tv)
    assert max_tv==min(1,Fraction(4-min(k0,k1),max(k0,k1)))
    print("Future selection rate pair",Fraction(k0,4),Fraction(k1,4),"max TV",max_tv)
