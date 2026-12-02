"""Analytic necessary bound, Gott route scale, and ample-density contraction constants."""
from sympy import Rational, diff, simplify, sqrt, symbols

y,d,m=symbols("y d m",positive=True)
needed=y*(m*m+y)/(m*m*(y-d*d))
ymin=d*d+d*sqrt(d*d+m*m)
alpha=(d+sqrt(d*d+m*m))/m
assert simplify(diff(needed,y)- (y*y-2*d*d*y-d*d*m*m)/(m*m*(y-d*d)**2))==0
assert simplify(needed.subs(y,ymin)-alpha*alpha)==0
assert simplify(2*alpha*d/(alpha**2-1)-m)==0

a=symbols("a",positive=True)
x=d*a/(a*a-1)
r=a*x-d/2
assert simplify(r/x-(a*a+1)/(2*a))==0
assert simplify(r-x-d*(a-1)/(2*(a+1)))==0

# Banach proof's disk inverse, Poisson and Wiener-log bounds.
R=Rational(1,12)
eta=2*R/(1-R)
poisson_lip=2/(1-R)**2/9
assert eta==Rational(2,11)
assert eta/(1-eta)<Rational(1,4)
assert poisson_lip/(1-eta)**2==Rational(32,81)<1
print("Finite flux/centroid bound minimum, symmetric route scale, and contraction constants checked.")
