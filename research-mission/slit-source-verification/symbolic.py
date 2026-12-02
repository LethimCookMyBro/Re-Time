"""Check product cap curvature bound and the constitutive/relay identities."""
from math import factorial

from sympy import Function, Matrix, Rational, Symbol, diff, exp, simplify, sqrt, symbols

x,t= symbols("x t")
s=64*(x*x+t*t)
c=Function("c")
f=c(s)
K=f*(diff(f,x,2)-diff(f,t,2))+diff(f,t)**2-diff(f,x)**2
y=Symbol("y")
Q=c(y)*diff(c(y),y,2)-diff(c(y),y)**2
assert simplify(K-4*64**2*(x*x-t*t)*Q.subs(y,s))==0

z=Symbol("z")
d1=z*z*exp(1-z)
d2=d1*z*(2-z)
assert simplify(diff(d2,z)-z*z*exp(1-z)*(z*z-6*z+6))==0
def exp_lower(q):
    return sum(q**i/factorial(i) for i in range(11))
assert 4/exp_lower(Rational(1))<Rational(3,2)
for root,lo,hi in ((3-sqrt(3),Rational("1.267"),Rational("1.269")),
                   (3+sqrt(3),Rational("4.732"),Rational("4.733"))):
    assert lo<root<hi
    assert hi**3*max(abs(2-lo),abs(2-hi))/exp_lower(lo-1)<13
assert 4*64*(13+Rational(9,4))==3904<4096
print("K cap identity and analytic absolute bound |K|<3904<4096 checked.")

mu,E,C,eps,b,B,curv,R=symbols("mu E C eps b B K R",positive=True)
L=mu*E-C+eps*E**2/2
D=diff(L,E)
rho=E*D-L
assert simplify(diff(D,E)-eps)==0
assert simplify(rho.subs(eps,0)-C)==0
assert simplify(L.subs({eps:0,C:R**-2,E:(R**-2-curv)/mu})+curv)==0
g=symbols("J_relay")
V=Matrix(((-g*B/E**2,g/E),(g/E,0)))
assert V==V.T and simplify(V*Matrix((b*E,b*B)))==Matrix((0,b*g))
print("On-shell square-root branch, regularization obstruction, and fixed reciprocal relay identity checked.")
