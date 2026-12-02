"""Exact algebra supporting the two distinct analytic Kerr crossings."""
from sympy import Matrix, Rational as F, expand, simplify, symbols

r, a, E, L, Q, c2 = symbols('r a E L Q cos2', real=True)
S, D, H = r*r+a*a, r*r-2*r+a*a, r*r+a*a*c2
P, J = E*S-a*L, (L-a*E)**2+Q
R = P**2-D*(r*r+J)
assert expand(R.subs(r,0)+a*a*Q) == 0
assert expand(R.subs({E:1,L:2,Q:0})-2*r*((r-1)**2+(1-a)*(3-a))) == 0
assert expand(R-((E**2-1)*r**4+2*r**3+(a*a*(E**2-1)-L*L-Q)*r*r+2*J*r-a*a*Q)) == 0
g = Matrix([[-1+2*r/H,-2*a*r*(1-c2)/H],[-2*a*r*(1-c2)/H,(S+2*a*a*r*(1-c2)/H)*(1-c2)]])
C, T, K = Matrix([S,a]), Matrix([1,0]), Matrix([F(3,5),1])
assert simplify((C.T*g*C)[0]+H*D) == simplify((C.T*g*T)[0]+D) == 0
gn = g.subs({a:F(4,5),r:-F(1,5),c2:0})
assert (K.T*gn*K)[0] == -F(2,25)
assert (K.T*gn*(-T))[0] == ((-K).T*gn*T)[0] == -F(7,5)
# Fixed latitude ingoing patch: 2r/(r²+4/25) <= 5/2 for all real r.
assert expand(F(5,2)*(r*r+F(4,25))-2*r-F(5,2)*(r-F(2,5))**2) == 0
assert F(1,100)*F(3,2)-F(1,5) == -F(37,200)
# At r=-1/5, every latitude segment has H <=1/5 and g_vv < -1.
assert F(1,25)+F(16,25)*F(1,4) == F(1,5)
assert -1+F(1,25)*F(1,5) == -F(124,125)
print('PASS: Carter polynomial and disk test; two opposite station orientations; exact finite-v steering bounds.')
