"""Independent algebra checks for the thin-pulse coefficients."""
from sympy import Matrix, cos, diff, simplify, sin, symbols

u,v,w,p,o,h=symbols('u v w p o h',real=True)
A=Matrix([[u,v],[v,-u]])
e2=Matrix([0,1])
assert simplify((A*e2).dot(A*e2)-(A*A).trace()/2)==0
C=Matrix([[cos(p),sin(p)],[sin(p),-cos(p)]])
assert simplify((C*C).trace()-2)==0
assert simplify((C*diff(C,p)).trace())==0
H=w*C+o*u*diff(C,p)
assert simplify((H*H).trace()-2*(w*w+o*o*u*u))==0
assert simplify((H*u*diff(C,p)).trace()-2*o*u*u)==0
E0,E1,eta=symbols('E0 E1 eta',positive=True)
D=E0/4
I=eta**2*E1/(8*h)
assert simplify(2*h*D*I-eta**2*E0*E1/16)==0
print('PASS: trace-free projection norm, independent helical focusing and flux, thin action/charge coefficient.')
