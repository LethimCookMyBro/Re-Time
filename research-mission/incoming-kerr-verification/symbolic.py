"""Independent exact identities used in the charge and cut calculations."""
from sympy import Matrix, cos, cosh, diff, simplify, sin, sinh, symbols

r,a,x,phase,z,D,Omega,m,rp=symbols('r a x phase z D Omega m rp',real=True)
S=r*r+a*a
Sigma=r*r+a*a*x*x
f=(1-x*x)*S*x/Sigma
komar=(1-x*x)*(S*(r*r-a*a*x*x)/Sigma**2+2*r*r/Sigma)
assert simplify(komar-2-diff(f,x))==0
assert simplify((1-x-f/2)-(1-x)**2*(r*r*(x+2)-a*a*x)/(2*Sigma))==0
U=Matrix([[cos(phase),sin(phase)],[sin(phase),-cos(phase)]])
I=Matrix.eye(2)
G=cosh(z)*I+sinh(z)*U
inv=cosh(z)*I-sinh(z)*U
A=inv*(diff(G,z)*D+diff(G,phase)*Omega)
B=inv*diff(G,phase)*m
assert simplify(G.det()-1)==0
assert simplify((A*A).trace()/2-D**2-Omega**2*sinh(z)**2)==0
assert simplify((A*B).trace()/2-Omega*m*sinh(z)**2)==0
print('PASS: signed Komar primitive and polar caps; determinant-one chiral metric and both shear trace identities.')
