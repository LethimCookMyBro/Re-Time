"""Algebra cross-checks separate from numerical quadrature and fit."""
from sympy import Matrix, cos, cosh, diff, eye, pi, simplify, sin, sinh, symbols

r,a,x=symbols('r a x',positive=True)
S=r*r+a*a
sigma=r*r+a*a*x*x
d=r*r-2*r+a*a
A=S*S-a*a*d*(1-x*x)
assert simplify(A-(r**4+a*a*(1+x*x)*r*r+2*a*a*(1-x*x)*r+a**4*x*x))==0
assert simplify(diff(A,r)/sigma-(2*S*(1+r)/sigma-2*(1-r)))==0
assert simplify(diff(S*x*(1-x*x)/sigma,x)+2-(1-x*x)*(
    S*(r*r-a*a*x*x)/sigma**2+2*r*r/sigma))==0
f,fp,z=symbols('f fp z',real=True)
Hn=(1+z)**4*f
Hs=(1-z)**4*f
transport=((1-z*z)*(diff(Hn-Hs,z)+((1+z)**4-(1-z)**4)*fp)/2+(1-z)*Hn+(1+z)*Hs)
assert simplify(transport-(1-z*z)*(4*z*(1+z*z)*fp+6*(1+3*z*z)*f))==0

# Moving diagonal reference inside one pure rotating harmonic: Fourier mode 2 of
# the optical shear does not vanish unless the diagonal motion or the pulse is zero.
p,v,u,b=symbols('p v u b',real=True)
C=Matrix([[cos(p),sin(p)],[sin(p),-cos(p)]])
T=Matrix([[-1,0],[0,1]])
G=cosh(v)*eye(2)+sinh(v)*C
Gi=cosh(v)*eye(2)-sinh(v)*C
j=Gi*(u*diff(G,v)+r*diff(G,p)+b*(T*G+G*T)/2)
energy=[]
for angle in (0,pi,pi/2,3*pi/2):
    q=j.subs(p,angle)
    energy.append(simplify((q*q).trace()/8))
assert simplify(energy[0]+energy[1]-energy[2]-energy[3]+b*b*sinh(v)**2/2)==0
print('PASS: exact Kerr expansion primitive and Komar profile; signed transfer operator; moving-reference second harmonic.')
