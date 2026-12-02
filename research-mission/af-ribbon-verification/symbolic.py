"""Independent exact identities used by the two-ribbon constraint construction."""
from sympy import Matrix, Rational, diff, eye, integrate, simplify, sqrt, symbols

r,s,C,mu,u=symbols('r s C mu u',positive=True)
px=(s*s+1-r*r)/2
assert simplify(integrate(s*s,(s,1-r,1+r))/(2*r)-(1+r*r/3))==0
assert simplify(integrate(px*px,(s,1-r,1+r))/(2*r)-(1-r*r/3+Rational(2,15)*r**4))==0
assert simplify(integrate((s-px)**2,(s,1-r,1+r))/(2*r)-Rational(2,15)*r**4)==0
assert simplify(mu/(mu**Rational(1,4)*u)**3-mu**Rational(1,4)/u**3)==0
assert simplify(mu**2/(mu**Rational(1,4)*u)**7-mu**Rational(1,4)/u**7)==0
w=C*(1+r*r)**(-Rational(1,4))
assert simplify(-diff(w,r,2)-2*diff(w,r)/r-C*(6+r*r)/(4*(1+r*r)**Rational(9,4)))==0

x=Matrix(symbols('x y z',real=True))
P=Matrix(symbols('px py pz',real=True))
R=sqrt(x.dot(x))
n=x/R
A=3/(2*R**2)*(P*n.T+n*P.T-(eye(3)-n*n.T)*n.dot(P))
assert simplify(A.trace())==0
for i in range(3):
    assert simplify(sum(diff(A[i,j],x[j]) for j in range(3)))==0
assert simplify((x*x.T+P*P.T).det())==0
assert Matrix.diag(-2*C,C,C).det()!=0
print("Exact aperture floor, amplitude rescaling, radial supersolution, vacuum York divergence and junction rank obstruction verified.")
