"""Independent determinant-one and weighted-bound algebra."""
from sympy import Matrix, diff, exp, integrate, simplify, symbols, Rational

h,b,hp,bp,t = symbols('h b hp bp t',positive=True)
c=Matrix([[1/h+h*b*b,h*b],[h*b,h]])
cp=c.diff(h)*hp+c.diff(b)*bp
J=c.inv()*cp
assert simplify(J[0,1]-h*h*bp)==0
assert simplify((J*J).trace()/8-((hp/h)**2+(h*bp)**2)/4)==0
x,k=symbols('x k',real=True)
assert simplify((Matrix([[x,k],[k,-x]])**2).trace()/2-x*x-k*k)==0
assert integrate(10*t*exp(t),(t,0,1))==10
f=t-Rational(7,4)*t*t
assert diff(f,t).subs(t,Rational(2,7))==0 and f.subs(t,Rational(2,7))==Rational(1,7)
print('PASS: moving-base axial drift and focusing norm; tracefree action; analytic weights 10 and exp(1/7).')
