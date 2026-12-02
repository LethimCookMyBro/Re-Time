"""Algebra checks of joint PV contact, canonical stress, and the loaded-horizon gate."""
from sympy import Matrix, cosh, diff, simplify, sinh, symbols

a,c,l=symbols("a c l",positive=True)
b=a+c-l
p=l*(2*c-l)/(2*b*a)
q=l*(2*a+2*c-l)/(2*c*a)
assert simplify(((2-p)/p)/((2-q)/q)-((2*a+2*c-l)/(2*c-l))**2)==0

wtt,wrr,lap,Ht,Hr=symbols("w_tt w_rr laplacian H_t H_r")
box=lap-wtt
Hp=(Ht-Hr-box/4)/2
T=Matrix((lap/4-Ht,(wrr-box)/4-Hr,((lap-wrr)/2-box)/4-Hp))
assert simplify(Matrix((-1,1,2)).dot(T)+box/2)==0
print("Combined PV contact and orthonormal canonical trace checked.")

r,m,n,d,Q=symbols("r m n d Q",positive=True)
F=((r-m)**2-d**2)/(r*r+n*n)
plus,minus=m+d,m-d
rp,rm=plus**2+n*n,minus**2+n*n
assert simplify(1+rp/(2*d*(r-plus))-rm/(2*d*(r-minus))-1/F)==0

C,s=symbols("C s",real=True)
sigma=r*r+n*n
g=Matrix(((-F,-1,0,F*C),(-1,0,0,C),(0,0,sigma,0),(F*C,C,0,sigma*s**2-F*C*C)))
k=Matrix((1,0,0,0))
assert simplify(g.det()+sigma**2*s**2)==0
assert (g*k).subs(r,plus).applyfunc(simplify)==Matrix((0,-1,0,0))
assert simplify(g.inv()[1,1]-F)==0
# (dA)_{v r}=-Phi'; the angular term does not enter i_K F_M.
Phi=Q*r/sigma
i_kF=Matrix((0,-diff(Phi,r),0,0))
assert (i_kF-diff(Phi,r)*(g*k)).subs(r,plus).applyfunc(simplify)==Matrix.zeros(4,1)
assert simplify(diff(Phi,r)**2+(2*n*Phi/sigma)**2-Q**2/sigma**2)==0
chi,h=symbols("chi h",real=True)
from sympy import exp
assert simplify(h*(cosh(chi)-sinh(chi))**2-h*exp(-2*chi))==0
print("Exact Brill radial primitive, regular one-sided horizon, Maxwell saturation, and finite-rest-core contraction checked.")
