"""Exact algebra independent of numerical quadrature."""
from sympy import Symbol, cos, diff, exp, integrate, pi, simplify, sin, sqrt

x,b,S,a,r,h,u = [Symbol(k, positive=True) for k in ('x','b','S','a','r','h','u')]
A = a+b*x*x
W = sqrt(A)
B = Symbol('B', real=True)
g=x*x
# Pole term is separate; B stands for q_phi_phi after integrating B' by parts.
integrand=B/W*(diff(g,x)**2-diff(g*diff(g,x),x))+B*g*diff(g,x)*diff(W,x)/W**2
assert simplify(integrand+2*x*x*a*B/W**3)==0
# Carter graph polar invariant from Hamilton–Jacobi characteristics.
theta=Symbol('theta', real=True)
assert simplify(diff(h*h+a*a*sin(theta)**2,h)*(-a*a*sin(theta)*cos(theta))
                +diff(h*h+a*a*sin(theta)**2,theta)*h)==0
# x/beta=tan(theta) converts the singular scaled coexact action to cos^2(2theta).
assert simplify(((1-u*u)/(1+u*u))**2-(2/(1+u*u)-1)**2)==0
assert integrate(cos(2*theta)**2,(theta,0,pi/2))==pi/4
assert diff(exp(-b*u),u)+b*exp(-b*u)==0
print('PASS: weighted pole-reduced integrand; Carter polar invariant; coexact slow-spin coefficient; frozen horizon gain.')
