"""Symbolic Ward, cone, energy and vacuum-variance checks for the radial pump."""
from itertools import product

from sympy import Function, Matrix, Rational, diff, diag, exp, integrate, oo, pi, simplify, symbols

V,Vd,w,g,X,Xd,boxX = symbols("V Vd w g X Xd boxX", real=True)
exchange_phi = -w*Vd/2
exchange_pump = boxX*Xd
assert simplify((exchange_phi+exchange_pump).subs({Vd:2*g*X*Xd,boxX:g*X*w})) == 0
print("Joint action Ward exchange cancels; pump equation requires the same renormalized Wick square.")

t,x,y,z = coords = symbols("t x y z", real=True)
r = symbols("r", positive=True)
f = Function("f")
psi = f(t-r)-f(t+r)
assert simplify(-diff(psi,t,2)+diff(psi,r,2)) == 0
F = Function("F")(t,x,y,z)
eta = diag(-1,1,1,1)
G = symbols("G", positive=True)
idx = range(4)
h = -8*pi*G*F*eta
Gam = {(a,b,c): eta[a,a]*(diff(h[a,b],coords[c])+diff(h[a,c],coords[b])-diff(h[b,c],coords[a]))/2
       for a,b,c in product(idx,repeat=3)}
R = {(a,b,c,d): eta[a,a]*(diff(Gam[a,d,b],coords[c])-diff(Gam[a,c,b],coords[d]))
     for a,b,c,d in product(idx,repeat=4)}
Ric = Matrix(4,4,lambda b,d: sum(eta[a,a]*R[a,b,a,d] for a in idx))
scalar = sum(eta[a,a]*Ric[a,a] for a in idx)
box = sum(eta[a,a]*diff(F,coords[a],2) for a in idx)
for a,b in product(idx,repeat=2):
    target = diff(F,coords[a],coords[b])-eta[a,b]*box
    assert simplify(Ric[a,b]-eta[a,b]*scalar/2-8*pi*G*target) == 0
    div = sum(eta[c,c]*diff(diff(F,coords[c],coords[b])-eta[c,b]*box,coords[c]) for c in idx)
    assert simplify(div) == 0
for a,b,c,d in product(idx,repeat=4):
    C = R[a,b,c,d] - (eta[a,c]*Ric[b,d]-eta[a,d]*Ric[b,c]-eta[b,c]*Ric[a,d]+eta[b,d]*Ric[a,c])/2
    C += scalar*(eta[a,c]*eta[b,d]-eta[a,d]*eta[b,c])/6
    assert simplify(C)==0
k = Matrix([1,1,0,0])
assert simplify((k.T*h*k)[0])==0
print("Free radial carrier, all 16 Einstein and 256 Weyl entries: order-g quantum metric is conformal.")

p,W,L,sigma = symbols("p W L sigma", positive=True)
# Two-particle density, angular k=(1,n) factor, and Gaussian detector vacuum noise.
u = symbols("u",real=True)
assert integrate((1-u)**2,(u,-1,1))/2 == Rational(4,3)
assert simplify(integrate(p**3*(W-p)**3,(p,0,W)) - W**7/140)==0
var = integrate(W**7*exp(-sigma**2*W**2),(W,0,oo))/(630*pi**4)
assert simplify(var-1/(210*pi**4*sigma**8))==0
assert simplify(pi*pi*L**4*integrate(W**4*exp(-2*L*W),(W,0,oo))/48 - pi*pi/(64*L))==0
print("Independent Lorentzian pair-energy integral and Gaussian-sampled vacuum null-stress variance checked.")

Q = Function("Q")(t,r)
rho = diff(Q,t)**2/2+diff(Q,r)**2/2
flux = -diff(Q,t)*diff(Q,r)
flat_eom = -diff(Q,t,2)+diff(Q,r,2)+2*diff(Q,r)/r
assert simplify(diff(r*r*rho,t)+diff(r*r*flux,r)+r*r*diff(Q,t)*flat_eom)==0
F = Function("F")(t,r)
rho = diff(F,r,2)+2*diff(F,r)/r
pr, pt = diff(F,t,2)-2*diff(F,r)/r, diff(F,t,2)-diff(F,r,2)-diff(F,r)/r
m = 4*pi*r*r*diff(F,r)
assert simplify(diff(m,r)-4*pi*r*r*rho)==0
assert simplify(2*G*m/r**3-8*pi*G*(rho-pr+pt)/3)==0
print("Polar-areal mass-flux identity and cancellation of the angular Weyl source checked.")
