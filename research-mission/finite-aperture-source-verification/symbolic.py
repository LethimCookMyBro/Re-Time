"""Recheck the algebra used by the finite-source, timing and positive-control gates."""
from sympy import Function, Matrix, Rational, diag, expand, factor, log, simplify, sqrt, symbols

e, m, n = symbols("E m_e m_a", positive=True)
for s in (-1, 1):
    k = Matrix([e, s*e])
    ein, ain = Matrix([m, 0]), Matrix([n, 0])
    eout, aout = Matrix([m-e, -s*e]), Matrix([n+e, s*e])
    assert ein == eout+k and ain+k == aout and ein+ain == eout+aout
    assert expand(eout[0]**2-eout[1]**2) == m*m-2*m*e
    assert expand(aout[0]**2-aout[1]**2) == n*n+2*n*e
print("Both vertices conserve four-momentum for either orientation; recoil masses checked.")

d, b, v, R, D = symbols("d b v R D", real=True)
ret = (v*d+D)/(1-v*v)
cone = R*R-(d+v*R)**2-b*b
assert simplify(cone.subs(R, ret) - (D*D-d*d-(1-v*v)*b*b)/(1-v*v)) == 0
assert simplify((1-v*v)*ret-v*d) == D
T, X = symbols("T X", real=True)
q = (T*T-X*X-b*b)/(2*(T-X))
assert simplify((T-q)**2-(X-q)**2-b*b) == 0
assert simplify((T-q)-(X-q)) == T-X
print("Retarded Jacobians verified for both massive and lightlike segments.")

A, B, C = symbols("A B C", real=True)
g = Matrix([[-1+A,-B,0,0],[-B,1+A,0,0],[0,0,1+C,0],[0,0,0,1+C]])
assert factor(g.det()) == (C+1)**2*(A*A-B*B-1)
assert simplify(g.inv()[0,0] + (1+A)/(1-A*A+B*B)) == 0
for s in (-1, 1):
    k = Matrix([1,s,0,0])
    assert expand((k.T*g*k)[0]) == 2*(A-s*B)
p0, px, p2, p3, u0, ux, u2, u3 = symbols("p0 px p2 p3 u0 ux u2 u3", real=True)
eta = diag(-1,1,1,1)
p, u = Matrix([p0,px,p2,p3]), Matrix([u0,ux,u2,u3])
low = eta*p
trace = (p.T*eta*p)[0]
assert expand((u.T*(low*low.T-trace*eta/2)*u)[0]-((p.T*eta*u)[0]**2-trace*(u.T*eta*u)[0]/2)) == 0
print("Trace reversal, the common time covector and the absolute cone projections verified.")

x, y, z = symbols("x y z", real=True)
psi = Function("psi")(x,y,z)
w = 2*log(psi)
scalar = psi**-4*sum(-4*w.diff(k,k)-2*w.diff(k)**2 for k in (x,y,z))
assert simplify(scalar+8*psi**-5*sum(psi.diff(k,k) for k in (x,y,z))) == 0
G, U = symbols("G U", real=True)
assert ((1+G*U/2)**4).diff(G).subs(G,0) == 2*U
print("Exact nonflat conformal Hamiltonian constraint and spatial first-order matching checked.")

# Flat time-quotient geometry-only check in units period/8, not an intervention solution.
R0, S, mirror, lifted_R = [Matrix(t) for t in ((0,0,0),(4,0,2),(6,sqrt(3),1),(8,0,0))]
eta2 = diag(-1,1,1)
def squared(a, b):
    d = b-a
    return (d.T*eta2*d)[0]
assert all(b[0]>a[0] and squared(a,b)==0 for a,b in ((S,mirror),(mirror,lifted_R)))
assert lifted_R[1:] == R0[1:] and lifted_R[0]-R0[0] == 8 and mirror[1] > 0
assert -sqrt(-squared(R0,S))/8 == -sqrt(3)*Rational(1,4)
print("Nonphysical closed-time quotient classifies correctly: same-clock return = -sqrt(3) period/4.")
