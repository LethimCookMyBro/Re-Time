"""Verify the core norm, optical square, warped-band Laplacian and taper bound."""
import sympy as S

T, f, rho = S.symbols("T f rho", real=True)
g = S.Matrix([[0, -1, 0], [-1, f-T, 0], [0, 0, 1]])
dU = S.Matrix([1, 0, rho/2])
assert S.simplify((dU.T*g.inv()*dU)[0]-(T+rho*rho/4-f)) == 0
a, y, yp = S.symbols("a y yp")
assert S.expand((yp+y/4)**2-a*y*y/2-(yp**2+(1-8*a)*y*y/16+y*yp/2)) == 0

s, phi, major = S.symbols("s phi L0", positive=True)
q = S.Function("q")(s)
L = major+s*q*S.cos(phi)
lap = S.diff(s*S.diff(L, s), s)/s+S.diff(L, phi, 2)/s**2
assert S.simplify(lap-(s*S.diff(q, s, 2)+3*S.diff(q, s))*S.cos(phi)) == 0

X, B = S.symbols("X B", positive=True)
assert S.cancel(1/(2*B)-2*(X-B)/X**2-(X-2*B)**2/(2*B*X**2)) == 0
print("ORI_HYBRID_SYMBOLIC_IDENTITIES_PASS")
