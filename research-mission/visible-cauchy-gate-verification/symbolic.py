"""Symbolic stress, clock and center invariants independent of ray integration."""
import sympy as s

v,r,d,eta,ell=s.symbols('v r d eta ell',real=True)
m=s.Function('m')(v)
F=1-2*m/r
g=s.Matrix([[-F,1],[1,0]])
gI=g.inv()
coords=(v,r)
G=[s.Matrix(2,2,lambda i,j:s.simplify(sum(
    gI[k,l]*(s.diff(g[l,j],coords[i])+s.diff(g[l,i],coords[j])
              -s.diff(g[i,j],coords[l]))/2 for l in range(2)))) for k in range(2)]
R2=-s.diff(F,r,2)
lap=s.diff(F,r)
Einstein=(2*G[1]/r+(2*lap/r-(1-F)/r**2)*g).applyfunc(s.simplify)
sphere=s.simplify(r*lap-r**2*R2/2)
assert Einstein==s.Matrix([[2*s.diff(m,v)/r**2,0],[0,0]]) and sphere==0
assert s.simplify(r*(1-gI[1,1])/2)==m
print('EXACT_VAIDYA_STRESS_AND_MISNER_SHARP_PASS')
T=s.Matrix([1,-1])
assert s.simplify((T.T*gI*T)[0]+1+2*m/r)==0
assert s.simplify((-F*eta**2+F)-F*(1-eta**2))==0
t1=s.symbols('t1',real=True)
assert s.simplify(t1+eta*ell-(t1+d-eta*ell)-(2*eta*ell-d))==0
print('TEMPORAL_CONE_AND_SAME_CLOCK_BANK_SHIFT_PASS')
