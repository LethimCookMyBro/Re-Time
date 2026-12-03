"""Algebraic controls; the independent Cartesian Ricci replay checks curvature."""
import sympy as s

r,a,p,b,y,t = s.symbols('r a p b y t', positive=True)
z,m = s.symbols('z m', real=True)  # z = sin(theta)**2
F = s.Function('F')(r)
Sigma = r*r+b*b
H = F/Sigma
G = (r*s.diff(F,r)-F)/Sigma**2
phase = -H                    # Ortaggio et al. use g=eta-2 phase (k⊗k)
trace, twist2 = 2*r/Sigma, 2*b*b/Sigma**2
R01 = -(s.diff(phase,r,2)+trace*s.diff(phase,r)+2*phase*twist2)
Ree = 2*phase/Sigma - 2*(s.diff(phase,r)+trace*phase)*r/Sigma
assert s.simplify(R01-(s.diff(F,r,2)/Sigma-2*G))==0
assert s.simplify(Ree-2*G)==0
assert s.simplify(Ree-R01+Sigma/r*s.diff(G,r))==0
assert s.simplify(s.diff(F/r,r)-Sigma**2/r**2*G)==0
print('KS_RADIAL_PROJECTION_AND_MASS_MOMENT_PASS')

weight = Sigma**2/r**2
W = (r**3-p**3)/3+2*b*b*(r-p)+b**4*(1/p-1/r)
assert s.factor(s.diff(W,r)-weight)==0 and W.subs(r,p)==0
shape = (r*r+y)**2/(t+y)
assert s.factor(s.diff(shape,y,2)-2*(r*r-t)**2/(t+y)**3)==0
print('OPTICAL_EXPOSURE_AND_STRICT_CONVEXITY_PASS')

S = r*r+a*a
sig = S-a*a*z
H = m*r/sig
delta = S-2*m*r
tphi = s.Matrix([[-1+2*H, -2*H*a*z], [-2*H*a*z, S*z+2*H*a*a*z*z]])
assert s.factor(tphi.det()+delta*z)==0
f = 2*m*r/delta
patched = -1-2*H - 4*H*f + f*f*delta/sig
assert s.factor(patched+(S*S-a*a*delta*z)/(sig*delta))==0
assert s.factor(patched+tphi[1,1]/(z*delta))==0
print('PATCHED_TEMPORAL_NORM_AND_AXIAL_BOUNDARY_PASS')

E,v = s.symbols('E v', positive=True)
assert s.factor((S*E-2*m*r*v)-(S*(E-v)+v*delta))==0
# Use the radial first integral E**2-v**2=delta/r**2.
assert s.factor(((S*E-2*m*r*v) - (S/(r**2*(E+v))+v)*delta)
                - S*(E**2-v**2-delta/r**2)/(E+v))==0
print('HORIZON_CROSSING_RATIONALIZATION_PASS')
