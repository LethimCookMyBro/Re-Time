"""Algebraic cross-checks of the null-front and forward control identities."""
import sympy as s

a,r,M,m,z,k = s.symbols('a r M m z k',real=True)
S = r*r+a*a
D = S-2*M*r
A = S*S-a*a*D*z
R = S*S-a*a*D*m
P = a*a*(m-z)
assert s.factor(A-R-D*P)==0
assert s.factor((S*S-a*a*D)-(r**4+a*a*r*r+2*M*a*a*r))==0
assert s.factor(-A/D+R/D+P)==0
print('ZERO_ANGULAR_MOMENTUM_EIKONAL_PASS')
sig = S-a*a*z
gtt = -(1-2*M*r/sig)
gpp = A*z/sig
omega = 2*M*a*r/A
assert s.factor(-sig*D/A+gpp*omega**2-gtt)==0
pseudo_principal = -A/(sig*D) + D/sig*(S/D)**2
assert s.factor(pseudo_principal-a*a*z/sig)==0
assert s.factor((-(1-2*M/r))*(k*k*r*r/(D*(1-2*M/r)))+r*r/D-(1-k*k)*r*r/D)==0
print('CLOCK_NORMS_PRINCIPAL_PHASE_AND_TIMELIKE_CONTROL_PASS')
