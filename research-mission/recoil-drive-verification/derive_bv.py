"""Independent exact tensor check for an axisymmetric charged retarded source."""
import sympy as s

u,r,z,phi=s.symbols('u r z phi',real=True)
a,m,p=[s.Function(i)(u) for i in ('a','m','p')]
q=s.symbols('Q',real=True)
c=(u,r,z,phi)
b=1-z*z
f=1-2*a*r*z-2*(m+p*z)/r+q*q/r**2
g=s.Matrix([[-f+r*r*a*a*b,-1,-r*r*a,0],[-1,0,0,0],[-r*r*a,0,r*r/b,0],[0,0,0,r*r*b]])
ig=g.inv().applyfunc(s.cancel)
assert s.cancel(g.det())==-r**4
n=range(4)
def simp(x):return s.factor(s.cancel(x))
lag=[[[simp(sum(ig[i,k]*(s.diff(g[k,j],c[l])+s.diff(g[k,l],c[j])-s.diff(g[j,l],c[k]))/2 for k in n)) for l in n] for j in n] for i in n]
R=s.Matrix(4,4,lambda i,j:simp(sum(
    s.diff(lag[k][i][j],c[k])-s.diff(lag[k][i][k],c[j])
    +sum(lag[k][k][l]*lag[l][i][j]-lag[k][j][l]*lag[l][i][k] for l in n)
    for k in n)))
Rsc=simp(sum(ig[i,j]*R[j,i] for i in n for j in n))
G=R-Rsc/2*g
print('scalar R=',Rsc,flush=True)
for wave in (False,True):
    F=s.zeros(4)
    F[0,1]=q/r**2;F[1,0]=-F[0,1]
    if wave:F[0,2]=q*a;F[2,0]=-F[0,2]
    raised=(ig*F*ig).applyfunc(simp)
    j=[simp(sum(s.diff(r*r*raised[i,k],c[i]) for i in n)/r**2) for k in n]
    inv=simp(sum(F[i,k]*raised[i,k] for i in n for k in n))
    D=(G-2*(F*ig*F.T-g*inv/4)).applyfunc(simp)
    expected=s.zeros(4)
    expected[0,0]=2/r**2*(-s.diff(m,u)+(3*a*m-s.diff(p,u)+(p-2*q*q*a)/r)*z+a*p*(5*z*z-2))
    expected[0,2]=expected[2,0]=p/r**2
    assert Rsc==0
    if not wave:
        assert j==[0,2*q*z*a/r**2,0,0]
        assert (D-expected).applyfunc(simp)==s.zeros(4)
        print('Coulomb only: J^r (before /4pi) =',j[1],flush=True)
    else:
        assert j==[0,0,0,0]
        assert all(s.diff(F[i,jj],c[k])+s.diff(F[jj,k],c[i])+s.diff(F[k,i],c[jj])==0 for i in n for jj in n for k in n)
        star=s.Matrix(4,4,lambda i,jj:simp(sum(s.LeviCivita(i,jj,k,l)*raised[k,l] for k in n for l in n)*r**2/2))
        assert star[2,3]==-q and star[3,2]==q and len([x for x in star if x])==2
        assert simp(D[0,2]-(p-2*q*q*a)/r**2)==0
        pv=s.solve(D[0,2],p)[0]
        assert pv==2*q*q*a
        v=s.expand((D[0,0]*r*r/2).subs(p,pv).doit()).collect(z)
        assert simp(v-(-s.diff(m,u)+(3*m*a-2*q*q*s.diff(a,u))*z+3*q*q*a*a*(3*z*z-1)))==0
        W=(D.subs(p,pv).doit()).applyfunc(simp)
        W[0,0]-=2*v/r**2
        assert W.applyfunc(simp)==s.zeros(4)
        print('Repaired Maxwell: J=0, magnetic dual F=Q dz∧dφ, all 16 source components verified.',flush=True)
        print('p =',pv,flush=True)
        print('positive null-dust numerator =',v,flush=True)

# The Maxwell-adapted cut is geometrically round on u=constant but its field magnitude is not.
C,A=s.symbols('C A',real=True)
rb=1/(C+A*z)
E=rb**2/(1-z*z); G=rb**2*(1-z*z)
assert simp(-s.diff(s.diff(G,z)/rb**2,z)/(2*rb**2)-(C*C-A*A))==0
assert simp(q*s.diff(rb,z)/rb**2+q*A)==0
assert simp(s.diff(q*q/rb**4,z)-4*q*q*A*(C+A*z)**3)==0
print('Deformed cut: electric pullback cancels, K=C^2-A^2, magnetic flux density is nonuniform.',flush=True)
