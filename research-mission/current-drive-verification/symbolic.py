"""Linear tensor and static Green checks, in the magnetic extremal RN convention."""
import sympy as S

t,r,z,phi=S.symbols('t r z phi',real=True)
coords=(t,r,z,phi)
idx=range(4)
f=(r-1)**2/r**2
g=S.diag(-f,1/f,r*r/(1-z*z),r*r*(1-z*z))
gi=g.inv()
A,B,C,b=[S.Function(q)(t,r) for q in 'ABCb']
h=z*S.Matrix([[-f*A,C,0,0],[C,B/f,0,0],[0,0,0,0],[0,0,0,0]])
hi=-gi*h*gi
simpl=lambda a:S.factor(S.cancel(a))
def conn(g,i,j,k):
    return (g[i,k].diff(coords[j])+g[i,j].diff(coords[k])-g[j,k].diff(coords[i]))/2

G=[[[simpl(sum(gi[i,l]*conn(g,l,j,k) for l in idx)) for k in idx] for j in idx] for i in idx]
dG=[[[simpl(sum(hi[i,l]*conn(g,l,j,k)+gi[i,l]*conn(h,l,j,k) for l in idx)) for k in idx] for j in idx] for i in idx]
def ricci_delta(i,j):
    return simpl(sum(dG[k][i][j].diff(coords[k])-dG[k][i][k].diff(coords[j])
        +sum(dG[k][k][l]*G[l][i][j]+G[k][k][l]*dG[l][i][j]
            -dG[k][j][l]*G[l][i][k]-G[k][j][l]*dG[l][i][k] for l in idx) for k in idx))

dR=S.Matrix(4,4,ricci_delta)
R=S.diag(f/r**4,-1/(f*r**4),1/(r*r*(1-z*z)),(1-z*z)/(r*r))
dRic=simpl(S.trace(gi*dR+hi*R))
F=S.zeros(4); F[2,3]=1; F[3,2]=-1
pot=[0,0,0,b*(1-z*z)]
dF=S.Matrix(4,4,lambda i,j:S.diff(pot[j],coords[i])-S.diff(pot[i],coords[j]))
raised=gi*F*gi; delta_raised=gi*dF*gi+hi*F*gi+gi*F*hi
contract=lambda a,b:sum(a[i,j]*b[i,j] for i in idx for j in idx)
I=contract(F,raised)
dI=contract(F,delta_raised)+contract(dF,raised)
dEM=2*(dF*gi*F.T+F*gi*dF.T+F*hi*F.T-(h*I+g*dI)/4)
Ein=(dR-g*dRic/2-dEM).applyfunc(simpl)
div=[simpl(sum(S.diff(r*r*(delta_raised[i,j]+S.trace(gi*h)*raised[i,j]/2),coords[i]) for i in idx)/r**2)
     for j in idx]

k=S.Function('k')(t,r)
Z=S.Function('Z')(t,r)
U=6/r-4/r**2
P=r*(k.diff(r)+(2/r+f.diff(r)/(2*f))*k)/2
assert simpl((r*(r-1)*k).diff(r)-2*(r-1)*P)==0
assert simpl(Ein[0,1]-z*(C+r*B.diff(t))/r**2)==0
assert all(a==0 for a in div[:3])

# Eliminate the metric constraint derivatives in a fixed-angular-radius gauge.
# Solve each algebraic equation before substituting the gauge-invariant field.
bmap=Z-f*B/U
cmap=-r*B.diff(t)
sub_bc=lambda y:y.subs({b:bmap,C:cmap}, simultaneous=True).doit()
br=simpl(S.solve(sub_bc(Ein[0,0]/z),B.diff(r))[0])
def eliminate(expr,T,axis,rule):
    while True:
        ds={d for d in expr.atoms(S.Derivative) if d.expr==T and axis in d.variables}
        if not ds:return simpl(expr)
        repl={}
        for d in sorted(ds,key=lambda t:len(t.variables),reverse=True):
            rest=list(d.variables);rest.remove(axis)
            repl[d]=rule.diff(*rest) if rest else rule
        expr=expr.xreplace(repl)

ar=simpl(S.solve(sub_bc(Ein[1,2]),A.diff(r))[0])
a=simpl(S.solve(sub_bc(Ein[1,1]*f/z).subs(A.diff(r),ar)-8*S.pi*k,A)[0])
a=eliminate(a,B,r,br)
q=3*r-2
V=2*(9*r**4-18*r*r+16*r-4)/(r**4*q*q)
wave=-Z.diff(t,2)/f+(f*Z.diff(r)).diff(r)-V*Z+4*S.pi*(r*r*P-2*k/U)
maxwell=sub_bc(r*r*div[3]+4*S.pi*r*r*P).subs(A,a).doit()
assert eliminate(maxwell-wave,B,r,br)==0
zt=simpl(S.solve(wave,Z.diff(t,2))[0])
matter=S.diag(0,8*S.pi*k*z/f,8*S.pi*P*z*g[2,2],8*S.pi*P*z*g[3,3])
for i,j in ((0,0),(0,1),(0,2),(1,1),(1,2),(2,2),(3,3)):
    expr=sub_bc(Ein[i,j]-matter[i,j]).subs(A,a).doit()
    expr=eliminate(expr,B,r,br)
    while True:
        ds={d for d in expr.atoms(S.Derivative) if d.expr==Z and d.variables.count(t)>=2}
        if not ds:break
        repl={}
        for d in ds:
            rest=list(d.variables);rest.remove(t);rest.remove(t)
            repl[d]=zt.diff(*rest) if rest else zt
        expr=expr.xreplace(repl)
    assert simpl(expr)==0,(i,j,simpl(expr))
L=S.Function('L')(t,r)
dB=(2-r*f.diff(r)/f)*L+2*r*L.diff(r)
assert simpl(L+f*dB.subs(L.diff(r),-L/(r*f))/U)==0
print('All independent Einstein and four Maxwell components close on Z=b+fB/U with conserved stress.')
print('(Box_2-V)Z=-4π(r² P-2 k/U), including the opposite-sign mechanical source term.')

u=r*(r-1)**2/q
v=r*(30*r*r-45*r+17)/(30*(r-1)**3*q)
assert all(simpl((f*a.diff(r)).diff(r)-V*a)==0 for a in (u,v))
assert simpl(f*(u*v.diff(r)-v*u.diff(r)))==-S.Rational(1,3)
w=simpl(r*r*((r*f.diff(r)/(2*f)-1)*v-r*v.diff(r))/2-2*v/U)
assert simpl(w-r**3*(25*r-17)/(60*(r-1)**4))==0
assert S.limit(S.sqrt(f)*v.diff(r)/v,r,1,dir='+')==-3
assert S.limit(-1/(f*v.diff(r)*(r-1)**2),r,1,dir='+')==5
print('Closed-form Green basis, force-balanced moment, and finite-cut Robin/Neumann limits verified.')

# Independent Ward check in the magnetic frame. No time/radial flow is hidden.
mixed=[0,k*z,P*z,P*z]
divmat=[simpl(S.diff(mixed[j],coords[j])+sum(G[i][i][j]*(mixed[j]-mixed[i]) for i in idx))
        for j in idx]
assert all(simpl(a-b)==0 for a,b in zip(divmat,(0,0,P,0))), divmat
J=S.Matrix([0,0,0,P])
assert sum(S.diff(r*r*J[j],coords[j]) for j in idx)==0
assert (F*J-S.Matrix(divmat)).applyfunc(simpl)==S.zeros(4,1)

# Physical cut invariant (area-normalized flux plus angular K trace).
xi=S.symbols('xi',real=True)
B1=-2*b/r**2-2*xi/r**3
K1=-S.sqrt(f)*B/r+U*xi/(r*r*S.sqrt(f))
assert simpl(-r*r*B1/2-r*S.sqrt(f)*K1/U-(b+f*B/U))==0
# Local magnetic MP comparison: H=1+1/(r-1)+l(r-1)Y.
l=S.symbols('l',real=True)
B1mp=-l*(r-1)**2/r**2-2*l*(r-1)**2/r**3
K1mp=4*l*(r-1)**2/r**3
# With r>1, sqrt(f)=(r-1)/r.
assert simpl(-r*r*B1mp/2-(r-1)*K1mp/U-S.Rational(3,2)*l*u)==0
print('Four mechanical divergence projections, charge conservation, cut displacement cancellation and local MP calibration verified.')

# Separate non-wormhole wall: exact stationary Einstein tensor, not a matter law.
x0,x1,Rc,Th=S.symbols('u X Rc Th',real=True)
coords=(x0,x1,Rc,Th)
F0=S.Function('F0')(Rc)
g0=S.Matrix([[-1,-F0,0,0],[-F0,0,0,0],[0,0,1,0],[0,0,0,Rc*Rc]])
gi0=g0.inv()
gE=[[[simpl(sum(gi0[i,l]*conn(g0,l,j,k) for l in idx)) for k in idx] for j in idx] for i in idx]
Rex=S.Matrix(4,4,lambda i,j:simpl(sum(gE[k][i][j].diff(coords[k])-gE[k][i][k].diff(coords[j])
            +sum(gE[k][k][l]*gE[l][i][j]-gE[k][j][l]*gE[l][i][k] for l in idx) for k in idx)))
Rscalar=simpl(S.trace(gi0*Rex))
o=S.Matrix([1,0,0,0]); nvec=S.Matrix([2,-1/F0,0,0])
assert (nvec.T*g0*nvec)[0]==0 and (o.T*g0*nvec)[0]==-1
p0=S.log(F0)
D0=p0.diff(Rc,2)+p0.diff(Rc)/Rc
assert simpl(Rex[0,0]+Rscalar/2 + D0 +p0.diff(Rc)**2/4)==0
assert simpl((nvec.T*Rex*nvec)[0]+2*D0)==0
print('Krasnikov straight wall: exact timelike and null Einstein projections reproduce the transverse square identity.')
