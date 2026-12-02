"""Linearized Einstein-Maxwell L=1 on unit BR; independent tensor-component check."""
import sympy as S
t,x,z,phi=S.symbols('t x z phi',real=True)
coords=(t,x,z,phi); n=range(4); rho=1-z*z
base=S.diag(-S.sec(x)**2,S.sec(x)**2,1/rho,rho)
ig=S.diag(-S.cos(x)**2,S.cos(x)**2,rho,1/rho)
b=S.Function('b')(t,x)
j=S.Function('J')(t+x)
simp=lambda y:S.factor(S.trigsimp(S.cancel(S.expand_trig(y))))
h=-4*b*z*S.diag(base[0,0],base[1,1],0,0)
for a in range(2):
    for c in range(2):h[a,c]+=j*z
hi=-ig*h*ig
def conn(g,i,j,k):
    return (S.diff(g[i,j],coords[k])+S.diff(g[i,k],coords[j])-S.diff(g[j,k],coords[i]))/2
def gamma():
    return [[[simp(sum(ig[i,l]*conn(base,l,j,k) for l in n)) for k in n] for j in n] for i in n]
G=gamma()
dG=[[[simp(sum(hi[i,l]*conn(base,l,j,k)+ig[i,l]*conn(h,l,j,k) for l in n)) for k in n] for j in n] for i in n]
def ricci_delta(a,bj):
    return simp(sum(S.diff(dG[k][a][bj],coords[k])-S.diff(dG[k][a][k],coords[bj])+
        sum(dG[k][k][l]*G[l][a][bj]+G[k][k][l]*dG[l][a][bj]
            -dG[k][bj][l]*G[l][a][k]-G[k][bj][l]*dG[l][a][k] for l in n) for k in n))
dR=S.Matrix(4,4,ricci_delta)
F=S.zeros(4);F[2,3]=1;F[3,2]=-1
a=(0,0,0,b*rho)
dF=S.Matrix(4,4,lambda i,j:S.diff(a[j],coords[i])-S.diff(a[i],coords[j]))
up=ig*F*ig;dup=ig*dF*ig+hi*F*ig+ig*F*hi
contraction=lambda X,Y:sum(X[i,j]*Y[i,j] for i in n for j in n)
I=contraction(F,up); dI=simp(contraction(F,dup)+contraction(dF,up))
dEM=2*(dF*ig*F.T+F*ig*dF.T+F*hi*F.T-(h*I+base*dI)/4)
dust=S.zeros(4)
for p in range(2):
    for q in range(2):dust[p,q]=j*z
box=S.diff(b,x,2)-S.diff(b,t,2)
law={S.diff(b,t,2):S.diff(b,x,2)-6*S.sec(x)**2*b}
vol=S.sec(x)**2
tr=S.trace(ig*h)
dMax=[simp(sum(S.diff(vol*(dup[i,k]+tr*up[i,k]/2),coords[i]) for i in n)/vol) for k in n]
assert dI==-8*b*z
assert all(simp(y.subs(law))==0 for y in dR-dEM-dust)
assert all(x==0 for x in dMax[:3])
assert simp(dMax[3]-S.cos(x)**2*(box-6*S.sec(x)**2*b))==0
print('16 Einstein components and 4 Maxwell projections checked at first order.')
print('K=shift=0: base delta_g/z = -4*b*g_2 + J(t+x) d(t+x)^2; (box_2-6)b=0.')
print('Here J=8π times the traceless chiral material stress coefficient, not an electromagnetic source.')

# Exact nonexpanding Kundt control with the same magnetic monopole.
v,y=S.symbols('v y',real=True)
coords=(v,y,z,phi)
H=S.Function('H')(v,z)
g=S.Matrix([[-1-y*y+H,1,0,0],[1,0,0,0],[0,0,1/rho,0],[0,0,0,rho]])
gi=g.inv()
G0=[[[S.cancel(sum(gi[i,l]*conn(g,l,j,k) for l in n)) for k in n] for j in n] for i in n]
def ricci(a,b):
    return S.cancel(sum(S.diff(G0[k][a][b],coords[k])-S.diff(G0[k][a][k],coords[b])+
        sum(G0[k][k][l]*G0[l][a][b]-G0[k][b][l]*G0[l][a][k] for l in n) for k in n))
assert g.det()==-1 and all(S.simplify(sum(S.diff((gi*F*gi)[i,k],coords[i]) for i in n))==0 for k in n)
exact_EM=2*(F*gi*F.T-g*contraction(F,gi*F*gi)/4)
D=S.Matrix(4,4,ricci)-exact_EM
delta_h=S.diff(rho*S.diff(H,z),z)
assert (D-S.diag(-delta_h/2,0,0,0)).applyfunc(S.cancel)==S.zeros(4)

# Spherical positive-dust response, using the unit-radius warped base equations.
psi=S.Function('psi')(v)
radius=psi.diff(v)+y*psi
f1=-6*y*y*psi.diff(v)-2*y**3*psi
g0=g[:2,:2].subs(H,0)
hess=S.Matrix(2,2,lambda i,j:S.diff(radius,coords[i],coords[j])-
    sum(G0[k][i][j].subs(H,0).doit()*S.diff(radius,coords[k]) for k in range(2)))
assert (hess-radius*g0).applyfunc(S.simplify)==S.diag(psi.diff(v,3)+psi.diff(v),0)
assert S.expand(S.diff(f1,y,2)+12*radius)==0
assert S.simplify(S.trace(g0.inv()*hess)-2*radius)==0
print('Exact fixed-sphere Kundt control: 16 Einstein and 4 Maxwell components; 8π T_vv=-Δ_S² H/2.')
print('Spherical positive-dust response: Hessian, angular trace and radial metric equation verified.')

# Exact spherical monopole with lab lapse/acceleration fixed at y=0. Neither
# the trace nor spherical constraint may be imposed just at the sample cuts.
B,C=S.Function('B')(v),S.Function('C')(v)
R=B+C*y
F0=1+y*y/(B*B*R*R)-2*C.diff(v)*y*y/R
lap=2*C.diff(v)+C*F0.diff(y)
sphere=1-2*C*R.diff(v)-F0*C*C-R*lap-1/R**2
assert S.cancel(F0.diff(y,2)+2*lap/R-2/R**4)==0
assert S.cancel(sphere-sphere.subs(y,0))==0
assert S.cancel(sphere.subs(y,0)-(1-2*C*B.diff(v)-C*C-2*B*C.diff(v)-1/B**2))==0
assert F0.subs(y,0)==1 and F0.diff(y).subs(y,0)==0
# Once trace, yy and sphere hold, Bianchi transports R² times the remaining vv residual.
p0=S.Function('p')(v)
vv0=(F0.diff(y,2)/2-2*B.diff(v,2)/B-1/B**4-2*p0/B**2).subs(y,0)
assert S.cancel(vv0+2*(C.diff(v)+B.diff(v,2))/B+2*p0/B**2)==0
print('Exact affine-radius positive-dust control: trace, sphere and remaining vv datum verified.')

# Exact mixed and normal stress jump for an arbitrary timelike recoil graph.
w_u,w_z,H_r,A,r=S.symbols('w_u w_z H_r A r',real=True)
recoil_g=S.Matrix([[-H_r+A*A*r*r*rho,-1,-A*r*r,0],[-1,0,0,0],[-A*r*r,0,r*r/rho,0],[0,0,0,r*r*rho]])
ri=recoil_g.inv()
dw=S.Matrix([-w_u,1,-w_z,0])
du=S.Matrix([1,0,0,0])
xi2=(dw.T*ri*dw)[0]
assert S.cancel(xi2-(H_r+2*w_u+2*A*rho*w_z+rho*w_z**2/r**2))==0
assert (du.T*ri*dw)[0]==-1 and ri[0,0]==0
assert recoil_g[:,1]==-du
lam=S.symbols('lam',real=True)
dclock=du+lam*dw
assert S.cancel((dclock.T*ri*dclock)[0]+2*lam-lam*lam*xi2)==0
print('Exact recoil graph: null-dust orientation and patch temporal covector checked.')
