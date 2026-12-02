"""Ward conformal path; Q=1 and z=r-1. Optional SymPy verification of main closed forms."""
import sympy as S
z,u = S.symbols('z u',positive=True)
logN=(1-u)/z-1/(1+z)
logP=1/(1+z)-(1+u)/z
logR=1/(1+z)-u/z
C=z**4/(1+z)**2
K0,K1,K2,K3=S.symbols('K0 K1 K2 K3')
A=4*(K0**2+2*K1**2+2*K2**2+K3**2)-((K0+2*K1)**2+(K0+2*K2)**2+2*(K1+K2+K3)**2)
subs=dict(zip((K0,K1,K2,K3),map(S.factor, (-(S.diff(logN,z)+logN*(logN-logP)),-logN*logR,-(S.diff(logR,z)+logR*(logR-logP)),1/z**2-logR**2))))
def integrate(f):
    p=S.Poly(S.cancel(f),u)
    return S.factor(sum(t[1]/(t[0][0]+1) for t in p.terms()))
w=-S.log(z); a0=A.diff(K0).subs(subs);a1=A.diff(K1).subs(subs)
a=integrate(C*A.subs(subs))
b=integrate(C*(a0*(2*logN-logP)+a1*logR))
c=integrate(C*a0)
density=S.factor(w*a + S.diff(w*b,z)-S.diff(w*c,z,2))
print('ward inputs:',a,b,c)
print('D * 2880 pi^2:',density)
print('mirror consistency:',S.simplify(density+density.subs(z,1/z)/z**2))
print('horizon defect:',S.limit(density,z,0))
plain=S.factor(density.expand().coeff(S.log(z),0)); coef=S.factor(S.diff(density,S.log(z))) if False else S.factor(density.expand().coeff(S.log(z),1))
print('plain/log:',plain,coef)
a2,a3=A.diff(K2).subs(subs),A.diff(K3).subs(subs)
rad0=integrate(C*(A.subs(subs)-2*subs[K0]*a0-2*subs[K1]*a1-2*subs[K2]*a2+2*logR**2*a3))
rad1=integrate(C*(logN*a0+logR*a2))
rad=S.factor(w*rad0-S.diff(w*rad1,z))
ang0=integrate(C*(2*A.subs(subs)-2*a3/z**2))
ang1=integrate(C*(logN*a1+(2*logR-logP)*a2+2*logR*a3))
ang2=integrate(C*a2)
ang=S.factor((w*ang0+S.diff(w*ang1,z)-S.diff(w*ang2,z,2))/2)
print('D_r normalized:',rad)
print('D_theta normalized:',ang)
assert S.simplify(rad+rad.subs(z,1/z)/z**2)==0
an=S.factor((C*A.subs(subs)).subs(u,0))
assert S.simplify(density+rad+2*ang-(an.subs(z,1/z)/z**2-an))==0
delta=S.factor(rad-density)
print('radial-temporal defect:',delta)
print('mass moment:',S.integrate(density,(z,0,1)))
print('lapse moment:',S.integrate(z*(1+z)*delta,(z,0,1)))
