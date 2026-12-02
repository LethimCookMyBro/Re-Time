"""Exact null-sector curvature, stress projections, and source-backed optical control."""
from itertools import product
from functools import lru_cache

import sympy as s

I = range(4)
u,v,x,y = variables = s.symbols('u v x y', real=True)


def check(lhs, rhs):
    assert s.simplify(lhs-rhs)==0, (lhs,rhs)


def geometry(g):
    inv=g.inv()
    d=lambda a,i:s.diff(a,variables[i])

    @lru_cache(None)
    def gam(a,b,c):
        return s.expand(sum(inv[a,k]*(d(g[k,b],c)+d(g[k,c],b)-d(g[b,c],k)) for k in I)/2)

    @lru_cache(None)
    def rim(a,b,c,d0):
        return s.expand(d(gam(a,b,d0),c)-d(gam(a,b,c),d0)
                +sum(gam(a,c,j)*gam(j,b,d0)-gam(a,d0,j)*gam(j,b,c) for j in I))

    ric=s.Matrix(4,4,lambda b,d0:s.expand(sum(rim(a,b,a,d0) for a in I)))
    R=s.expand(s.trace(inv*ric))
    hess=lambda a,i,j:d(d(a,i),j)-sum(gam(k,i,j)*d(a,k) for k in I)
    box=lambda a:s.expand(sum(inv[i,j]*hess(a,i,j) for i,j in product(I,repeat=2)))
    return inv,gam,rim,ric,R,hess,box


def pp_cap():
    H=s.Function('H')(*variables)
    g=s.Matrix([[H,-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]])
    inv,gam,rim,ric,R,hess,box=geometry(g)
    for i in I:
        check(gam(i,1,1),0)
    check(ric[1,1],0)
    check(R,H.diff(v,2))
    check(box(R),-2*R.diff(u,v)-(H*R.diff(v)).diff(v)+R.diff(x,2)+R.diff(y,2))
    einstein=ric-g*R/2
    for j in I:
        check(einstein[1,j],0)
    for i,j in product((2,3),repeat=2):
        check(einstein[i,j],-R/2 if i==j else 0)
    raised=inv*ric*inv
    lower=lambda i,j,k,l:sum(g[i,h]*rim(h,j,k,l) for h in I)
    check(sum(raised[i,j]*lower(1,i,1,j) for i,j in product(I,repeat=2)),0)

    def nav(k,i,j):
        return ric[i,j].diff(variables[k])-sum(gam(h,k,i)*ric[h,j]+gam(h,k,j)*ric[i,h] for h in I)

    for k in I:
        check(nav(k,1,1),0)
    box_ric_vv=sum(inv[k,l]*(nav(l,1,1).diff(variables[k])-
                    sum(gam(h,k,l)*nav(h,1,1)+2*gam(h,k,1)*nav(l,h,1) for h in I))
                   for k,l in product(I,repeat=2))
    check(box_ric_vv,0)
    check(hess(R,1,1),H.diff(v,4))
    # H^(1)_vv=2∇_v∇_v R−2 R R_vv; H^(2)_vv=∇_v∇_v R−box R_vv−2R_vavb R^ab.
    # g_vv=0 removes all terms proportional to g. Both are pure v-derivatives.
    C=s.symbols('C',real=True)
    dt=s.Matrix([C,1,0,0])
    check((dt.T*inv*dt)[0],-2*C-H)
    p,m=s.symbols('p m',positive=True)
    P=s.Function('psi')(u,x,y)
    wave=s.exp(-s.I*p*v)*P
    expected=2*s.I*p*P.diff(u)+P.diff(x,2)+P.diff(y,2)+(p*p*H-m*m)*P
    check(s.exp(s.I*p*v)*(box(wave)-m*m*wave)-expected,s.I*p*H.diff(v)*P)
    print('One-sided caps: G_vv=0; both fourth-order vv counterterms are pure v derivatives.')

    h=s.Function('h')(u,x,y)
    gp=g.subs(H,h)
    inv,gam,_,ri,R,hess,box=geometry(gp)
    F=s.Function('phi0')(u,x,y)
    grad=s.Matrix([F.diff(z0) for z0 in variables])
    square=(grad.T*inv*grad)[0]
    xi=s.symbols('xi',real=True)
    stress=s.Matrix(4,4,lambda i,j:grad[i]*grad[j]-gp[i,j]*square/2+
                    xi*(gp[i,j]*box(F**2)-hess(F**2,i,j)+(ri[i,j]-gp[i,j]*R/2)*F**2))
    for j in (1,2,3):
        check(stress[1,j],0)
    check(box(F),F.diff(x,2)+F.diff(y,2))
    trace_screen=sum(stress[i,i]+stress[0,1] for i in (2,3))
    check(trace_screen,(1-2*xi)*(F.diff(x)**2+F.diff(y)**2)-2*xi*F*(F.diff(x,2)+F.diff(y,2)))
    model=s.Function('f')(u)
    delta=stress[0,0].subs(F,model)
    check(delta,model.diff(u)**2-xi*(model**2).diff(u,2)+xi*ri[0,0]*model**2)
    print('v-independent KG: fixed-p transverse Hamiltonian; zero-mode screen and exterior stress checked.')


def maxwell_screen():
    a=s.Function('a')(v)
    f=s.Function('f')(v)
    g=s.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,a*a,0],[0,0,0,a*a]])
    inv,_,_,ri,R,_,_=geometry(g)
    F=s.zeros(4)
    F[1,2]=f; F[2,1]=-f
    raised=inv*F*inv
    for i in I:
        check(sum((a*a*raised[j,i]).diff(variables[j]) for j in I),0)
    for i,j,k in product(I,repeat=3):
        check(F[j,k].diff(variables[i])+F[k,i].diff(variables[j])+F[i,j].diff(variables[k]),0)
    stress=(F*inv*F.T)/(4*s.pi)
    check(sum(F[i,j]*raised[i,j] for i,j in product(I,repeat=2)),0)
    for i,j in product(I,repeat=2):
        check(ri[i,j], -2*a.diff(v,2)/a if i==j==1 else 0)
        check(stress[i,j],f*f/(4*s.pi*a*a) if i==j==1 else 0)
    check(R,0)
    check((a.diff(v)/a)**2+(a.diff(v)/a).diff(v),a.diff(v,2)/a)
    print('Exact incoming Maxwell screen: all Maxwell equations, R_vv=-2 a_vv/a, and T_vv=f^2/(4pi a^2).')
    J,M,C=s.symbols('J M C',real=True)
    inverse=s.Matrix([[M,-1],[-1,J]]).inv()
    d=s.Matrix([C,1])
    check((d.T*inverse*d)[0],-(J*C*C+2*C+M)/(1-J*M))
    r,L=s.symbols('r L',positive=True)
    check(s.integrate((L/2-r)**2,(r,0,L)),L**3/12)
    print('Opposing-null affine-clock and finite longitudinal taper cost constants checked.')


if __name__=='__main__':
    pp_cap()
    maxwell_screen()
