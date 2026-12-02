"""Exact Taylor transport for covariant scalar time-splitting at a reflection center.

Optional symbolic verifier: uv run --offline --no-project --with sympy==1.13.3 python -B hadamard_jets.py
"""
from sympy import QQ
from sympy.polys.rings import ring


P, s, d, z, p, n, r, N4, R4, k = ring("s,d,z,p,n,r,N4,R4,k", QQ)
y = d+p


def terms(f, m, exact=False):
    return P.from_dict({e:v for e,v in f.items()
                        if (sum(e[:4]) == m if exact else sum(e[:4]) <= m)})


def invert_degree(f, constant):
    """Invert 2*(s*ds+d*dd+z*dz)+constant, spectator endpoint p fixed."""
    return P.from_dict({e:v/(2*sum(e[:3])+constant) for e,v in f.items()})


def transport():
    ni = 1-n*y**2/2+(n**2/4-N4/24)*y**4
    ri = 1-r*y**2/2+(r**2/4-R4/24)*y**4
    ni2, ri2 = terms(ni**2,4), terms(ri**2,4)
    nd, rd = n*y+N4*y**3/6, r*y+R4*y**3/6
    measure = terms(nd*ni+2*rd*ri,3)
    scalar = terms(-2*(n+N4*y**2/2)*ni-4*(r+R4*y**2/2)*ri
                   -4*nd*rd*ni*ri+2*(k-rd**2)*ri2,2)

    def dot(a,b,m):
        return terms(ni2*a.diff(s)*b.diff(s)+a.diff(d)*b.diff(d)
                     +ri2*a.diff(z)*b.diff(z),m)

    def box(f,m):
        fz = f.diff(z)
        angular = fz.diff(z)+fz/z-(k*z/3+k**2*z**3/45)*fz
        return terms(ni2*f.diff(s).diff(s)+f.diff(d).diff(d)
                     +measure*f.diff(d)+ri2*angular,m)

    sigma = (s**2+d**2+z**2)/2
    for h in (4,6):
        residual = terms(dot(sigma,sigma,h)-2*sigma,h,True)
        sigma -= invert_degree(residual,-2)
    assert not terms(dot(sigma,sigma,6)-2*sigma,6)
    bs = box(sigma,4)
    U = P.one
    for h in (2,4):
        residual = terms(2*dot(sigma,U,h)+(bs-4)*U,h,True)
        U -= invert_degree(residual,0)
    assert not terms(2*dot(sigma,U,4)+(bs-4)*U,4)
    PU = terms(box(U,2)-scalar*U/6,2)
    V0 = P.zero
    for h in (0,2):
        residual = terms(2*dot(sigma,V0,h)+(bs-2)*V0+PU,h,True)
        V0 -= invert_degree(residual,2)
    assert not terms(2*dot(sigma,V0,2)+(bs-2)*V0+PU,2)
    V1 = -terms(box(V0,0)-scalar*V0/6,0)/4
    riem2 = 4*(n**2+2*r**2+k**2)
    ric2 = n**2+(n+2*r)**2+2*(k-r)**2
    box_scalar = -2*(N4-n**2)-4*R4-8*n*r-4*k*r
    assert V1==(riem2-ric2+box_scalar)/720  # Decanini-Folacci Eq. (109)
    V = terms(V0+sigma*V1,2)
    assert not terms(box(V,0)-scalar*V/6,0)
    return sigma,U,V


def at_center(f, sdegree):
    return P.from_dict({(0,0,0,0)+e[4:]:v for e,v in f.items() if e[:4]==(sdegree,0,0,0)})


def coefficients(jets,L,c):
    sigma,U,V = jets
    assert at_center(sigma,2)==P.one/2 and at_center(U,0)==1 and not at_center(V,0)
    u2,u4,v2 = at_center(U,2),at_center(U,4),at_center(V,2)
    ls2,ls4 = at_center(L(sigma),2),at_center(L(sigma),4)
    assert at_center(L(sigma),0)==1
    lu0,lu2,lv0 = at_center(L(U),0),at_center(L(U),2),at_center(L(V),0)
    return (4*(u2+ls2)-2*lu0+2*c, 2*v2-lv0,
            8*u4+4*(u2*ls2+ls4)-2*lu2+4*v2+2*c*u2)


def main():
    jets = transport()
    radial = coefficients(jets,lambda f:f.diff(d).diff(d)-2*f.diff(d).diff(p)/3,-r/3)
    angular = coefficients(jets,lambda f:f.diff(z).diff(z),(k-r+n)/6)
    # Independently contract the covariant V0 Hessian, DF Eq. (108c).
    # Along the center all Ricci eigenvectors can be radially parallel transported.
    adj = ((0,-n,0,0),(-n,0,-r,-r),(0,-r,0,k),(0,-r,k,0))
    ric = [sum(row) for row in adj]
    # Ordered sectional derivatives d_y^2 at y=0: time-y, time-ang, y-ang, angular.
    Kpp = (n**2-N4,-2*n*r,r**2-R4,-2*k*r-2*r**2)
    ricpp = (Kpp[0]+2*Kpp[1],Kpp[0]+2*Kpp[2],Kpp[1]+Kpp[2]+Kpp[3])
    scalarpp = ricpp[0]+ricpp[1]+2*ricpp[2]
    def scale_covariant(i):
        row = adj[i]
        return ((scalarpp if i==1 else P.zero)/360-ricpp[i]/120
                +ric[i]**2/90-sum(x*y for x,y in zip(row,ric))/180
                -sum(x**2 for x in row)/90)
    for i,coefs in enumerate((radial,angular),start=1):
        assert coefs[1]==scale_covariant(0)-scale_covariant(i)
    for label, coefs in (("radial",radial),("angular",angular)):
        for power,v in zip(("1/s^2","log","finite"),coefs): print(label,power,v)
    def at(f, vals):
        from math import prod
        return sum(v*prod(x**i for x,i in zip(vals,e[4:])) for e,v in f.items())
    for coefs in (radial,angular):
        assert all(at(f,(0,0,0,0,0))==0 for f in coefs)
        for vals in ((1,0,1,0,1),(0,-1,0,1,1),(2,2,3,3,0)):
            assert at(coefs[1],vals)==0  # conformally flat BR, Einstein cylinder, warped flat
        print("BR", [str(at(f,(1,0,1,0,1))) for f in coefs])
        print("ESU",[str(at(f,(0,-1,0,1,1))) for f in coefs])
        assert tuple(at(f,(1,0,1,0,1)) for f in coefs)==(0,0,QQ(1,45))
        assert tuple(at(f,(0,-1,0,1,1)) for f in coefs)==(0,0,0)
    from sympy import symbols, cosh, series
    t = symbols('t')
    # 8*pi^2 D_i G on BOTH invariant vacua, derived from their closed Green functions.
    exact = 4*(cosh(t)+2)/(3*(cosh(t)-1)**2)
    assert series(exact,t,0,1).removeO()==16/t**4+QQ(1,45)
    print("Transport, DF coincidence and scale shift, exact BR and Einstein cylinder: PASS")


if __name__ == "__main__":
    main()
