"""Generate curvature directly, then check the trace and minimal-QEI identities."""
from functools import lru_cache
from itertools import product

import sympy as s

I = range(4)
J = list(product(I, repeat=2))


def check(a, b):
    assert s.simplify(a-b) == 0, (a, b)


def invariants(p, coords, radial=False, pp=False):
    f = 1 if pp else s.exp(p)
    y = coords[2]
    az = y*y if radial else 1
    g = s.Matrix([[(p-1) if pp else -1, -f, 0, 0], [-f, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, az]])
    gi = g.inv()
    idx = [[j for j in I if gi[i, j] != 0] for i in I]
    dif = lambda value, i: s.diff(value, coords[i])
    simp = s.expand

    @lru_cache(None)
    def ch(a, b, c):
        return simp(sum(gi[a, d] * (dif(g[d, b], c)+dif(g[d, c], b)-dif(g[b, c], d))
                        for d in idx[a]) / 2)

    @lru_cache(None)
    def ri(a, b, c, d):
        return simp(dif(ch(a, b, d), c) - dif(ch(a, b, c), d) +
                    sum(ch(a, c, j)*ch(j, b, d)-ch(a, d, j)*ch(j, b, c) for j in I))

    @lru_cache(None)
    def lower(a, b, c, d):
        return simp(sum(g[a, j]*ri(j, b, c, d) for j in I if g[a, j] != 0))

    def square(slots, tail=()):
        value = 0
        for i in product(I, repeat=slots):
            lhs = lower(*i, *tail)
            if lhs == 0:
                continue
            for j in product(*(idx[a] for a in i)):
                value += lhs * lower(*j, *tail) * s.prod(gi[a, b] for a, b in zip(i, j))
        return simp(value)

    ric = s.Matrix(4, 4, lambda b, d: simp(sum(ri(a, b, a, d) for a in I)))
    scal = simp(s.trace(gi * ric))
    rsq = simp(s.trace((gi * ric)**2))
    ks = square(4)
    cc = simp(ks - 2*rsq + scal**2/3)
    e4 = simp(ks - 4*rsq + scal**2)
    box = lambda t: simp(sum(gi[i, j] *(dif(dif(t, i), j) -
                        sum(ch(a, i, j)*dif(t, a) for a in I)) for i, j in J if gi[i, j] != 0))
    return f, gi, ric, scal, rsq, ks, cc, e4, box, ch, lower, square


def plane():
    u, v, y, z = s.symbols('u v y z', real=True)
    wires = (y, z)
    p = s.Function('p')(y, z)
    f, gi, ric, R, _, _, C2, E4, box, *_ = invariants(p, (u, v, y, z))
    grad = lambda a: s.Matrix([a.diff(j) for j in wires])
    div = lambda a: sum(a[i].diff(j) for i, j in enumerate(wires))
    vgrad, H = grad(p), s.hessian(p, wires)
    q2 = vgrad.dot(vgrad)
    S = s.trace(H)
    check(R, -2*S-s.Rational(3, 2)*q2)
    check(ric[0, 0] + R/2, -S-q2/4)
    check(C2, S**2/3)
    check(E4, 4*(H+vgrad*vgrad.T/2).det())
    check(f*R, -2*div(f*vgrad)+f*q2/2)
    check(f*E4, 2*div(f*H.adjugate()*vgrad))
    check(f*box(R), div(f*grad(R)))
    psi = s.Function('psi')(y, z)
    omega = s.exp(-p/3)*psi
    check(s.exp(p/3)*(box(omega) - R*omega/6),
          s.exp(-p/3)*div(s.exp(p/3)*grad(psi))+q2*psi/36)
    print('Cartesian walls: R, G_KK, C^2, E4 and all three divergence identities verified.')
    print('Same light cones: conformal scalar-flat reduction and positive gradient term verified.')


def radial():
    u, v, r, phi = s.symbols('u v r phi', positive=True)
    p = s.Function('p')(r)
    f, gi, ric, R, ricsq, ks, C2, E4, box, ch, lower, square = invariants(p, (u, v, r, phi), radial=True)
    q = p.diff(r)
    S = q.diff(r)+q/r
    check(R, -2*S-s.Rational(3,2)*q*q)
    check(C2, S*S/3)
    check(E4*r*f, 2*(f*q*q).diff(r))
    check(box(R).coeff(p.diff(r,4)), -2)
    check((-R).diff(p.diff(r,2)), 2)
    box_R = box(R)

    def nab(i, a, b):
        return ric[a,b].diff(r)*int(i==2) - sum(ch(j,i,a)*ric[j,b]+ch(j,i,b)*ric[a,j] for j in I)

    box_Ruu = s.expand(sum(gi[a,b]*(nab(b,0,0).diff(r)*int(a==2) -
                      sum(ch(k,a,b)*nab(k,0,0)+2*ch(k,a,0)*nab(b,k,0) for k in I))
                      for a,b in J if gi[a,b] != 0))
    hess_uu = -ch(2,0,0)*R.diff(r)
    check(hess_uu, 0)
    raised = gi*ric*gi
    tidal = sum(raised[a,b]*lower(a,0,b,0) for a,b in J)
    H1 = 2*hess_uu + 2*box_R - R**2/2 - 2*R*ric[0,0]
    H2 = hess_uu - box_Ruu + box_R/2 - ricsq/2 - 2*tidal
    # Independent point-split Hadamard V0 and V1 coincidence route (m=xi=0).
    v1 = box_R/120 + R**2/288 + (ks-ricsq)/720
    v0uu = -hess_uu/40 - box_Ruu/120 - R*ric[0,0]/72 + (ric*gi*ric)[0,0]/90 - tidal/180 - square(3, (0,))/180
    DV = s.expand(-v0uu + v1 - box_R/48)
    log = s.expand((H1+2*H2)/(960*s.pi**2))
    check(log, -DV/(4*s.pi**2))
    atoms = (p, *(p.diff(r,n) for n in range(1,5)))
    keys = s.symbols('p q q1 q2 q3')
    exprs = {key:s.simplify(val.xreplace(dict(zip(atoms, keys))))
             for key,val in dict(G=ric[0,0]+R/2, R=R, box_R=box_R, H1=H1, H2=H2,
                                 V1=v1, V0_KK=v0uu, DV=DV, log=log).items()}
    return r, keys, exprs


def pp_wave():
    u, v, y, z = s.symbols('u v y z', real=True)
    h = s.Function('h')(u, y, z)
    _, _, ric, R, rsq, ks, C2, E4, _, ch, *other = invariants(h, (u, v, y, z), pp=True)
    for value in (R, rsq, ks, C2, E4):
        check(value, 0)
    for i, j in J:
        check(ric[i, j], -(h.diff(y, 2)+h.diff(z, 2))/2 if i == j == 0 else 0)
        check(ch(0, i, j), 0)  # du is parallel
    x, F = s.symbols('x F', positive=True)
    axial = s.Matrix([[-1, -F], [-F, 0]])
    assert axial/F == s.Matrix([[-1/F, -1], [-1, 0]])
    d, a = s.symbols('d a', positive=True)
    lap = lambda f:s.diff(f,d,2)+s.diff(f,d)/d
    check(lap(lap(-1/(s.pi*d**2))), -64/(s.pi*d**6))
    b = s.symbols('b', real=True)
    check(s.diff(2*s.pi/s.sqrt(a*a-b*b),a,2)/2, s.pi*(2*a*a+b*b)/(a*a-b*b)**s.Rational(5,2))
    print('Matched axial cones, pp trace zero, Ric_uu and the separated log-kernel coefficient verified.')

    # Include finite longitudinal caps without importing the v-independent vacuum formula.
    h = s.Function('P')(u, v, y, z)
    _, _, _, R, ric2, riem2, C2, E4, box, *_ = invariants(h, (u, v, y, z), pp=True)
    check(R, h.diff(v, 2))
    check(ric2, R*R/2)
    check(riem2, R*R)
    check(C2, R*R/3)
    check(E4, 0)
    check(box(R), -2*R.diff(u, v)-((h-1)*R.diff(v)).diff(v)+R.diff(y,2)+R.diff(z,2))
    print('Finite v-dependent caps: R=P_vv, C^2=R^2/3, Euler zero, and box R pure boundary at fixed u.')


if __name__ == '__main__':
    plane()
    pp_wave()
    r, keys, values = radial()
    check(values['G'], -keys[2]-keys[1]/r-keys[1]**2/4)
    for val in values.values():
        check(val.subs(dict.fromkeys(keys[1:], 0)), 0)
    print('Radial wall: both IVP principal coefficients and the flat control verified.')
    print('Minimal log term: curvature-variation and point-split coincidence formulas agree exactly.')
