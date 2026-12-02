"""Center DtN of the complete normalized optical ERN bridge, minus exact BR loads.

v=log z, X=(sinh(v)+v)/2, s=dX/dv=(1+cosh(v))/2. Rescaling
the canonical optical radial mode u=sqrt(s)*w gives the exact ODE
w_vv=[(ell+1/2)^2 + q^2 s(v)^2]w. At the center D=-w_v/w=-u_X/u.
"""
import json
import math
from pathlib import Path

import numpy as np

from mode_oracle import _coords, br_loads


def _bridge(ell, q, n, cut, boundary):
    lam = (ell+.5)[:, None]
    q2 = q[None, :]**2
    ma = np.hypot(lam, q[None, :])
    nonzero = q[q>0]
    if not len(nonzero):
        return np.broadcast_to(lam, ma.shape).copy()
    # Truncate after >=40 evanescence lengths if all momenta are large;
    # grade cells so the shortest mode has many points near the center.
    end = min(cut*math.log(2), 40/math.hypot(min(ell)+.5,min(nonzero)))
    h0 = 1/max(1.,float(np.max(ma)))
    knots = h0*np.expm1(np.linspace(0, math.log1p(end/h0), n+1))
    h = np.diff(knots)
    s = (1+np.cosh((knots[:-1]+knots[1:])/2))/2
    # Track D-sqrt(lambda^2+q^2), not D. In the local constant-k cell
    # F(b+e)-b=[e(1-b*T)+(k^2-b^2)T]/[1+(b+e)T], T=tanh(kh)/k.
    # Rewrite as a damped term plus a particular solution for stability at kh>>1.
    e = -ma.copy() if boundary=='N' else None
    for sj,hj in zip(s[::-1],h[::-1]):
        pp = np.hypot(lam,q[None,:]*sj)
        th=np.tanh(pp*hj); a=th/pp; de=q2*((sj-1)*(sj+1))
        if e is None: e=1/a-ma
        else:
            base=1+ma*a
            e = e*(1-th)*(1+th)/(base*(base+e*a)) + de*a/base
    result=ma+e
    result[:,q==0]=lam
    return result


def delta_loads(ells, qs, *, n=4096, cut=26, order=6, boundary='N', steps=None, d=None):
    """Rows ell, columns q. n=finest graded cells; cut limits log(z) to cut*log(2).
    steps is accepted for compatibility (analytic geometry); d must remain None.
    """
    if (d is not None or order not in (2,4,6,8) or boundary not in ('N','D')
        or not isinstance(n,int) or n<32 or n%2**(order//2-1) or not 3<=cut<=48):
        raise ValueError('n>=32 nested cells, order=2/4/6/8, cut=3..48, boundary=N/D, no shoot d')
    l,q=_coords(ells,qs)
    data=[_bridge(l,q,n//2**j,cut,boundary) for j in reversed(range(order//2))]
    for j in range(1,order//2):
        data=[b+(b-a)/(4**j-1) for a,b in zip(data,data[1:])]
    return data[0]-br_loads(l,q)


def laurent_polynomials():
    """Ascending coefficients in v=(ell+1/2)^2/k^2 of D=k+sum d_i(v)/k^i."""
    return {j:np.asarray(a,dtype=float)/b for j,(a,b) in {
        1:((1,-1),8),3:((-9,28,-19),128),5:((149,-861,1343,-631),1024),
        7:((-20485,182464,-475710,488048,-174317),32768)}.items()}


def _symbolic_coeffs(v):
    # Independent exact-rational recurrence in log z, where the potential is
    # just k^2 p^2 and p^2=v+(1-v)(3+4 cosh x+cosh 2x)/8.
    from fractions import Fraction as F
    m=8
    def prod(a,b,j): return sum((a[i]*b[j-i] for i in range(max(0,j+1-len(b)),min(j+1,len(a)))),F(0))
    p=[F(1)]; ip=[F(1)]
    for j in range(1,m+1):
        c=(1-v)*F(4+2**j,8*math.factorial(j)) if j%2==0 else 0
        p.append((c-prod(p,p,j))/2)
        ip.append(-prod(p,ip,j))
    b=[]; out={}
    for r in range(m):
        last=b[-1] if b else p
        num=[(j+1)*last[j+1]-sum(prod(b[i],b[r-1-i],j) for i in range(r)) for j in range(m-r)]
        b.append([prod(ip,num,j)/2 for j in range(m-r)])
        if r%2: out[r]=b[-1][0]
        else: assert b[-1][0]==0
    return out


def _rk(l,q,n):
    """Independent RK4 in original X Riccati (not w), on log z with smooth end."""
    v=math.acosh(max(1,120/q-1)); h=v/n
    m=math.sqrt(q*q+l*(l+1)/((1+math.cosh(v))/2)**2)
    def rev(x,m):
        s=(1+math.cosh(x))/2
        return s*(q*q + (l*(l+1)+.5/s)/s**2 - m*m)
    for j in range(n):
        x=v-j*h
        a=rev(x,m); b=rev(x-h/2,m+h*a/2); c=rev(x-h/2,m+h*b/2)
        e=rev(x-h,m+h*c)
        m+=h*(a+2*b+2*c+e)/6
    return m


def run():
    ell=[0,1,2,6,18,45]; q=[0.,.025,.3,1.,4.,16.,48.]
    ns=[256,512,1024,2048,4096]
    vals=[delta_loads(ell,q,n=n) for n in ns]
    D=vals[-1]+br_loads(ell,q)
    changes=[float(np.max(abs(b-a))) for a,b in zip(vals,vals[1:])]
    assert np.allclose(D[:,0],np.asarray(ell)+.5,atol=2e-14,rtol=0)
    rk={}
    for li,qi in [(0,1),(1,2),(2,3),(3,4),(4,5),(5,6)]:
        rr=_rk(ell[li],q[qi],2**15)
        rk[f'{ell[li]},{q[qi]}']=dict(D_RK4=rr,minus_transfer=rr-D[li,qi])
    outer=float(np.max(abs(delta_loads(ell,q,n=4096,cut=30,boundary='D')-vals[-1])))
    assert changes[-1]<4e-11 and outer<2e-10 and max(abs(x['minus_transfer']) for x in rk.values())<1e-10
    from fractions import Fraction as F
    polys=laurent_polynomials()
    for v in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
        cc=_symbolic_coeffs(v)
        for j,b in polys.items(): assert sum(v**i*F(x) for i,x in enumerate(b))==cc[j]
    assert all(sum(p)==0 for p in polys.values())
    lam=np.asarray(ell)[:,None]+.5; k=np.hypot(lam,q); v=(lam/k)**2
    test=k.copy(); errors={}
    for j,p in polys.items():
        test+=np.polynomial.polynomial.polyval(v,p)/k**j
        errors[j]=[float(np.max(abs(test-D)[k>=threshold])) for threshold in (8.,16.,28.)]
    assert errors[7][1]<2e-10 and errors[7][-1]<1e-11
    return dict(WKB_max_errors_at_k_ge_8_16_28=errors,convention='a=center lapse=1 optical units. X=(sinh(v)+v)/2, s=(1+cosh(v))/2. Actual ERN-optical DtN, positive frequency two-ended ground state; BR only numerical reference.',ell=ell,q=q,n=ns,order=6,D=D.tolist(),successive_max_changes=changes,outer_variation_max=outer,RK4_checks=rk,limitation='Finite grids and empirical refinements, not uniform tail certificates or a renormalized stress.')
if __name__=='__main__':
    r=run()
    p=Path(__file__).with_name('bridge-mode-results.json')
    p.write_bytes((json.dumps(r,indent=2,allow_nan=False)+'\n').encode())
    assert json.loads(p.read_bytes())==json.loads(json.dumps(r))
    print('mesh changes',r['successive_max_changes'],'outer',r['outer_variation_max'])
    print('max RK4 difference',max(abs(x['minus_transfer']) for x in r['RK4_checks'].values()))
