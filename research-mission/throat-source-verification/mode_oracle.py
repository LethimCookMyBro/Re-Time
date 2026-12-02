"""Center loads on the trace shoot. Matched BR discretization is a numerical
control variate, not a covariant subtraction or a renormalized stress tensor."""
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial import Polynomial as Poly

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'optical-rn-gate-verification'
sys.path.insert(0, str(SOURCE))
from trace_shoot import fit, shoot

REF = json.loads((SOURCE / 'shoot-results.json').read_bytes())['runs'][4]


@lru_cache(maxsize=16)
def metric_for(eta=None):
    """Same epsilon/normalized ADM mass, d refitted at each new flare."""
    if eta is None or eta==REF['eta']:
        return REF
    if not math.isfinite(eta) or eta<=0:
        raise ValueError('positive finite eta required')
    return fit(REF['epsilon'],eta,REF['steps'])


def _coords(ells, qs):
    l, q = np.asarray(ells), np.asarray(qs, dtype=float)
    if (l.ndim != 1 or q.ndim != 1 or not l.size or not q.size or
            not np.all(np.isfinite(q)) or np.any(q < 0) or
            not np.all(np.isfinite(l)) or np.any(l < 0) or np.any(l != np.floor(l))):
        raise ValueError('nonempty vectors of integer ell>=0 and finite q>=0 required')
    return l.astype(int), q


def br_loads(ells, qs):
    """Global BR fast falloff, Euclidean time noncompact; rows ell, columns q."""
    l, q = _coords(ells, qs)
    v = np.divide(q, np.tanh(np.pi*q/2), out=np.full_like(q, 2/np.pi), where=q!=0)
    rows = [v]
    for j in range(1, int(max(l))+1):
        rows.append((q*q+j*j)/rows[-1])
    return np.asarray(rows)[l]


@lru_cache(maxsize=8)
def _profile(steps, d, eta):
    p = shoot(d, REF['epsilon'], eta, steps, save=True, profile=True)
    # V0=N² w³ [H sqrt(F)-Fw/2+R4/(6w³)], apart from the limit w=0.
    w = p['w']
    B = p['H']*np.sqrt(p['F']) - p['fw']/2 + np.divide(
        p['R4'], 6*w**3, out=np.zeros_like(w), where=w>0)
    return p, B


def _interp(v, data, vv):
    """Six-point Newton interpolation on the equally spaced shoot v nodes."""
    t = vv/v[1]
    i = np.clip(np.floor(t).astype(int)-2, 0, len(v)-6)
    z = t-i
    coef, out = 1.,data[i].copy()
    for j in range(1,6):
        coef=coef*(z-j+1)/j
        data=np.diff(data)
        out+=coef*data[i]
    return out


@lru_cache(maxsize=24)
def _cells(n, cut, steps, d, eta, gamma=0., signed_static=False):
    p, B = _profile(steps, d, eta)
    v = p['v']
    vm = math.asinh(math.sqrt(.5/(2*eta)))
    dv, per = vm/n, n//16
    vi = (np.arange(n)+.5)*dv
    logw = -math.log(2)*(1+(np.arange((cut-1)*per)+.5)/per)
    wo = np.exp(logw)
    vv = np.r_[vi, np.arcsinh(np.sqrt((1-wo)/(2*eta)))]
    ww = np.r_[1-2*eta*np.sinh(vi)**2, wo]
    scale = np.exp(_interp(v, np.log(p['N']/p['N'][0]), vv))
    h = np.r_[dv/(scale[:n]*_interp(v,p['inv_yv'],vi)),
              math.log(2)/per/(scale[n:]*wo*np.sqrt(_interp(v,p['F'],vv[n:])))]
    ang = (scale*ww)**2
    if gamma:
        # f=n^-gamma, W=u/f, K=-f² W_X/W. f(0)=1 and f_X(0)=0.
        # In a frozen cell h'=h/f², P'=f⁴*(q²+V-f_XX/f).
        W=Poly([0,1]); U=1-W; eps=REF['epsilon']
        pert=2*eta*U*W**4+U**2*(3-2*U)*(eps/(360*math.pi)*W**2-2*eps/(30*math.pi)*W**3)+d*U**2*W**4
        L=1+Poly((W*pert.deriv()-pert).coef[2:])
        w,H=p['w'],p['H']
        z=np.sqrt(p['F'])
        Y=-H*w*z; K=w*p['fw']/2; J=1-p['F']
        curv=18*Y*Y+8*Y*J+28*Y*K+4*J*J+8*J*K+18*K*K
        B=B+gamma*(w*(L(w)+eps/(720*math.pi)*curv-gamma*H**2)-2*H*z)
    pot0 = ang*ww*_interp(v,B,vv)
    if (not signed_static and np.min(pot0)<=0) or np.min(h)<=0:
        raise ArithmeticError('nonpositive probe cell')
    # Global BR in proper length y=2v, X=atan(sinh(y)).
    # The real collar approaches this chart, not the BR endpoint physics.
    ch = np.cosh(2*vi)
    edge=2*math.atan(math.exp(-2*vm))
    if gamma:
        r=scale**(-2*gamma); rb=ch**(-2*gamma)
        b0=(gamma+(gamma-gamma**2)*np.sinh(2*vi)**2)*rb**2
        return h/r,pot0*r**2,ang*r**2,2*dv/(ch*rb),ch**2*rb**2,edge,r**2,rb**2,b0
    return h,pot0,ang,2*dv/ch,ch*ch,edge,None,None,None


def _prop(load, h, p):
    t = np.tanh(h*p)
    a = np.divide(t,p,out=np.full_like(p,h),where=p!=0)
    return (load+p*t)/(1+load*a) if load is not None else 1/a


def _single(l, q, n, cut, steps, d, boundary, matched, eta, gamma):
    L, q2 = (l*(l+1.))[:,None], q[None,:]**2
    h,p0,ang,bh,bang,edge,ar,brw,b0 = _cells(n,cut,steps,d,eta,gamma)
    v = np.zeros((len(l),len(q))) if boundary=='N' else None
    for j in range(len(h)-1,(n if matched else 0)-1,-1):
        v = _prop(v,h[j],np.sqrt((ar[j]*q2 if gamma else q2)+p0[j]+ang[j]*L))
    if not matched:
        return v
    # At BR X=pi/2-edge, exact s wave, and first subleading Frobenius
    # coefficient for ell>=1. O(edge³) local error is attenuated inwards.
    br = (l[:,None]+1.)/edge + edge*(q2+L/3)/(2*l[:,None]+3)
    br[l==0] = np.divide(q,np.tanh(q*edge),out=np.full_like(q,1/edge),where=q!=0)
    if gamma: br=math.sin(edge)**(2*gamma)*(br-gamma/math.tan(edge))
    diff = v-br
    # Propagate the algebraic difference, not two almost identical large
    # loads. F(P,a,G)=(G+P*a)/(1+G*a); a=tanh(h*sqrt(P))/sqrt(P).
    for j in range(n-1,-1,-1):
        deltaP = p0[j]+(ang[j]-bang[j])*L
        if gamma:
            deltaP=deltaP+(ar[j]-brw[j])*q2-b0[j]
            pa=np.sqrt(ar[j]*q2+p0[j]+ang[j]*L)
            pb=np.sqrt(brw[j]*q2+b0[j]+bang[j]*L)
        else:
            pb=np.sqrt(q2+bang[j]*L)
            pa=np.sqrt(q2+p0[j]+ang[j]*L)
        ta, tb = np.tanh(h[j]*pa), np.tanh(bh[j]*pb)
        aa = ta/pa
        ab = np.divide(tb,pb,out=np.full_like(pb,bh[j]),where=pb!=0)
        ma, mb = 1+br*aa, 1+br*ab
        kept = diff*(1-ta)*(1+ta)/(ma*(1+(br+diff)*aa))
        diff = kept + deltaP*aa/ma + (pb-br)*(pb+br)*(aa-ab)/(ma*mb)
        br = (br+pb*tb)/mb
    return diff


def _extrap(l,q,n,cut,steps,order,d,boundary,matched,eta=None,method='direct'):
    levels = order//2
    if (order not in (2,4,6,8) or not isinstance(n, int) or n%(16*2**(levels-1))
            or n<16*2**(levels-1) or not isinstance(cut,int) or not 2<=cut<=48
            or steps<64 or boundary not in ('N','D')):
        raise ValueError('require order 2/4/6/8, nested mesh divisible by 16, cut=2..48, N/D end')
    l,q = _coords(l,q)
    eta = REF['eta'] if eta is None else eta
    d = metric_for(eta)['d'] if d is None else d
    if method not in ('direct','factorized'): raise ValueError('method must be direct or factorized')
    row = [_single(l,q,n//2**j,cut,steps,d,boundary,matched,eta,0.0001 if method=='factorized' else 0.)
           for j in reversed(range(levels))]
    for k in range(1,levels):
        row = [b+(b-a)/(4**k-1) for a,b in zip(row,row[1:])]
    return row[0]


def delta_loads(ells, qs, *, n=4096, cut=26, steps=8192, order=6, d=None, boundary='N', eta=None,method='direct'):
    """D_actual-D_BR, Richardson on matched midpoint transfers, n=finest collar."""
    return _extrap(ells,qs,n,cut,steps,order,d,boundary,True,eta,method)


def loads(ells, qs, **kwargs):
    return br_loads(ells,qs)+delta_loads(ells,qs,**kwargs)


def _signed_static(n,eta,d):
    """Independent raw zero-energy s wave: trig (negative V) and tanh (V>=0)."""
    h,V,*_=_cells(n,30,8192,d,eta,signed_static=True)
    root=np.sqrt(abs(V)); x=h*root
    if np.max(x[V<0],initial=0.)>=np.pi/2: raise ArithmeticError('negative interval too wide')
    a=np.divide(np.where(V<0,np.tan(x),np.tanh(x)),root,out=h.copy(),where=root!=0)
    D=0.
    for t,p in zip(a[::-1],V[::-1]):
        if 1+t*D<=0: raise ArithmeticError('zero of the propagated solution')
        D=(D+t*p)/(1+t*D)
    return D


def family_checks():
    ell=[0,1,2,3,5,8,12,20,30]; q=[0.,.25,1.,2.,4.,8.,12.,20.,30.]
    rows=[]
    for den in (8192,32768,131072,262144,1048576,4194304):
        eta=1/den; ref=metric_for(eta); d=ref['d']
        def factor(n,**opts): return delta_loads(ell,q,n=n,eta=eta,method='factorized',**opts)
        a,b=factor(4096),factor(8192)
        edge=factor(8192,cut=30,boundary='D')
        s=[_signed_static(n,eta,d) for n in (2048,4096,8192)]
        fourth=[s[i]+(s[i]-s[i-1])/3 for i in (1,2)]
        signed=fourth[1]+(fourth[1]-fourth[0])/15
        dif=float(abs(signed-2/np.pi-b[0,0]))
        raw=None
        if ref['min_sampled_V0_over_N2w3']>0:
            raw=float(np.max(abs(delta_loads(ell,q,n=8192,eta=eta)-b)))
            assert raw<2e-14
        mesh=float(np.max(abs(a-b))); outer=float(np.max(abs(edge-b)))
        assert mesh<2e-12 and outer<1e-13 and dif<2e-12
        rows.append(dict(eta_denominator=den,fit_d=d,mass_slip=ref['mass_slip'],
                    sampled_min_V0_scaled=ref['min_sampled_V0_over_N2w3'],delta_D00=float(b[0,0]),
                    all_81_direct_factorized_max=raw,n4096_n8192=mesh,N_cut26_vs_D_cut30=outer,
                    signed_raw_static_load=signed,vs_factorized_static=dif))
    return dict(ells=ell,q=q,gamma=0.0001,rows=rows,
                note='Weighted positivity certificate is separate. Signed static check uses exact local cell transfers on the unfactorized sampled potential, not an analytic continuum load.')


@lru_cache(maxsize=16)
def optical_jets(br=False,eta=None,d=None):
    """Taylor coefficients in X at reflection, potential = ell(ell+1)*A + C."""
    m = 8
    def mul(a,b): return (a*b).cutdeg(m)
    def inv(a):
        coeff = [1/a.coef[0]]
        for i in range(1,m+1):
            coeff.append(-sum(a.coef[j]*coeff[i-j] for j in range(1,min(i,a.degree())+1))/a.coef[0])
        return Poly(coeff)
    def pad(a): return np.pad(a.coef,(0,m+1-len(a.coef)))
    if br:
        cos = Poly([(-1)**(j//2)/math.factorial(j) if j%2==0 else 0 for j in range(m+1)])
        return pad(inv(mul(cos,cos))),np.zeros(m+1)

    u0 = Poly([0,1])
    w0 = 1-u0
    e=REF['epsilon']; eta=REF['eta'] if eta is None else eta
    d=metric_for(eta)['d'] if d is None else d
    F = (u0*u0+2*eta*u0*w0**4+u0**2*(3-2*u0)*(e/(360*np.pi)*w0**2
        -2*e/(30*np.pi)*w0**3)+d*u0**2*w0**4)
    Fu = F.deriv()
    # X is N0 times asymptotically normalized optical distance, n=N/N0,
    # z=dR/dy (signed), u=1-1/R. No coordinate singularity at u=z=0.
    U,Z,H,n = [Poly([a]) for a in (0.,0.,0.,1.)]
    def rhs(U,Z,H,n):
        W = 1-U; w2=mul(W,W); f=F(U).cutdeg(m); fu=Fu(U).cutdeg(m)
        Y, K, J = -mul(mul(H,W),Z), -mul(W,fu)/2, 1-f
        B = 18*(mul(Y,Y)+mul(K,K))+8*(mul(Y,J)+mul(K,J))+28*mul(Y,K)+4*mul(J,J)
        nw2=mul(n,w2)
        L=mul(1-f-mul(W,fu),inv(w2))
        A=mul(mul(n,W),mul(n,W)); C=mul(mul(A,W),mul(H,Z)+fu/2-e/(2160*np.pi)*mul(W,B))
        return (mul(nw2,Z), mul(nw2,fu)/2, mul(nw2,L+e/(720*np.pi)*B-mul(H,H)), mul(nw2,mul(n,H))), A,C
    for i in range(m):
        rhsrow,_,_=rhs(U,Z,H,n)
        U,Z,H,n=[Poly(np.r_[pad(a)[:i+1],pad(b)[i]/(i+1)]) for a,b in zip((U,Z,H,n),rhsrow)]
    _,A,C=rhs(U,Z,H,n)
    assert np.all(pad(A)[1::2]==0) and np.all(pad(C)[1::2]==0)
    return pad(A),pad(C)


@lru_cache(maxsize=16)
def laurent_polynomials(br=False,eta=None,d=None):
    """Ascending polynomials d_j(v), D=k+d1/k+d3/k³+d5/k⁵+d7/k⁷.

    k²=q²+(ell+1/2)², v=(ell+1/2)²/k². Riccati, local UV only.
    """
    A,C = optical_jets(br,eta,d)
    # x-Taylor coefficients below are polynomials in v; at x=0 p=1.
    m=len(A)-1; v=Poly([0,1]); p=[Poly([1.])]; ip=[Poly([1.])]
    def prod(a,b,j): return sum((a[t]*b[j-t] for t in range(max(0,j+1-len(b)),min(j+1,len(a)))),Poly([0.]))
    for j in range(1,m+1):
        p.append((v*A[j]-prod(p,p,j))/2)
        ip.append(-prod(p,ip,j))
    # D^2-D'=k²*p²+(C-A/4), D=k*p+b0+b1/k+... .
    # Each Riccati step consumes one optical derivative.
    b=[]
    out={}
    for r in range(m):
        last=b[-1] if b else p
        num=[]
        for j in range(m-r):
            c=(j+1)*last[j+1]
            if r==1: c+=C[j]-A[j]/4
            for t in range(r): c-=prod(b[t],b[r-1-t],j)
            num.append(c)
        b.append([prod(ip,num,j)/2 for j in range(m-r)])
        if r%2:
            out[r]=b[-1][0].coef.copy()
        else:
            assert not np.any(b[-1][0].coef)
    return out


def asymptotic_coeffs(v, br=False,eta=None,d=None):
    """Stack d1,d3,d5,d7 evaluated at the angular fraction v."""
    return np.stack([np.polynomial.polynomial.polyval(v,p) for p in laurent_polynomials(br,eta,d).values()])


def _wkb_checks(ell,q,delta):
    p, pb = laurent_polynomials(),laurent_polynomials(True)
    assert np.max(abs(pb[1]-[-1/8,1/4]))<1e-15
    L=np.array(ell)[:,None]+.5
    k=np.hypot(L,np.array(q)); v=(L/k)**2
    delta_approx=np.zeros_like(k)
    coefs={}
    by_order={}
    for r in (1,3,5,7):
        diff=np.polynomial.polynomial.polysub(p[r],pb[r])
        coefs[r]=dict(actual=p[r].tolist(),BR=pb[r].tolist(),delta=diff.tolist())
        delta_approx+=np.polynomial.polynomial.polyval(v,diff)/k**r
        by_order[r]=[float(np.max(abs((delta_approx-delta)[k>=threshold]))) for threshold in (8.,16.,28.)]
    assert by_order[7][0]<by_order[1][0] and by_order[7][-1]<5e-11
    return dict(convention='k²=q²+(ell+1/2)²; v=(ell+1/2)²/k². D=k+sum d_j(v)/k^j. Polynomials ascending in v.',
                optical_A_and_C_even_Taylor_actual=[a[::2].tolist() for a in optical_jets()],
                polynomials=coefs,sampled_k_thresholds=[8,16,28],actual_minus_BR_WKB_max_errors=by_order,
                limitation='Empirical errors on the stated finite grid, not a global remainder bound; local large-k series, not a renormalization prescription.')

def run():
    ell = [0,1,2,3,5,8,12,20,30]
    q = [0.,.25,1.,2.,4.,8.,12.,20.,30.]
    ns = (512,1024,2048,4096,8192)
    deltas = [delta_loads(ell,q,n=n) for n in ns]
    fine = deltas[-1]
    physical = br_loads(ell,q)+fine
    changes = [float(np.max(abs(b-a))) for a,b in zip(deltas,deltas[1:])]
    direct = _extrap(ell,q,ns[-1],26,8192,6,None,'N',False)
    profile = delta_loads(ell,q,n=ns[-1],steps=16384)
    other = delta_loads(ell,q,n=ns[-1],cut=30,boundary='D')
    droot = json.loads((SOURCE/'shoot-results.json').read_bytes())['runs'][2]['d']
    root = delta_loads(ell,q,n=ns[-2],d=droot)
    old = json.loads((SOURCE/'probe-results.json').read_bytes())
    old_mid = np.asarray(old['refinements'][-1]['midpoint'])
    lowdiff = float(np.max(abs(physical[:3,[0,1,2,4]]-old_mid)))
    tests = dict(same_mesh_order6_matched_vs_unmatched_max_abs=float(np.max(abs(physical-direct))),
                 refined_profile_max_abs=float(np.max(abs(profile-fine))),
                 changed_outer_cut_and_boundary_max_abs=float(np.max(abs(other-fine))),
                 prior_800_step_mass_root_vs_3200_max_abs=float(np.max(abs(root-deltas[-2]))),
                 prior_12_raw_midpoints_max_abs_difference=lowdiff)
    assert changes[-1]<2e-10 and tests['refined_profile_max_abs']<3e-10
    assert tests['changed_outer_cut_and_boundary_max_abs']<5e-10
    assert tests['same_mesh_order6_matched_vs_unmatched_max_abs']<5e-8 and lowdiff<3e-7
    assert np.all(np.diff(physical,axis=0)>0) and np.all(np.diff(physical,axis=1)>0)
    return dict(field='one massless conformally coupled scalar on the reflection-symmetric trace shoot; positive Euclidean decay at either AF end',
                convention='X=N0 times optical distance, q=zeta/N0, a=1, D=-u_X/u, center N0*g=1/(2D); rows ell, columns q',
                source_sha256=hashlib.sha256((SOURCE/'shoot-results.json').read_bytes()).hexdigest(),
                metric={k:REF[k] for k in ('d','epsilon','eta','normalized_N0')},
                comparison_root=droot,ell=ell,q=q,finest_n=ns[-1],order=6,outer_radius=2**26,
                profile_steps=8192,finest_D=physical.tolist(),D_minus_BR= fine.tolist(),
                matched_mesh_sequence=list(ns),successive_max_abs_changes=changes,checks=tests,wkb=_wkb_checks(ell,q,fine),
                limitation='Finite sampled modes and empirical continuum/cutoff controls, not uniform bounds or covariant renormalization. BR is a numerical control only; its stress must not be inferred by summing bare differences.')


if __name__=='__main__':
    if sys.argv[1:]==['--check-family']:
        print(json.dumps(family_checks(),indent=2,allow_nan=False))
        sys.exit(0)
    data = run()
    out = HERE/'mode-results.json'
    out.write_bytes((json.dumps(data,indent=2,allow_nan=False)+'\n').encode())
    assert json.loads(out.read_bytes())==json.loads(json.dumps(data))
    print('mesh changes',data['successive_max_abs_changes'])
    print('checks',data['checks'])
