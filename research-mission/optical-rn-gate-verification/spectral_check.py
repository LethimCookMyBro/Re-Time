"""Exact spatial-operator check on explicit rational trial metrics, not gravitational stability."""
import argparse
import json
from pathlib import Path

import sympy as S


def check(eta, nu, t):
    w=S.symbols("w"); u=1-w; h=u**2*(3-2*u)
    delta=S.Rational(1,360000); b=S.Rational(1,30000)
    F=u**2+2*eta*u*w**4+h*(delta*w**2-2*b*w**3)
    A=u**2+eta**2*w**4+(4*eta**2+2*eta*(1+nu))*u*w**4+h*(delta*w**2-4*b*w**3/3)+t*u**2*w**4
    # P = 12 A V_0/w^2 for x=optical length and conformal, neutral massless scalar.
    P=S.Poly(-2*A*w*(F*A.diff(w)+A*F.diff(w))+4*A*A*(1-F)
             -2*A*F*(w*w*A.diff(w,2)+2*w*A.diff(w))+F*(w*A.diff(w))**2
             -w*w*A*A.diff(w)*F.diff(w),w)
    W=S.Poly(w,w); V=P.exquo(W); f=S.Poly(F,w).exquo(S.Poly(1-w,w))
    a=S.Poly(A,w)
    assert a.eval(1)==eta**2 and f.eval(1)==2*eta and V.eval(0)==24
    zeros=[int(x.count_roots(0,1)) for x in (a,f,V)]
    assert not any(zeros[:2]) and a.eval(0)>0 and f.eval(0)>0
    cert=None
    if zeros[2]:
        # Try a positive supersolution: H>=0 if V-f_xx/f>=0 everywhere.
        for k in (2,3,4,5):
            for coeff in (S.Rational(1,2),S.Integer(1),S.Integer(2)):
                fn=1+coeff*w**k
                FR=-w**2*fn.diff(w)
                fxx=A*F*(-w**2*FR.diff(w))-(A*F).diff(w)*w**2*FR/2
                red=S.Poly(fn*P.as_expr()-12*A*S.cancel(fxx/w**2),w).exquo(W)
                if red.eval(0)>0 and red.eval(1)>0 and red.count_roots(0,1)==0:
                    cert=dict(k=k,coefficient=str(coeff),sturm_roots=0);break
            if cert:break
    return dict(eta=str(eta),nu=str(nu),t=str(t),sturm_root_counts_A_F_over_u_P_over_w=zeros,
                positive_supersolution=cert,
                numerator_degree=P.degree(),positive_potential_sufficient=(zeros[2]==0),
                reduced_potential_at_center=str(V.eval(1)),optical_curvature_K=str(eta-1-nu),
                lapse_at_center=str(eta),field="ell=0; ell>0 adds A*ell*(ell+1)/R²")


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path);p.add_argument('--t',default='0');p.add_argument('--joint-nu')
    args=p.parse_args()
    rows=[]
    for den in (4096,32768,262144,1048576):
        eta=S.Rational(1,den); nu=S.Rational(1,180000)-2*eta
        rows.append(check(eta,nu,S.Integer(0)))
    assert [r['positive_potential_sufficient'] for r in rows]==[True,True,True,False]
    if args.joint_nu:
        rows.append(check(S.Rational(1,32768),S.Rational(args.joint_nu),S.Rational(args.t)))
    doc=dict(units="a=M=1, nG*hbar/a²=pi/1000, delta=Q²/a²−1=1/360000, b=1/30000",
             proof="Exact rational Sturm root count, including endpoints after known factors removed. Positive V on open line excludes negative spectrum of the self-adjoint scalar spatial operator, not metric instabilities. A sign-changing V proves neither instability nor a bound state.",
             runs=rows)
    data=json.dumps(doc,indent=2)+'\n'
    if args.output:args.output.write_bytes(data.encode())
    else:print(data,end="")
