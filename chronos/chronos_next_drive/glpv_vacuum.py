"""Asymptotic vacuum audit of the fixed MRV GLPV reconstruction."""
from __future__ import annotations

import argparse
import json
from decimal import Decimal as D, localcontext
from pathlib import Path


def tail(rho, tau=100, ell=8):
    """Signed ends share metric and gradient-square magnitudes (u=0)."""
    with localcontext() as ctx:
        ctx.prec=85
        rho,tau=D(str(rho)),D(str(tau))
        if not 0<rho<=70 or tau<=0 or not isinstance(ell,int) or ell<2:
            raise ValueError("requires 0<|r|/tau<=70, tau>0 and ell>=2")
        q=(-rho).exp()
        q2=q*q
        n=1+q+q2
        J=rho+n.ln()
        p=(1-q2)/n
        p1=q*(1+4*q+q2)/n**2
        p2=-q*((1+8*q+3*q2)/n**2-2*(q+4*q2+q*q2)*(1+2*q)/n**3)
        sech=2*q/(1+q2)
        tanh=(1-q2)/(1+q2)
        B=1+sech
        B1=-sech*tanh
        B2=sech*(1-2*sech**2)
        X=-B*sech**4/(2*tau**2)
        k=B1/B-4*tanh

        # Eq. (71), not the separately printed expression in Eq. (78).
        bracket=B*p1+B1*p/2
        F=B*p*p+J*bracket
        F1=B1*p*p+2*B*p*p1+p*bracket+J*(3*B1*p1/2+B*p2+B2*p/2)
        W=sech/4
        W1=B1/4
        S=(F-1)/2
        U=(S+4*W)/2
        A2=((F1+4*W1)/k-3*U)/4
        A1=U-2*A2
        A0=S-U+A2
        E=(A1+6*A2-8*W)/4
        C=W-E
        # We store x^2 f40 and x^3 f41, not the unweighted couplings.
        coeff=(A0,A1,A2,C,E)

        R=1-2*sech
        P1=(R-2*J*B1/p-J*R*(B1/(2*B)+p1/p)/p)/2
        delta=2*P1-F
        j2=ell*(ell+1)
        Z=2*p*p*(j2-2)*F*delta/(J**2*sech**4*(j2*P1-F))
        Xc=Z*X
        h=B*p*p
        h1=B1*p*p+2*B*p*p1
        Gtt=(1-h-J*h1/p)/(tau*J)**2
        return dict(rho=rho,q=q,J=tau*J,X=X,F=F,P1=P1,delta=delta,Z=Z,Xc=Xc,
                    F4_can=W/Xc**2,h=h,Gtt=Gtt,coeff=coeff,k=k,c_r2=1/(1+sech))


def tensor_coefficients(coeff,v):
    """At fixed field set X=v*X_bg. Same physical metric and spacelike gradient."""
    a0,a1,a2,c,e=coeff
    return 1+2*(a0+a1*v+a2*v*v),1+2*(a0-a1*v+(4*c-3*a2)*v*v+4*e*v**3)


def audit(rho,tau=100,ell=8):
    with localcontext() as ctx:
        ctx.prec=85
        b=tail(rho,tau,ell)
        x,q=b["rho"],b["q"]
        root=(q.ln()/3).exp()
        paths={}
        for label,c in (("background",root),("positive_limit",D(".25")),
                        ("negative_limit",D(".5"))):
            v=c/root
            F,H=tensor_coefficients(b["coeff"],v)
            paths[label]=dict(v=float(v),Xpi=float(v*b["X"]),Xcan=float(v*b["Xc"]),
                              twoG4=float(F),H=float(H),radial_c2=float(H/F))
        from math import isfinite
        ratios=dict(K_time=float(b["delta"]/(4*(x-1)*q)),Z=float(b["Z"]*x*q**3),
                    F4_can=float(b["F4_can"]*128*q/(x*x*D(tau)**4)),
                    Gtt=float(b["Gtt"]*x*D(tau)**2/q**2))
        assert all(map(isfinite,ratios.values()))
        return dict(rho=float(x),ell=ell,tau=tau,ratios=ratios,
                    coeff_over_q=[float(t/q) for t in b["coeff"]],paths=paths)


def run():
    rows=[audit(x) for x in (8,12,20,32,45,60)]
    for row in rows:
        c=row["paths"]["negative_limit"]
        print(f"rho={row['rho']:g}: Zscaled={row['ratios']['Z']:.9g}; "
              f"F4_can scaled={row['ratios']['F4_can']:.9g}; "
              f"Gtt scaled={row['ratios']['Gtt']:.9g}; "
              f"twoG4={c['twoG4']:.9g}; H={c['H']:+.9g}; Xcan={c['Xcan']:.3g}")
    return dict(scope="both ends of symmetric metric reconstruction; off-branch tensor principal tests and local on-branch Schur norm; not an on-shell interaction scale",rows=rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
