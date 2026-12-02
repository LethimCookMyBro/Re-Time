"""Rational enclosures for every regular trace-shoot solution in the stated d bracket."""
import json
from pathlib import Path

import sympy as S


def limits(poly,a,b):
    # Bernstein coefficients enclose the polynomial on the entire closed interval.
    coeff=poly.shift(a).all_coeffs()[::-1]
    n=len(coeff)-1
    terms=[c*(b-a)**i/S.binomial(n,i) for i,c in enumerate(coeff)]
    B=[sum(S.binomial(k,i)*terms[i] for i in range(k+1)) for k in range(n+1)]
    return min(B),max(B)


def run():
    w=S.symbols('w');u=1-w;eta=S.Rational(1,32768);H=S.Rational(11,10)
    polys=[]
    for d in (S.Rational(-1,250),S.Rational(1,250)):
        f=u**2+2*eta*u*w**4+u**2*(3-2*u)*(w**2/360000-2*w**3/30000)+d*u**2*w**4
        polys.append([S.Poly(v,w) for v in (f,S.cancel(f/u),f.diff(w),S.cancel((1-f+w*f.diff(w))/w**2))])
    margins=[]
    for j in range(32):
        a,b=S.Rational(j,32),S.Rational(j+1,32)
        bounds=[[min(limits(p[i],a,b)[0] for p in polys),max(limits(p[i],a,b)[1] for p in polys)] for i in range(4)]
        (flo,fhi),(Jmin,_),(fwlo,fwhi),(lmin,lmax)=bounds
        assert flo>=0 and Jmin>0
        A=H*b*(1+fhi)/2  # sqrt(F)<=(1+F)/2
        J=max(abs(1-flo),abs(1-fhi)); K=b*max(abs(fwlo),abs(fwhi))/2
        B=18*A*A+8*A*J+28*A*K+4*J*J+8*J*K+18*K*K
        # Riccati vector points inward at both ends of [0,11/10].
        low=lmin-B/720000;high=H*H-lmax-B/720000
        v=-fwhi/2-b*B/2160000   # V0/(N²w³), dropping a nonnegative term
        assert min(low,high,v)>0,(j,low,high,v)
        margins.append([low,high,v,Jmin])
    m=[min(row[i] for row in margins) for i in range(4)]
    return dict(epsilon="pi/1000",eta=str(eta),d_interval=["-1/250","1/250"],w_intervals=32,
                proof="F/u>0, 0<=H<=11/10 by Riccati comparison, V0/(N²w³)>0 on both open ends by reflection. Includes every d in bracket since F,Fw and L are affine in d. Exact rational arithmetic.",
                lower_margins={k:str(v) for k,v in zip(["H0_inward","H11over10_inward","V0_scaled","F_over_u"],m)},
                note="Covers the continuous reduced-trace solution, not proof of a mass root from an interval ODE solver or of positive-energy gravity perturbations.")
if __name__=='__main__':
    out=Path(__file__).with_name('shoot-certificate.json')
    result=run();out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(result['lower_margins'])
