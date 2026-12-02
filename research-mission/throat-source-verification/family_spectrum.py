"""Exact nonnegative scalar spectrum certificate on a continuous trace-shoot bracket."""
import json
import sys
from pathlib import Path

import sympy as S

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'optical-rn-gate-verification'))
from shoot_certificate import limits


def run():
    w=S.symbols('w');u=1-w;γ=S.Rational(1,10000); H=S.Rational(11,10)
    e=S.Rational(1,1000)  # epsilon / pi
    b=e/30;delta=e/360
    ds=(S.Rational(-1,250),S.Rational(1,250));etas=(0,S.Rational(1,8192))
    assert 1-3*(delta+2*b)-max(ds)>0  # F/u>0 for eta>0, including w=1
    polys=[]
    for eta in etas:
        for d in ds:
            F=u*u+2*eta*u*w**4+u*u*(3-2*u)*(delta*w**2-2*b*w**3)+d*u*u*w**4
            polys.append([S.Poly(p,w) for p in (F,F.diff(w),S.cancel((1-F+w*F.diff(w))/w**2))])
    margins=[]
    for j in range(32):
        left,right=S.Rational(j,32),S.Rational(j+1,32)
        bounds=[[limits(row[i],left,right) for row in polys] for i in range(3)]
        (flo,fhi),(fwlo,fwhi),(lmin,lmax)=[(min(v[0] for v in col),max(v[1] for v in col)) for col in bounds]
        assert flo>=0 and fwhi<=0
        Y=H*right*(1+fhi)/2;W=max(abs(1-flo),abs(1-fhi));Z=-right*fwlo/2
        B=18*Y**2+8*Y*W+28*Y*Z+4*W**2+8*W*Z+18*Z**2
        lo=lmin-e*B/720;hi=H**2-lmax-e*B/720
        # Residual is >= -Fw/2 + w*m; term (1-2γ)H sqrt(F) can be dropped.
        m=γ*(lmin-γ*H**2) - abs(γ*e/720-e/2160)*B
        assert min(lo,hi,m)>0
        # w=0 is controlled by -Fw/2=1; w>0 is controlled by m. Bound the entire normalized residual.
        v=-fwhi/2+left*m
        assert v>0
        margins.append((lo,hi,m,v))
    return dict(epsilon_over_pi=str(e),eta_interval_positive_open_at_zero=[str(v) for v in etas],
                d_inclusive_bracket=[str(v) for v in ds],gamma=str(γ),intervals=32,
                rational_lower_margins={k:str(min(row[i] for row in margins)) for i,k in enumerate(
                    ['H_at_0_inward','H_at_11over10_inward','w_coefficient','V0_minus_fxx_over_f_div_n2w3'])},
                proof='By the Riccati comparison the shoot H stays in [0,11/10]. Since F and Fw and L are affine in eta,d, corner Bernstein enclosures cover every intermediate value. f=(N/Ncenter)^(-gamma)>0 and the residual V0-f_xx/f is strictly positive throughout both open halves. The scalar quadratic form integral f² |(u/f)_X|² + (V0-f_xx/f)|u|² is nonnegative. eta=0 itself is not a traversable geometry.',
                not_tested='No exact mass root enclosure; no bound on renormalized mode-sum tail, no coupled gravity stability test.')


if __name__=='__main__':
    result=run()
    (HERE/'family-spectrum.json').write_bytes((json.dumps(result,indent=2)+'\n').encode())
    from fractions import Fraction
    print({k:float(Fraction(v)) for k,v in result['rational_lower_margins'].items()})
