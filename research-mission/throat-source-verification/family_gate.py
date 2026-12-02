"""Fixed-epsilon family: exact center trace defect and weighted scalar spectral bound."""
from pathlib import Path
import sys
import sympy as S

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'optical-rn-gate-verification'))
from shoot_certificate import limits


def main():
    Q=S.Rational
    w=S.symbols('w'); u=1-w; k=Q(1,360000); tail=12*k; top=Q(1,32768); dmax=Q(1,250)
    lo,hi=[],[]
    for eta in (0,top):
        for d in (-dmax,dmax):
            f=u**2+2*eta*u*w**4+u**2*(3-2*u)*(k*w**2-2*tail*w**3)+d*u**2*w**4
            l=S.cancel((1-f+w*f.diff(w))/w**2)
            fr,df,lr=(limits(S.Poly(v,w),0,1) for v in (f,f.diff(w),l))
            assert fr[0]>=0 and fr[1]<=1 and df[0]>=-2 and df[1]<=0
            lo.append(lr[0]);hi.append(lr[1])
    assert 1-dmax-6*tail>0  # F/u^2 on the open interval; the eta term only increases it.
    Llo,Lhi=min(lo),max(hi)
    h=Q(11,10)
    # B=16*(Y+Z+W/4)^2+2*(Y-Z)^2+3*W^2. |Y|<=h, |Z|,|W|<=1.
    Bhi=16*(h+1+Q(1,4))**2+2*(h+1)**2+3
    assert Llo>0 and Lhi+k*Bhi/2<h*h
    margin=Llo/2-h*h/4
    assert margin>Q(196,1000)
    # S'' computed from the already-solved reduced trace. Every Pp term is negative.
    assert 1-2*top>0 and -1+11*top-3*k+6*tail+dmax<0
    assert min(8-28*top,8-36*top,8-8*top)>0 and 1-3*top>0
    trace_upper=-2*k**2*(1-3*top)*(4-8*top)
    print(f"L range [{Llo}, {Lhi}]; weighted scalar form coefficient >= {margin} ({float(margin):.12g})")
    print(f"exact raw trace residual <= {trace_upper} ({float(trace_upper):.12g}); limit {-8*k**2*(1+k)}")
    print("all 0<eta<=1/32768, |d|<=1/250; no mass root, spectral gap or stress inferred")


if __name__=='__main__':
    main()
