"""Independent high-precision difference test of the C-infinity cap edge."""
import json
from decimal import Decimal as D, localcontext
from pathlib import Path


def edge_ratios(x):
    with localcontext() as ctx:
        ctx.prec = 300
        b, width, mass = D(45), D(".05"), D("1.15")
        step = D("1e-15")
        f_b = 1-2*mass/b

        def d1(fn,r): return (fn(r+step)-fn(r-step))/(2*step)
        def d2(fn,r): return (fn(r+step)-2*fn(r)+fn(r-step))/(step*step)

        def h(r):
            u=(r-b)/width+D(".5")
            return 1/(1+(-1/u+1/(1-u)).exp())

        def F(r): return 1-2*mass*h(r)/r
        def L(r): return 1+h(r)*((1-2*mass/r)/f_b-1)

        def contractions(r):
            f,l = F(r),L(r)
            fp,lp,lpp = d1(F,r),d1(L,r),d2(L,r)
            a=f*(lpp/(2*l)-lp*lp/(4*l*l))+fp*lp/(4*l)
            b=f*lp/(2*l*r)
            c=-fp/(2*r)
            d=(1-f)/(r*r)
            ricci=-2*a-4*b+4*c+2*d
            k=4*(a*a+2*b*b+2*c*c+d*d)
            ricci2=(a+2*b)**2+(-a+2*c)**2+2*(-b+c+d)**2
            return ricci,k-ricci2

        def scalar(r): return contractions(r)[0]
        r = b+width*(D(".5")-x)
        R, anomaly = contractions(r)
        box = F(r)*d2(scalar,r) + (
            F(r)*(d1(L,r)/(2*L(r))+2/r)+d1(F,r)/2)*d1(scalar,r)
        return float(width**2*x**4*box/R),float(abs(anomaly/R))


if __name__ == "__main__":
    candidates = [D(".05"),D(".025"),D(".0125"),D(".00625"),D(".003125")]
    rows=[]
    for x in candidates:
        q,a = edge_ratios(x)
        rows.append(dict(edge_distance_fraction=float(x), scaled_box_over_R=q, abs_anomaly_over_R=a))
        print(f"x={x}: delta^2 x^4 BoxR/R={q:.12g}; |Q/R|={a:.6g}")
    assert all(0 < 1-q["scaled_box_over_R"] < 10*q["edge_distance_fraction"] for q in rows)
    assert abs((1-rows[-1]["scaled_box_over_R"])/rows[-1]["edge_distance_fraction"]-10)<.1
    assert rows[-1]["abs_anomaly_over_R"]<1e-58
    result = Path(__file__).with_name("edge-results.json")
    result.write_text(json.dumps(rows,indent=2)+"\n",encoding="utf-8")
