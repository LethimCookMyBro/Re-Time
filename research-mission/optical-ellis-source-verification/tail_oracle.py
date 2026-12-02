"""Convert physical order-reduced far-field constraints to optical radius."""
from decimal import Decimal as D, localcontext
import json
from pathlib import Path


def compare(species):
    M=D("1")
    pi=D("3.141592653589793238462643383279502884197169399375105820974944")
    q=species*M/(30*pi)
    target=-6*M**3-6*q
    samples=[]
    for R in map(D,["100","1000","10000","100000"]):
        F=1-2*(M+q/R**2)/R
        dF=2*M/R**2+6*q/R**4
        phi=q/(3*R**3)
        dphi=-q/R**4
        lapse=phi.exp()*F.sqrt()
        s=R/lapse
        optical=F*(1-R*(dphi+dF/(2*F)))**2
        coefficient=s**3*(optical-1+4*M/s+3*M*M/s**2)
        samples.append(dict(R_over_M=float(R/M),extracted_cubic=float(coefficient),
                            absolute_error=float(abs(coefficient-target))))
    assert all(b["absolute_error"]<a["absolute_error"]/9 for a,b in zip(samples,samples[1:]))
    assert samples[-1]["absolute_error"]<.0003
    return dict(species_length2=float(species),target=float(target),samples=samples)


if __name__=="__main__":
    with localcontext() as ctx:
        ctx.prec=90
        result=[compare(D(0)),compare(D(".25"))]
    print(json.dumps(result,indent=2))
    Path(__file__).with_name("tail-results.json").write_text(
        json.dumps(result,indent=2)+"\n",encoding="utf-8")
