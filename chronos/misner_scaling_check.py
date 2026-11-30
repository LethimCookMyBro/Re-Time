"""Independent null echo double-scaling check on the published Misner–AdS3 branch."""
from __future__ import annotations
import csv
from math import asinh, exp, log, pi, sinh, sqrt
from pathlib import Path


def simpson(fun, end: float, n: int) -> float:
    h = end/n
    return h/3*(fun(0.)+fun(end)+4*sum(fun(h*i) for i in range(1,n,2))
                +2*sum(fun(h*i) for i in range(2,n,2)))


def scaling_case(nw: int, delta: float, *, grid: int, r0: float = .8, period: float = pi) -> dict:
    assert 0 < r0 < 1 and nw >= 1 and delta > 0 and grid >= 32 and grid%2==0
    ce = 8*r0/(1+sqrt(1-r0*r0))
    mu = ce*exp(-nw*period-delta)
    Y0 = 2*asinh(sqrt(r0/mu))
    def radius(y):
        return mu*sinh(y/2)**2
    def kernel(y):
        r = radius(y)
        return 1/sqrt(1-r**3/(mu+r))
    # Integrate small correction separately from Y0 to avoid cancellation in near-integer phase.
    angle = Y0 + simpson(lambda y: kernel(y)-1,Y0,grid)
    gap = angle - nw*period
    if gap <= 0: raise ValueError("No interior reception event in this model")
    lo,hi = 0.,Y0
    for _ in range(55):
        mid = (lo+hi)/2
        if simpson(kernel,mid,128)<gap: lo=mid
        else: hi=mid
    y = (lo+hi)/2
    val = simpson(lambda z: sinh(z/2)**2*kernel(z),y,grid)
    target = (sinh(delta)-delta)/2
    return {"windings":nw,"delta_fixed":delta,"grid":grid,"mu":mu,"r_received_over_mu":sinh(y/2)**2,
            "observer_time_remaining_over_mu":val,"predicted_limit":target,
            "relative_error":abs(val-target)/target,"exact_angular_excess_numerical":gap}


def run() -> Path:
    p=Path(__file__).with_name("results")/"misner_scaling.csv"
    p.parent.mkdir(parents=True,exist_ok=True)
    rows=[scaling_case(n,d,grid=g) for d in (.5,1.,2.)
          for n in (2,4,6,8,12,20) for g in (512,2048,8192)]
    with p.open("w",encoding="utf-8",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    example=next(r for r in rows if r["windings"]==8 and r["delta_fixed"]==1 and r["grid"]==8192)
    print(f"{len(rows)} rows; n=8, delta=1, tau_remaining/mu={example['observer_time_remaining_over_mu']:.12g}; "
          f"limit={example['predicted_limit']:.12g}; relative_error={example['relative_error']:.3g}")
    return p


if __name__=="__main__":
    run()
