"""Reproduce mean tuning, station noise, null-limit and retarded-payload discriminators."""
import hashlib
import json
import math
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
root=here.parents[1]
drive=root/"chronos/chronos_next_drive"
sys.path.insert(0,str(drive))
from helical_vacuum import (MINKOWSKI, SPECIES, antiperiodic_transverse_limit, casimir, echoes,
                            envelope, geometry, line_wightman, variance, zero_mode)


def ratio(L,gap,sigma,n=8,cut=8.):
    v=[variance(L,gap,sigma,a,n,cut) for a in (0.,.5)]
    return sum(a*b for a,b in zip(SPECIES,v))/(sum(SPECIES)*MINKOWSKI),v


def main():
    fixed=[]
    for sigma in (.25,1.):
        for d in (1.,.33,.1,.01,.001,.00001,0.):
            R,A=ratio(1.,d,sigma)
            cmp,_=ratio(1.,d,sigma,12,9.)
            assert abs(R-cmp)<1e-9
            assert A[0]>=zero_mode(1.,d,sigma)*(1-1e-12)
            fixed.append(dict(sigma=sigma,gap=d,ratio=R,refinement=abs(R-cmp),
                              dimensionless_per_species=A,formal_endpoint=d==0))
        print("fixed lab sigma",sigma,"one-sided ratio",fixed[-1]["ratio"],"gap 1e-5 ratio",fixed[-2]["ratio"])

    rolling=[]
    for c in (.25,.5,1.):
        for d in (.04,.02,.01,.005):
            R,A=ratio(1.,d,c*d,6,8.)
            env=envelope(1.,c*d)
            assert abs(R-1)<env["relative_to_flat"]
            rolling.append(dict(sigma_over_gap=c,gap=d,ratio=R,excess_over_gap=(R-1)/d,
                                certified_bound=env["relative_to_flat"]))
        print("gap-tracking sigma/gap",c,"gap=.005 ratio",rolling[-1]["ratio"],"slope",rolling[-1]["excess_over_gap"])
    tight=envelope(1.,1e-9)["relative_to_flat"]
    assert tight<1e-6
    R,_=ratio(1.,.005,.00125,8,9.)
    chk=next(x for x in rolling if x["sigma_over_gap"]==.25 and x["gap"]==.005)
    tracking_delta=abs(R-chk["ratio"])
    assert tracking_delta<1e-9
    print("tail-bounded relative excess at sigma/L=1e-9 <=",tight)

    rest=[]
    for d in (.1,.01,.001,.0001):
        _,ell=geometry(1.,d)
        R,v=ratio(ell,ell,.25)
        rest.append(dict(gap=d,ell=ell,ratio=R,zero_mode_fraction=7*zero_mode(ell,ell,.25)/(7*v[0]+8*v[1])))
    assert abs(rest[-1]["zero_mode_fraction"]-1)<1e-10
    print("co-moving rest observer at smallest gap",rest[-1])

    detuned=[]
    for d in (.02,.001,1e-4,1e-5,1e-6):
        c=casimir(1.,d)
        m=.12
        q=casimir(1.,d,m,48,48.)
        q2=casimir(1.,d,m,60,54.)
        asym=q["rho_station"]*16*d*d/m**2
        assert abs(q2["rho_station"]/q["rho_station"]-1)<1e-6
        detuned.append(dict(gap=d,mass=m,massless=c,massive=q,station_asymptotic_ratio=asym))
    assert abs(detuned[-1]["station_asymptotic_ratio"]-1)<.001
    print("common mass detuning at gap=1e-6 ratio to m^2/(16 gap^2)",detuned[-1]["station_asymptotic_ratio"])

    ret=[]
    for d in (1e-2,1e-3,1e-4,1e-5,1e-6):
        assert echoes(1.,d,.999*d,.6,0.)==echoes(1.,d,-d,.6,.5)==0.
        ret.append(dict(gap=d,periodic_peak=echoes(1.,d,.3,.6,0.),anti_peak=echoes(1.,d,.3,.6,.5),
                        periodic_after=echoes(1.,d,.8,.6,0.),anti_after=echoes(1.,d,.8,.6,.5)))
    slope=(ret[-1]["periodic_peak"]-ret[-2]["periodic_peak"])/math.log(10)
    assert abs(slope-1/(4*math.pi))<1e-8
    assert abs(ret[-1]["anti_peak"]+math.log(2)/(4*math.pi))<1e-8
    assert abs(ret[-1]["periodic_after"]-ret[-2]["periodic_after"])<1e-8
    print("periodic echo coefficient per log(1/gap)",slope,
          "antiperiodic peak limit",ret[-1]["anti_peak"],"first return always +gap")

    pole=[]
    for e in (.02,.01,.002,.001,.0002):
        f=1/(4*math.pi**2*e*e)
        g=1/(2*math.pi**2*e**4)
        pole.append(dict(eta=e,periodic_extra_pole=e*(line_wightman(1.,0.,e,0.)-f),
                         antiperiodic_transverse_extra=e*e*(antiperiodic_transverse_limit(1.,e)-g),
                         periodic_finite_gap=e*(line_wightman(1.,.2,e,0.)-f)))
    assert abs(pole[-1]["periodic_extra_pole"]-1/(8*math.pi))<1e-5
    assert abs(pole[-1]["antiperiodic_transverse_extra"]-1/48)<1e-7
    print("extra one-sided poles",pole[-1])
    out=dict(fixed_lab=fixed,tracks_min_echo_window=rolling,tracking_refinement_delta=tracking_delta,
             tracking_analytic_bound_at_sigma_over_L_1e_9=tight,comoving=rest,common_mass=detuned,
             retarded=ret,periodic_echo_log_slope=slope,poles=pole,
             source_sha256=hashlib.sha256((drive/"helical_vacuum.py").read_bytes()).hexdigest(),
             null_endpoint="NO_LOCALLY_HADAMARD_BISOLUTION_FOR_EXACT_QUOTIENT",
             formation="NOT_CONSTRUCTED",metric_noise_response="NOT_SOLVED",earlier_bit="NOT_DEMONSTRATED")
    (here/"helical_results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
