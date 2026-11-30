"""Single-lap stress gate in a conformal Abel vacuum, and archive replay.

Archive outputs use the paper's static length/c. No 4D metric solver and no
measurement of stress from the archived model runs.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import tarfile

BASE = Path(__file__).parent
ARCHIVE = BASE.parent / "maeda_replication/tokimori-public-0e52c49.tar.gz"
PIN = "ed46f5998634ba32aa2266b183d93b555eb3977fdf9f72b1e2518a83e8f1c049"
PREFIX = "tokimori-public-0e52c49"
MAEDA = "https://doi.org/10.5281/zenodo.23917339"
CASES = ("R2_d_over_d0_1e-2", "R2_d_over_d0_1")
DRIVES = (0.001, 0.01, 0.1)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def required_peak_ratio(baseline: float, gap: float) -> float:
    """Lower bound on peak -t_chiral divided by |static vacuum t_chiral|."""
    require(0 < baseline < math.inf and 0 < gap < math.inf, "positive finite lap times required")
    return (baseline / gap)**2


def permitted_gap_fraction(peak_ratio_cap: float) -> float:
    require(0 < peak_ratio_cap < math.inf, "positive finite peak ratio required")
    return 1.0 / math.sqrt(peak_ratio_cap)


def affine_clock(delta, ramp, mesh=128):
    """u=C_1^{-1}(t1), prescribed constant-drive ramp/hold at fixed exterior x."""
    require(0 <= delta <= 1 and 0 < ramp < math.inf, "invalid constant drive")
    require(type(mesh) is int and mesh >= 2 and mesh % 2 == 0, "even Simpson mesh required")

    def slope(t):
        x = t / ramp
        s = x**4 * (35 + x*(-84 + x*(70 - 20*x)))
        return math.exp(delta * s)

    def lap(t, p):
        require(math.isfinite(t) and math.isfinite(p) and p > 0, "outside clock needs positive lap")
        a,b=t,t+p
        x,y = max(0.0,a),min(ramp,b)
        terms = [max(0.0,min(b,0.0)-a), math.exp(delta)*max(0.0,b-max(a,ramp))]
        if y>x:
            h=(y-x)/mesh
            terms.append(h/3*(slope(x)+slope(y)+math.fsum(
                (4 if i % 2 else 2)*slope(x+i*h) for i in range(1,mesh))))
        return math.fsum(terms)

    return lap



def static_equilibrium_motion(exterior_leg, delta):
    """Maeda single-loop fixed point expressed in the original affine T clock."""
    d = exterior_leg
    require(0 < d < math.pi and 0 <= delta <= 1,"outside supported R2 domain")
    c = (2 * math.pi / (math.pi+d))**2
    def sigma(a):
        return ((2*math.pi/(math.pi+a*d))**2-1)/(c-1)
    def balance(a):
        return a*(1+math.exp(delta))-2*sigma(a)
    lo,hi = 0.0,1.0
    for _ in range(64):
        a = .5*(lo+hi)
        if balance(a) < 0:
            lo = a
        else:
            hi = a
    a = .5*(lo+hi)
    b = math.pi/a + d
    return {"slope_a":a,"balance_residual":balance(a),"exterior_lap":b,
            "mouth_lap":math.exp(-delta)*b, "fraction_of_undriven_exterior_lap":b/(math.pi+d)}


def read_archive(archive):
    with archive.open("rb") as s:
        require(hashlib.file_digest(s, "sha256").hexdigest() == PIN, "Maeda archive SHA-256 mismatch")
    with tarfile.open(archive,mode="r:gz") as t:
        def read(path):
            m=t.getmember(f"{PREFIX}/{path}")
            require(m.isfile() and m.size < 2_000_000, f"unexpected archive member {path}")
            return t.extractfile(m).read()
        sha={k.lstrip("*"):h for h,k in (
            line.split(maxsplit=1) for line in read("MANIFEST.sha256").decode().splitlines() if line.strip())}
        def checked(path):
            data=read(path)
            require(hashlib.sha256(data).hexdigest()==sha[path],f"member differs from manifest: {path}")
            return json.loads(data)
        summary=checked("layer2/out/evolve_summary.json")
        return [(case,delta,summary[f"{case}|{delta}|const|M1024"],
                 checked(f"layer2/out/evolve/{case}_{delta}_const.json"))
                for case in CASES for delta in DRIVES]


def replay(case, delta, meta, trace):
    t, lengths, shifts, original = (trace[key] for key in ("t1", "L", "Delta_net", "B"))
    require(len(t)>2 and len(t)==len(lengths)==len(shifts)==len(original), "series mismatch")
    require(t[0]==0 and all(b>a for a,b in zip(t,t[1:])), "mouth timestamps must increase")
    require(all(math.isfinite(x) for v in (t,lengths,shifts,original) for x in v),"nonfinite replay trace")
    d=meta["Nd"]*meta["k"]
    require(d>0, "exterior section only defined for a nonzero exterior leg")
    b0=math.pi+d
    lap=affine_clock(delta,b0)
    lap512=affine_clock(delta,b0,512)
    selected=[]
    for u, length, shift, published in zip(t,lengths,shifts,original):
        if u > meta["t1_end"]:
            break
        right, left = length-shift, length+shift
        p=min(right,left)
        right_u,left_u=lap(u,right),lap(u,left)
        chosen=min(right_u,left_u)
        chosen512=min(lap512(u,right),lap512(u,left))
        require(p-1e-11<=chosen<=p*math.exp(delta)+1e-11,"affine slope bound failed")
        selected.append((u,p,chosen,abs(p-published),abs(chosen-chosen512),"R" if right_u<left_u else "L"))
    require(len(selected)>2,"no in-window archive samples")
    u,p,b,residual,drift,direction=min(selected,key=lambda row: row[2])
    return {"case":case,"delta":delta,"grid":1024,"validated_archive_samples":len(selected),
            "prescribed_fixed_point":static_equilibrium_motion(d,delta),"baseline_affine_lap":b0,"min_mouth_lap":min(row[1] for row in selected),
            "sample_min_exterior_affine_lap":b,"sample_departure_t1":u,"direction":direction,
            "affine_lap_fraction":b/b0,"necessary_peak_negative_chiral_stress_ratio":required_peak_ratio(b0,b),
            "mouth_clock_only_stress_ratio_at_same_event_not_physical":required_peak_ratio(b0,p),
            "mouth_sample_max_residual":max(row[3] for row in selected),
            "ramp_quadrature_max_128_512_difference":max(row[4] for row in selected)}


def integrate_simpson(samples, step):
    require((len(samples)-1)%2==0 and len(samples)>=3,"need an even number of Simpson panels")
    return step/3*(samples[0]+samples[-1]+math.fsum((4 if j%2 else 2)*v
               for j,v in enumerate(samples[1:-1],1)))


def smooth_fixture(gap, a, b, n=4096, phase=.37):
    """Non-affine analytic Abel chart, period gap; numerical identity check only."""
    require(gap>0 and abs(a)+abs(b)<1 and n>=4 and n%2==0, "nonmonotone fixture or invalid mesh")
    ang=2*math.pi
    norm=[]; kinetic=[]; potential=[]; qmax=-math.inf
    for i in range(n+1):
        x=i/n
        t=x+a/ang*math.sin(ang*x)+b/(2*ang)*(math.sin(2*ang*x+phase)-math.sin(phase))
        p=(1+a*math.cos(ang*x)+b*math.cos(2*ang*x+phase))/gap
        d1=(-a*ang*math.sin(ang*x)-2*b*ang*math.sin(2*ang*x+phase))/gap**2
        d2=(-a*ang**2*math.cos(ang*x)-4*b*ang**2*math.cos(2*ang*x+phase))/gap**3
        q=d2/p-1.5*(d1/p)**2+2*math.pi**2*p*p
        y=math.sin(math.pi*t)/math.sqrt(p)
        yp=math.pi*math.sqrt(p)*math.cos(math.pi*t)-.5*y*d1/p
        norm.append(y*y); kinetic.append(yp*yp); potential.append(.5*q*y*y); qmax=max(q,qmax)
    h=gap/n
    a0,a1,aq=(integrate_simpson(vals,h) for vals in (norm,kinetic,potential))
    qstar=2*math.pi**2/gap**2
    return {"gap":gap,"a":a,"b":b,"n":n,
            "identity_normalized_residual":abs(a1-aq)/a1,
            "weighted_Q_ratio":2*aq/(a0*qstar),"sample_max_Q_ratio":qmax/qstar}


def run(archive):
    rows=[replay(*x) for x in read_archive(archive)]
    fixtures=[smooth_fixture(1.25,a,b) for a,b in ((0,0),(.2,0),(-.31,.20),(.62,-.18))]
    require(max(f["identity_normalized_residual"] for f in fixtures)<1e-9, "Dirichlet identity quadrature failed")
    require(max(x["mouth_sample_max_residual"] for x in rows)<2e-8, "archive order reconstruction failed")
    require(max(x["ramp_quadrature_max_128_512_difference"] for x in rows)<5e-9, "ramp integral convergence failed")
    ratios=(1.0,1.1,2.0,4.0,10.0,100.0)
    return {"source":MAEDA, "archive_sha256":PIN,
            "scope":"2D antiperiodic Abel-vacuum, flat affine exterior section; archive replay, not a 4D or driven gravity solution",
            "bounds":[{"peak_negative_chiral_stress_cap_over_static":s,
                       "guaranteed_remaining_lap_fraction":permitted_gap_fraction(s)} for s in ratios],
            "archive_cases":rows,"manufactured_analytic_charts":fixtures}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    output=json.dumps(run(a.archive),indent=2,allow_nan=False)+"\n"
    if a.output:
        a.output.write_text(output,encoding="utf-8")
    print(output,end="")

