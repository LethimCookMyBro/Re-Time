"""Evolve the same physical incoming data in the constant-lambda harmonic chart."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

here = Path(__file__).resolve().parent
drive = here.parents[1] / "chronos/chronos_next_drive"
sys.path[:0] = [str(drive), str(here.parent / "annular-limit-verification")]
from annular_gh import command, seed_array
from incoming_slice import A, base, R
from smooth_null_overlap import NORM

# n, h, epsilon, lambda, coordinate start, final T, CFL, damping, polarity, threads
CASES = {
    "separated": (24, .168, .03, 1.15, -1.50, -1.335, .16, 0, 1, 4),
    "incoming": (24, .168, .03, 1.15, -.20, -.035, .16, 0, 1, 4),
    "incoming-fine": (45, .084, .03, 1.15, -.20, -.035, .16, 0, 1, 6),
    "flat": (18, .168, 0., 1.15, -.10, 1.15, .24, 0, 1, 3),
    "coarse": (24, .168, .03, 1.15, -.10, 1.35, .16, 0, 1, 4),
    "half-cfl": (24, .168, .03, 1.15, -.10, 1.35, .08, 0, 1, 4),
    "wide": (27, .168, .03, 1.15, -.10, 1.35, .16, 0, 1, 4),
    "fine": (45, .084, .03, 1.15, -.10, 1.35, .16, 0, 1, 6),
    "weak": (24, .168, .006, 1.15, -.10, 1.35, .16, 0, 1, 4),
    "damped": (24, .168, .03, 1.15, -.10, 1.35, .16, 1, 1, 4),
    "narrow": (21, .168, .03, 1.15, -.10, 1.35, .16, 0, 1, 4),
}


def run(name,reopen=False):
    n, h, eps, lam, start, end, cfl, damping, polarity, threads = CASES[name]
    radius = math.sqrt(2)*(n-1)*h
    lower = lam-eps*(A*math.log(max(1., radius/R))+base)
    assert lower >= 0, "lambda does not certify the full incoming square, including ghosts"
    folder = here / name
    seed = folder/"SEED.bin"
    dest = folder/"TRACE.csv"
    if reopen:
        log=(here/(name+".log")).read_text(encoding="utf-8-sig")
        status=int(re.search(r"^Solver exit: (\d+)",log,re.M)[1])
        print("Reopened solver exit:",status)
    else:
        folder.mkdir(exist_ok=False)
        seed_array(n, h, polarity, averaged=True).astype("<f8").tofile(seed)
        args = [str(k) for k in (n,h,NORM,eps,end-start,cfl)]
        cmd = command(here/"chart-linux",seed,dest,args,"Ubuntu",threads) + [
            "fct",str(damping),"chart",str(lam),str(start)]
        print("Command:",json.dumps(cmd),flush=True)
        result = subprocess.run(cmd, check=False, capture_output=True, text=True)
        (folder/"stderr.txt").write_text(result.stderr,encoding="utf-8")
        if result.stderr: print(result.stderr.rstrip())
        status=result.returncode
        print("Solver exit:", status, flush=True)
    d = np.genfromtxt(dest, delimiter=",", names=True, ndmin=1)
    assert len(d)>0 and np.isfinite(d.view("f8")).all()
    assert abs(d["t"][0]-start)<1e-12 and np.all(np.diff(d["t"])>0)
    assert np.all(d["min_minus_gTT"]>0) and np.all(np.diff(d["tau"])>0)
    if status==0: assert math.isclose(d["t"][-1],end,rel_tol=1e-12,abs_tol=1e-12)
    e=d[d["t"]<=0]
    assert len(e)>0 and min(e["min_minus_gTT"])>=1.-1e-9
    if name in ("flat","separated"):
        assert status==0
        assert max(d["GH_all"])<1e-10 and max(d["max_metric_change"])<1e-10
        assert max(d["max_mass_change"])<1e-12
        assert max(abs(d["E_direct"]))<1e-9 and max(abs(d["Ezz"]))<1e-9
    if name.startswith("incoming"):
        assert status==0 and d["t"][-1]<0
        assert e["GH_all"][0]<1e-12 and e["max_metric_change"][0]==0.
    keys=("GH_all", "max_metric_change", "max_mass_change", "cx_max", "cy_max", "cz_max")
    out=dict(case=name,n=n,dx=h,epsilon=eps,lambda_value=lam,damping=damping,
             polarity=polarity,start=start,target=end,cfl=cfl,outer_grid=(n-1)*h,outer_evolved=(n-3)*h,
             lambda_proof_margin=lower,exit=status,
             incoming={key:float(max(e[key])) for key in keys},after_overlap=bool(d["t"][-1]>0),
             accepted_rows=len(d),last_time=float(d["t"][-1]),last_clock=float(start+d["tau"][-1]),
             minimum_minus_gTT=float(min(d["min_minus_gTT"])),all_max={key:float(max(d[key])) for key in keys})
    (folder/"SUMMARY.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",choices=CASES)
    parser.add_argument("--reopen",action="store_true")
    opts=parser.parse_args()
    run(opts.case,opts.reopen)
