"""Run geometry controls and finite vacuum-gap interactions from fresh seed jets."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/"chronos"/"chronos_next_drive")]
from cross_ribbon import WIDTH, first_tidal_echo, jet_table, radar


CASES = {
    "flat": (0.,20,10,False),
    "single": (1.5,20,10,True),
    "a108-coarse": (1.08,20,10,False),
    "a108-mid": (1.08,30,15,False),
    "a108-fine": (1.08,40,20,False),
    "a108-finer": (1.08,60,30,False),
    "a150-coarse": (1.5,20,10,False),
    "a150-mid": (1.5,30,15,False),
    "a150-fine": (1.5,40,20,False),
    "a150-finer": (1.5,60,30,False),
    "a150-wide": (1.5,30,18,False),
    "a150-halfwidth": (1.5,40,20,False),
}


def mount(p):
    p = Path(p).resolve()
    return f"/mnt/{p.drive[0].lower()}/"+p.as_posix().split(":/",1)[1] if os.name=="nt" else str(p)


def run_case(name,binary,destination):
    alpha,steps,m,single=CASES[name]
    width=WIDTH/2 if name=="a150-halfwidth" else WIDTH
    dx,n=4/steps,2*m+1
    path=destination/name
    path.mkdir(parents=True,exist_ok=True)
    jets,proof=jet_table(alpha,n,dx,steps,width=width)
    seed,curve,ray=map(lambda n:path/n,("seed.bin","curvature.csv","metric-plane.csv"))
    jets.astype("<f8",copy=False).tofile(seed)
    cmd=[mount(binary),mount(seed),str(n),repr(dx),str(steps),mount(curve),mount(ray)]
    if single:
        cmd.append("single")
    if os.name=="nt":
        cmd=["wsl","-d","Ubuntu","--","env","OMP_NUM_THREADS=8",*cmd]
    result=subprocess.run(cmd,check=False,capture_output=True,text=True,encoding="utf-8")
    log=result.stdout+result.stderr
    (path/"native.log").write_text(f"{cmd!r}\n{log}Exit: {result.returncode}\n",encoding="utf-8")
    print(name,log.strip(),f"(exit {result.returncode})",flush=True)
    result.check_returncode()
    row={k:float(v) for k,v in re.findall(r"(\w+)=([-+.e0-9]+)",log)}
    c=np.genfromtxt(curve,delimiter=",",names=True)
    for k in c.dtype.names[1:]:
        row[k+"_at_t06"]=float(np.interp(.6,c["t"],c[k]))
        row[k+"_max_to_t06"]=float(np.max(np.abs(c[k][c["t"]<=.6+1e-12])))
    row.update(proof,dx=dx,radius=m*dx,alpha=alpha,width_over_L=width)
    if not single:
        p=np.genfromtxt(ray,delimiter=",",names=True)
        t,z=np.unique(p["t"]),np.unique(p["z"])
        g=np.stack([p[k].reshape(len(t),len(z)) for k in ("g00","g03","g33")],axis=-1)
        r=radar(t,z,g)
        r2=radar(t,z,g,.000625)
        row["radar"]=r
        row["radar_integrator_difference"]=abs(r["same_clock_elapsed"]-r2["same_clock_elapsed"])
        row["first_tidal_echo_shift"]=first_tidal_echo(alpha,width)
        # Sample-based only: not an interval enclosure of the evolved cones.
        row["conservative_sampled_box_slack"]=(m-2)*dx-(.32+1.6*r["t_receive"])
        assert row["conservative_sampled_box_slack"]>0 and max(r["sampled_max_axis_extent"],r2["sampled_max_axis_extent"])<.32
        assert r["same_clock_elapsed"]>0
    (path/"diagnostics.json").write_text(json.dumps(row,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    return row


def validate(out):
    if "flat" in out:
        f=out["flat"]
        assert f["Cgap"]==f["Riemann2_axis_at_t06"]==0
        assert abs(f["radar"]["echo_minus_flat"])<2e-10
    if "single" in out:
        s=out["single"]
        assert max(s["Cgap"],s["interaction"],s["RicciMax_z04_max_to_t06"])<1e-13
    for alpha in ("a108","a150"):
        labels=[f"{alpha}-{x}" for x in ("coarse","mid","fine","finer")]
        if all(x in out for x in labels):
            c,m,f,g=(out[x] for x in labels)
            err=[x["RicciMax_z04_at_t06"] for x in (c,m,f,g)]
            assert err[0]>err[1]>err[2]>err[3]
            assert err[3]<.19*g["RicciMax_z04_additive_at_t06"]
            assert abs(g["radar"]["same_clock_elapsed"]-f["radar"]["same_clock_elapsed"])<3e-7
            assert g["radar"]["echo_minus_flat"]<0
            assert abs(g["radar"]["echo_minus_flat"]/g["first_tidal_echo_shift"]-1)<.01
    if "a150-mid" in out and "a150-wide" in out:
        a,b=(out[n] for n in ("a150-mid","a150-wide"))
        assert abs(a["radar"]["same_clock_elapsed"]-b["radar"]["same_clock_elapsed"])<1e-9
    if "a150-fine" in out and "a150-halfwidth" in out:
        f,h=(out[n]["radar"]["echo_minus_flat"] for n in ("a150-fine","a150-halfwidth"))
        assert .49<h/f<.51


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--binary",type=Path,required=True)
    a.add_argument("--runs",type=Path,required=True)
    a.add_argument("--output",type=Path,required=True)
    a.add_argument("--cases",nargs="+",choices=list(CASES),default=list(CASES))
    p=a.parse_args()
    out={name:run_case(name,p.binary,p.runs) for name in p.cases}
    validate(out)
    p.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"Verified all checks enabled by {len(out)} completed cases.",flush=True)
