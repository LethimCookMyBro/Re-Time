"""Run the separate paired 2PM metric/source-balance experiment."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from annular_gh import command, fields
from smooth_null_overlap import NORM


def pair_seed(n, h, coincident=False, staggered=False):
    def layer(mask):
        x,y=np.meshgrid(h*(np.arange(n)+.5*(mask&1)),h*(np.arange(n)+.5*(mask>>1)))
        def data(sign):
            p,div=fields(x,y,sign,with_div=True)
            return np.concatenate((p,div[...,None]),axis=-1)
        return np.stack((data(1),data(1 if coincident else -1)),axis=-2)
    out=np.stack([layer(k) for k in range(4)]) if staggered else layer(0)
    if not np.all(np.isfinite(out)):
        raise ValueError("nonfinite input pair")
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exe",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--dx",type=float,required=True)
    p.add_argument("--n",type=int,required=True)
    p.add_argument("--duration",type=float,default=2.86)
    p.add_argument("--cfl",type=float,default=.32)
    p.add_argument("--mode",choices=("raw","balanced"),required=True)
    p.add_argument("--stencil",choices=("native","square","staggered"),required=True)
    p.add_argument("--ko",type=float,default=0.)
    p.add_argument("--wsl-distro")
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--coincident",action="store_true",help="exact zero paired-source control")
    a=p.parse_args()
    if not (9<=a.n<=100 and np.isfinite(a.dx) and a.dx>0):
        p.error("invalid lattice")
    a.output.mkdir(parents=True,exist_ok=True)
    seed=a.output/"PAIR.bin"
    pair_seed(a.n,a.dx,a.coincident,a.stencil=="staggered").astype("<f8").tofile(seed)
    csv=a.output/"TRACE.csv"
    values=list(map(str,(a.n,a.dx,NORM,a.duration,a.cfl,a.mode,a.stencil,a.ko)))
    subprocess.run(command(a.exe,seed,csv,values,a.wsl_distro,a.threads),check=True)
    d=np.genfromtxt(csv,delimiter=",",names=True)
    assert np.isfinite(d.view("f8")).all() and np.all(np.diff(d["t"])>0)
    s={k:getattr(a,k) for k in ("n","dx","duration","cfl","mode","stencil","ko","coincident")}
    s.update(snapshots=len(d),C_max=float(max(d["C_max"])),C_geometric=float(max(d["C_geometric"])),
             direct_t28=float(np.interp(2.8,d["t"],d["E_direct"])),transverse_t28=float(np.interp(2.8,d["t"],d["E_transverse"])),
             temporal_source_relative_l2=float(max(d["temporal_source_relative_l2"])))
    (a.output/"SUMMARY.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps(s,allow_nan=False))


if __name__=="__main__":
    main()
