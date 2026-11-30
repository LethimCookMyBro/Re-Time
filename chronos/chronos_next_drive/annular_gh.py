"""Reproducible local 3+1 GH annular collision inputs and clock comparison."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import subprocess

import numpy as np

from annular_2pm import bump_array, cylinder, profile
from edge_causal_gate import ANNULUS, annular_coefficients
from ori_ltb import quadrature
from smooth_null_overlap import NORM


def fields(x,y,polarity,with_div=False):
    """P, Px, Py, Pxx, Pxy, Pyy, Tuu/f from the exact single-sheet Poisson solution."""
    width,R,eta,kappa = ANNULUS
    _,_,_,m2,m0,_ = annular_coefficients()
    r = np.hypot(x,y)
    rs = np.maximum(r,R)
    c,s = x/rs,y/rs
    C,S = c*c-s*s,2*c*s
    G,W = quadrature(64)
    lo=np.clip(r-R,0,width)[...,None]
    a=R+lo*G
    b=R+lo+(width-lo)*G
    left=lo*bump_array((a-R)/width)
    right=(width-lo)*bump_array((b-R)/width)
    m=(left*a)@W
    third=(left*a**3)@W
    outer=(right/b)@W
    shape=(r-R)/width
    sigma=bump_array(shape)
    us=np.clip(shape,1e-5,1-1e-5)
    d=1/(us*(1-us))
    dd=(2*us-1)*d*d
    g=sigma*sigma
    g1=-2*dd*g/width
    g2=(4*dd**2-4*d*d-4*(2*us-1)**2*d**3)*g/width**2
    P=-16*math.pi*m0*((left*a*np.log(rs[...,None]/a))@W)+polarity*eta*g
    P1=-16*math.pi*m0*m/rs
    P2=-16*math.pi*m0*sigma-P1/rs+polarity*eta*g2
    P1+=polarity*eta*g1
    q=4*math.pi*m2*(third/rs**2+rs**2*outer)
    q1=8*math.pi*m2*(-third/rs**3+rs*outer)
    q2=-q1/rs+4*q/rs**2-16*math.pi*m2*sigma
    rad=P1+q1*C
    tang=-2*q*S/rs
    rr=P2+q2*C
    tt=P1/rs+(q1/rs-4*q/rs**2)*C
    rt=-2*(q1/rs-q/rs**2)*S
    values=np.stack([
        P+q*C,c*rad-s*tang,s*rad+c*tang,c*c*rr-2*c*s*rt+s*s*tt,
        c*s*(rr-tt)+(c*c-s*s)*rt,s*s*rr+2*c*s*rt+c*c*tt,
        sigma*(m0+m2*C)-polarity*eta*(g2+g1/rs)/(16*math.pi)],axis=-1)
    exact=np.stack([kappa*(x*x-y*y),2*kappa*x,-2*kappa*y,2*kappa+0*x,
                    0*x,-2*kappa+0*x,0*x],axis=-1)
    point=np.where((r<R)[...,None],exact,values)
    if not with_div:
        return point
    k=2*us-1
    d2=2*d*d+2*k*k*d**3
    d3=12*k*d**3+6*k**3*d**4
    g3=(-8*dd**3+12*dd*d2-2*d3)*g/width**3
    rho_r=-dd*sigma*(m0+m2*C)/width-polarity*eta*(g3+g2/rs-g1/rs**2)/(16*math.pi)
    div=rho_r*rad-2*m2*sigma*S*tang/rs-16*math.pi*point[...,6]**2
    return point,np.where(r<R,0.,div)


def seed_array(n,dx,polarity,averaged=False):
    if n<6 or not math.isfinite(dx) or dx<=0 or polarity not in (-1,1):
        raise ValueError("invalid incoming grid")
    x,y=np.meshgrid(dx*np.arange(n),dx*np.arange(n))
    point=fields(x,y,polarity)
    if not averaged:
        return point
    nodes,w=quadrature(3)
    mean=np.zeros_like(x)
    for a,wa in zip(nodes,w):
        for b,wb in zip(nodes,w):
            mean+=wa*wb*fields(x+dx*(a-.5),y+dx*(b-.5),polarity)[...,6]
    if np.min(mean)<0:
        raise ValueError("invalid transverse cell average")
    return np.concatenate((point,mean[...,None]),axis=-1)


def command(exe,seed,dest,values,distro=None,threads=4):
    if distro:
        paths=[p.resolve() for p in (exe,seed,dest)]
        if any(not p.drive or len(p.drive)!=2 for p in paths):
            raise ValueError("WSL runner requires a locally mounted drive path")
        eb,sb,db=[f"/mnt/{p.drive[0].lower()}/"+p.as_posix()[3:] for p in paths]
        return ["wsl.exe","-d",distro,"--exec","env",f"OMP_NUM_THREADS={threads}",eb,sb,*values,db]
    return [str(exe.resolve()),str(seed.resolve()),*values,str(dest.resolve())]


def run_pair(exe,out,dx,n,amplitude,duration,cfl=.32,distro=None,threads=4,stress="fct",damping=1,audit=False,ricci=None):
    if stress not in ("fct","pm2") or damping not in (0,1):
        raise ValueError("invalid diagnostic mode")
    if ricci not in (None,"native","compatible"):
        raise ValueError("invalid Ricci audit stencil")
    audit=audit or ricci is not None
    out.mkdir(parents=True,exist_ok=True)
    data=[]
    for sign,name in ((1,"plus"),(-1,"minus")):
        f=out/f"{name}.bin"
        seed=seed_array(n,dx,sign,averaged=True)
        if np.min(seed[...,6]) < 0 or 1+amplitude*float(seed[...,0].min())*math.exp(-4)/NORM<=0:
            raise ValueError("invalid density or initial time slice")
        with f.open("wb") as handle:
            seed.astype("<f8").tofile(handle)
            if stress=="pm2":
                x,y=np.meshgrid(dx*np.arange(n),dx*np.arange(n))
                _,div=fields(x,y,sign,with_div=True)
                div.astype("<f8").tofile(handle)
        dest=out/f"{name}.csv"
        values=list(map(str,(n,dx,NORM,amplitude,duration,cfl)))
        diagnostic=[stress,str(damping)] if audit or (stress,damping)!=("fct",1) else []
        if audit:
            diagnostic.append("audit" if ricci is None else "ricci-"+ricci)
        subprocess.run(command(exe,f,dest,values,distro,threads)+diagnostic,check=True)
        data.append(np.genfromtxt(dest,delimiter=",",names=True))
    samples=[]
    compare,_,_=cylinder(72,profile())
    for t in (.6,1.25,1.75,2.,2.4,2.55,2.65,2.8):
        if t>min(d["tau"][-1] for d in data):
            continue
        a,b=(float(np.interp(t,d["tau"],d["Ezz"])) for d in data)
        a2,b2=(float(np.interp(t,d["tau"],d["Ezz_mixed2"])) for d in data)
        samples.append(dict(tau=t,plus=a,minus=b,contrast_over_eps2=(a-b)/amplitude**2 if amplitude else 0.,
                            mixed2_contrast_over_eps2=(a2-b2)/amplitude**2 if amplitude else 0.,
                            reference_2pm=-compare(t)))
        if audit:
            for field in ("Eshadow","E_direct"):
                aa,bb=(float(np.interp(t,d["tau"],d[field])) for d in data)
                samples[-1][field+"_contrast_over_eps2"]=(aa-bb)/amplitude**2 if amplitude else 0.
        if ricci is not None:
            for field in ("E_jet","R_jet","R_grid"):
                aa,bb=(float(np.interp(t,d["tau"],d[field])) for d in data)
                samples[-1][field+"_contrast_over_eps2"]=(aa-bb)/amplitude**2 if amplitude else 0.
    result=dict(dx=dx,n=n,outer_evolved_coordinate=(n-3)*dx,amplitude=amplitude,duration=duration,cfl=cfl,
                final_tau=[float(d["tau"][-1]) for d in data],
                GH_max=[float(np.max(d["GHcore"])) for d in data],
                Hamiltonian_axis_max=[float(np.max(np.abs(d["Hamiltonian_center"]))) for d in data],
                min_density=[float(np.min(d["min_density"])) for d in data],
                center_energy_max=[float(np.max(np.abs(d["center_energy"]))) for d in data],
                limited_stages=[int(d["limited_stages"][-1]) for d in data],
                min_outgoing_cfl_margin=[float(np.min(d["cfl_margin"])) for d in data],
                max_mass_balance_defect=[float(np.max(d["mass_balance_defect"])) for d in data],
                samples=samples,interpretation="LOCAL_NUMERICAL_QUALIFICATION_ONLY")
    if (stress,damping)!=("fct",1):
        result.update(stress_mode=stress,damping_rate=damping)
    if audit:
        result.update(constraint_audit=True,GH_Ct_full_max=[float(np.max(d["GH_Ct_full"])) for d in data])
    if ricci is not None:
        result.update(ricci_audit=ricci,central_jet_identity_max=[float(np.max(np.abs(d["R_identity_error"]))) for d in data])
    if stress=="pm2":
        for name in ("min_density","limited_stages","min_outgoing_cfl_margin","max_mass_balance_defect"):
            result[name]=None  # optical transport is bypassed, not a pass
        result["interpretation"]="TRUNCATED_STRESS_DIAGNOSTIC_ONLY"
    return result


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exe",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--dx",type=float,required=True)
    ap.add_argument("--n",type=int,required=True)
    ap.add_argument("--amplitude",type=float,required=True)
    ap.add_argument("--duration",type=float,default=2.86)
    ap.add_argument("--cfl",type=float,default=.32)
    ap.add_argument("--wsl-distro")
    ap.add_argument("--threads",type=int,default=4)
    ap.add_argument("--stress",choices=("fct","pm2"),default="fct")
    ap.add_argument("--damping",type=int,choices=(0,1),default=1)
    ap.add_argument("--audit-constraint-feedback",action="store_true")
    ap.add_argument("--ricci-audit",choices=("native","compatible"))
    a=ap.parse_args()
    res=run_pair(a.exe,a.output,a.dx,a.n,a.amplitude,a.duration,a.cfl,a.wsl_distro,a.threads,
                 a.stress,a.damping,a.audit_constraint_feedback,a.ricci_audit)
    (a.output/"SUMMARY.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps(res,separators=(",",":")))
