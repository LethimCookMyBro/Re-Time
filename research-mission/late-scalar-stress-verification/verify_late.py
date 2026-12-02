"""Retarded compact-pulse second Born: converged scalar checks and full tensor audit."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from math import pi
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"chronos"/"chronos_next_drive"))
from late_scalar_stress import center_compact,first_order_bias,nodes,readout,wick2

R=.35
Q=.65
DE=.05
DR=.045
WIDTHS=(.11,.065)
AGREEMENT_REF={"center_wick":1.1198083621e-5,"center_Ht":6.9426327e-6,
               "center_trace":3.28676301e-5,"outer_wick":1.31705e-5,"outer_trace":3.86642e-5}


def key(t,r,dt=0.,dr=0.):
    return tuple(round(float(x),12) for x in (t,r,dt,dr))


def solve_one(task):
    args,n=task
    t,r,dt,dr=args
    val=center_compact(t,132) if r==dt==dr==0 else wick2(t,r,dt,dr,n)
    if not np.isfinite(val):
        raise ArithmeticError(args)
    return args,float(val)


def dataset(grid,workers,mass_order):
    pt=[(2.,R),(2.+DE,R),(2.-DE,R),(2.,R+DR),(2.,R-DR),(2.,0.)]
    radii,weights=nodes(mass_order,0.,R)
    requests=set()
    for t,r in [*pt,*[(2.,x) for x in radii]]:
        requests.add(key(t,r))
        for h in WIDTHS:
            requests.add(key(t,r,h,0.))
            if r>=.28:
                requests.update(key(t,r,h,q*h) for q in (-Q,Q))
    for r in (0.,R):
        for d in (DR,DR*.6):
            for i in (-1,1):
                requests.update((key(2.+i*d,r),key(2.,r+i*d)))
                if r>0:
                    requests.update(key(2.+i*d,r+j*d) for j in (-1,1))
    values={}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,(k,w) in enumerate(pool.map(solve_one,[(q,grid) for q in sorted(requests)],chunksize=1)):
            values[k]=w
            if i%12==0:
                print(grid,"readouts",i+1,"/",len(requests),flush=True)

    def get(t,r,dt=0.,dr=0.):
        return values[key(t,r,dt,dr)]

    def H(t,r,h,angular):
        v=get(t,r)
        u=2*(get(t,r,h)-v)/h**2
        if not angular:
            return np.array([u])
        a=2*(get(t,r,h,Q*h)-v)/h**2
        b=2*(get(t,r,h,-Q*h)-v)/h**2
        return np.array([u,(a+b-2*u)/(2*Q**2),(a-b)/(4*Q)])

    h0,h1=WIDTHS
    def extrap(a,b,h,l):
        return (h*h*b-l*l*a)/(h*h-l*l)
    def diagonal_deriv(r,d):
        v=get(2.,r)
        ft=(get(2.+d,r)+get(2.-d,r)-2*v)/d**2
        fr=(get(2.,r+d)+get(2.,r-d)-2*v)/d**2
        lap=3*fr if r==0 else fr+(get(2.,r+d)-get(2.,r-d))/(d*r)
        cross=0. if r==0 else sum(i*j*get(2.+i*d,r+j*d) for i in (-1,1) for j in (-1,1))/(4*d*d)
        return np.array([ft,fr,lap,cross])
    diag={}
    for r in (0.,R):
        diag[r]=extrap(diagonal_deriv(r,DR),diagonal_deriv(r,.6*DR),DR,.6*DR)
    candidates=[]
    for h in (*WIDTHS,0.):
        fetch=(lambda t,r,f: H(t,r,h,f)) if h else (
             lambda t,r,f: extrap(H(t,r,h0,f),H(t,r,h1,f),h0,h1))
        Ht,Hr,M=fetch(2.,R,True)
        ft,fr,lap,cross=diag[R]
        tensor,trace,Hp=readout(ft,fr,lap,cross,Ht,Hr,M)
        mass_h=sum(w*s*s*fetch(2.,float(s),False)[0] for s,w in zip(radii,weights))/R**3
        p,q,a,b=[fetch(t,r,True) for t,r in pt[1:5]]
        res_energy=-(p[0]-q[0])/(2*DE)+(a[2]-b[2])/(2*DR)+2*M/R
        res_momentum=-(p[2]-q[2])/(2*DE)+(a[1]-b[1])/(2*DR)+2*(Hr-Hp)/R
        centerH=fetch(2.,0.,False)[0]
        t0,r0,l0,_=diag[0.]
        rho0=l0/4-centerH
        tr0=(t0-l0)/2
        candidates.append({"split":h,"hessian":[Ht,Hr,M,Hp],
            "candidate_stress_rho_J_pr_pt":tensor.tolist(),"trace":trace,
            "weyl_over_8piG":(Ht-Hr+Hp)/3-mass_h,"ball_H":mass_h,
            "ward_residual_H":[res_energy,res_momentum],
            "radial_null_candidates":[tensor[0]+tensor[2]-2*tensor[1],tensor[0]+tensor[2]+2*tensor[1]],
            "center":{"Ht":centerH,"rho":rho0,"p":(tr0+rho0)/3,"trace":tr0}})
    print(grid,"contractions",candidates[-1],flush=True)
    return {"orders":list(grid),"mass_order":mass_order,"center_wick":get(2.,0.),"outer_wick":get(2.,R),
            "diag_derivatives":[diag[r].tolist() for r in (0.,R)],
            "candidates":candidates,"raw":[[list(a),v] for a,v in sorted(values.items())]}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid",nargs=4,type=int,required=True)
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--mass-order",type=int,default=5)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    result=dataset(tuple(a.grid),a.workers,a.mass_order)
    result["first_order_regulator"] = first_order_bias(2.,R,66)
    result["independent_values_not_inputs"]=AGREEMENT_REF
    a.output.write_bytes((json.dumps(result,indent=2,allow_nan=False)+"\n").encode())


if __name__=="__main__":
    main()
