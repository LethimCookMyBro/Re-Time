"""Replay the same-clock, reciprocal-channel and two constitutive controls."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"chronos"/"chronos_next_drive"))
from slit_source import (CHOICE, PREP, RADIUS, READ, RELAY_U, RELAY_V, STATION,
                         WIDTH, cap, echo, electric_branch, trace_to_prep, trial)


def terms(u,v,relay=True):
    return trial((u+v)/2,(v-u)/2,1,relay)


def relay_solve(n):
    """Independent characteristic trapezoid solve on the compatibility-reduced box."""
    u=np.linspace(RELAY_U-WIDTH,RELAY_U+WIDTH,n+1)
    v=np.linspace(RELAY_V-WIDTH,RELAY_V+WIDTH,n+1)
    h=2*WIDTH/n
    I=np.zeros((n+1,n+1,2))
    Q=np.zeros_like(I)
    Y=np.zeros_like(I)
    ref=np.zeros_like(I)
    incident=np.array([terms(u[0],b,False)[0] for b in v])
    for i, a in enumerate(u):
        for j, b in enumerate(v):
            ref[i,j],_,(x,y,z),_=terms(a,b)
            M=np.array([[x,y],[y,z]])
            if i and j:
                base=I[i-1,j]+I[i,j-1]-I[i-1,j-1]+h*h/4*(
                    Q[i-1,j]+Q[i,j-1]+Q[i-1,j-1])
                Y[i,j]=np.linalg.solve(np.eye(2)+h*h*M/16,incident[j]-base/4)
                Q[i,j]=M@Y[i,j]
                I[i,j]=base+h*h/4*Q[i,j]
            else:
                Y[i,j]=incident[j]
                Q[i,j]=M@Y[i,j]
    return {"n":n,"max_field_error":float(np.abs(Y-ref).max()),
            "net_box_source":I[-1,-1].tolist(),"outgoing_peak":float(Y[n//2,-1,1])}


def run():
    paths=[echo(glued=b) for b in (True,False)]
    echos=[p[-1][0]-p[0][0] for p in paths]
    assert echos==[-3/16,29/16]
    eps=2**-18
    foot=[trace_to_prep(-.75+i*eps,STATION,1)[1] for i in (-1,1)]
    slopes=[.5*np.exp(1-1/(1-(r/.1)**2)) if abs(r)<.1 else 0. for r in foot]
    assert slopes[0]>.499999 and slopes[1]==0.
    q,w=leggauss(80)
    window=[READ-WIDTH/4,READ+WIDTH/4]
    mean=float(w@np.array([trial(READ+WIDTH*z/4,STATION,1)[0][1] for z in q])/2)
    assert .93<mean<1.
    decoded=[int(trial(READ,STATION,b)[0][1]>.5) for b in (0,1)]
    control=[int(trial(READ,STATION,b,False)[0][1]>.5) for b in (0,1)]
    assert decoded==[0,1] and control==[0,0]
    relay=[relay_solve(n) for n in (64,128,256)]
    assert relay[-1]["max_field_error"]<1.2e-4
    assert all(b["max_field_error"]<.28*a["max_field_error"] for a,b in zip(relay,relay[1:]))
    assert abs(relay[-1]["outgoing_peak"]-1)<1e-5
    assert max(abs(q) for level in relay for q in level["net_box_source"])<1e-11
    K=[cap(t,x)[1] for t,x in ((1.,1.0625),(1.0625,1.),(0.,0.))]
    nled=[{"K":k,"degenerate_E_D_rho_p":electric_branch(k),
           "kinetic_E_D_rho_p":electric_branch(k,.001)} for k in K]
    assert all(row["degenerate_E_D_rho_p"][1]==1 for row in nled)
    assert len({row["kinetic_E_D_rho_p"][1] for row in nled})==3
    # Uncut comparison f=exp(εp(t)p(x)), p compact on (-1,1).
    def jet(x):
        z=1/(1-x*x)
        p=np.exp(1-z)
        return p,p*(4*x*x*z**4-8*x*x*z**3-2*z*z)
    p,ddp=jet(.5)
    q,ddq=jet(0.)
    causal_K=float(.1*np.exp(.2*p*q)*(p*ddq-ddp*q))
    assert causal_K>0 and causal_K<RADIUS**-2
    print("Geometric seam/uncut offsets:",echos,flush=True)
    print("Fixed reciprocal relay decoded/disabled:",decoded,control,
          "; station read minus choice:",READ-CHOICE,"; finite-window mean:",mean,flush=True)
    print("Local Volterra verification:",relay,flush=True)
    print("Generic prep slopes at the horizon sides:",slopes,
          "; bound on |K|:",3904,"; nondegenerate kinetic branch forces constant D and E.",flush=True)
    return {"model":"Krasnikov-type complete slit product; external test fields, no self-gravitating device",
        "geometric":{"paths_glued_uncut":paths,"offsets":echos,"abs_K_bound":3904,"sphere_radius":RADIUS},
        "protocol":{"zero_prep_t":PREP,"choice_t":CHOICE,"read_t":READ,"station":STATION,
            "proper_read_minus_choice":READ-CHOICE,"test_bits":[0,1],"ideal_outputs":decoded,
            "relay_disabled":control,"read_window":window,"bit_1_window_mean":mean,"relay_solve":relay,
            "open_neighborhood_of_smooth_initial_data":False,"physical_earlier_bit_observed":False},
        "horizon":{"backward_footpoints":foot,"one_sided_slopes_unit_bump":slopes},
        "matter":{"normalized_8piG_mu":1,"examples":nled,
                  "uncut_same_initial_data_two_curvatures_K":[0.,causal_K]}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8",newline="\n")
