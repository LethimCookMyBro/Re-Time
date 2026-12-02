"""Independent on-shell energy and retarded pump recoil for the compact radial profile."""
from functools import lru_cache
from math import pi
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"chronos"/"chronos_next_drive"))
# Installed proof is shared with the Gaussian closed-pump experiment.
if not (ROOT/"research-mission"/"closed-scalar-pump-verification").exists():
    ROOT=Path(__file__).resolve().parents[5]
sys.path.insert(0,str(ROOT/"research-mission"/"closed-scalar-pump-verification"))
from verify_pump import wick
from closed_scalar_pump import BUMP,bump_prime,wave

from late_scalar_stress import bump_array,nodes


@lru_cache(maxsize=16)
def compact_work(cut, fast_order=16):
    edges=np.append(np.arange(0,cut,2.),cut)
    z,wz=nodes(max(24,int(.45*cut)),-1.,1.)
    c,wc=nodes(max(32,int(.5*cut)),0.,1.)
    x,wx=nodes(max(70,int(cut*1.05)),0.,1.)
    pulse=2*wx*bump_array(x)
    total=np.zeros(2)
    for lo,hi in zip(edges,edges[1:]):
        om,wo=nodes(fast_order,lo,hi)
        kk=om[:,None]*c
        p1=(om[:,None,None]+kk[:,:,None]*z)/2
        f1=(np.cos(p1[...,None]*x)@pulse)
        p2=(om[:,None,None]-kk[:,:,None]*z)/2
        f2=(np.cos(p2[...,None]*x)@pulse)
        spec=-pi*((f1*f2)@wz)
        int_k=((spec*kk)**2)@wc * om/(64*pi**4)
        total+=(wo@int_k,(wo*om)@int_k)
    return total


def compact_recoil(nu,nr,mu=1.):
    edges=(-1.,-.5,0.,.5,1.)
    u,wu=np.concatenate([np.array(nodes(nu,a,b)) for a,b in zip(edges,edges[1:])],axis=1)
    x,wr=nodes(nr,0.,1.)
    radius=x/(1-x)
    weights=wr/(1-x)**2
    rows=[]
    for s in u:
        loss=0.
        for r,w in zip(radius,weights):
            a,b=float(s+r),float(s-r)
            r=float(r)
            loss += float(w)*r*(wave(a,r,BUMP)*wick(a,r,mu,profile=BUMP)-
                                wave(b,r,BUMP)*wick(b,r,mu,profile=BUMP))
        rows.append(-.5*loss)
    return -8*pi*sum(float(ws)*bump_prime(float(s))*d for s,ws,d in zip(u,wu,rows))
