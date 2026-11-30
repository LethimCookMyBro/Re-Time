"""Static MMP loop mixing: renormalized Dirac energy, pressure and causal return."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from ori_ltb import quadrature
from shell_front import bisect

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mmp_static_gate import line_lengths


def energy_force(throat, outside, mix, n=32):
    """Winding energy and dE/dT at fixed exterior lengths and vertex matrix."""
    outside,mix = np.asarray(outside,float),np.asarray(mix,complex)
    if not (math.isfinite(throat) and throat>0 and outside.ndim==1 and len(outside)>0
            and np.isfinite(outside).all() and np.min(outside)>0
            and mix.shape==(len(outside),len(outside))):
        raise ValueError("finite positive lengths and matching mixer required")
    ident = np.eye(len(outside))
    if not (np.isfinite(mix).all() and np.max(abs(mix.conj().T@mix-ident))<1e-10):
        raise ValueError("stationary passive mixer must be unitary")
    periods = throat+outside
    scale = float(min(periods))
    nodes,weights = quadrature(n)
    # Resolve possible zero mode at k=0; exponential tail after k L_min=72.
    parts = [(nodes**2, 2*nodes*weights)]
    edges = (1.,4.,12.,32.,72.)
    parts.extend((a+(b-a)*nodes,(b-a)*weights) for a,b in zip(edges,edges[1:]))
    es,forces = [],[]
    for xs,ws in parts:
        for x,w in zip(xs,ws):
            k = x/scale
            m = np.exp(-k*periods)[:,None]*mix
            mat = ident+m
            es.append(w*np.linalg.slogdet(mat)[1])
            forces.append(w*k*np.trace(np.linalg.solve(mat,m)).real)
    return -2*math.fsum(es)/(math.pi*scale),2*math.fsum(forces)/(math.pi*scale)


def identity_force(throat,outside):
    return float(math.pi/6*np.sum(1/(throat+np.asarray(outside))**2))


def dipole_mixer(q, retained, theta):
    """P n_x P=J_x/(j+1) compressed to the controlled closed orbital set."""
    k = np.asarray(retained)
    j = (q-1)/2
    a = np.sqrt((k[:-1]+1)*(q-1-k[:-1]))/(2*(j+1))
    a = np.where(np.diff(k)==1,a,0.)
    vals,vecs = np.linalg.eigh(np.diag(a,1)+np.diag(a,-1))
    return (vecs*np.exp(1j*theta*vals))@vecs.T


def finite_orbits(q,n=96):
    k = np.arange(q)
    nu = 2*k/(q-1)
    # Exclude the small-flux lines for which the MMP exterior approximation is not controlled.
    use = nu>=.25
    k,nu = k[use],nu[use]
    return k, nu, np.r_[line_lengths(nu[:-1],n),1.]


def equilibrium(throat_outside,mix,ratio=.1,n=24):
    """All active orbitals use the same variational T, d=1; only first bracket is sought."""
    b = np.asarray(throat_outside)
    count = len(b)
    a,c = math.pi*count*ratio/16,math.pi*count/24
    base = lambda t: -2*a/t**3-c/t**2+identity_force(t,b)
    t0 = bisect(base,1.,max(32.,8*max(b)))
    if np.array_equal(mix,np.eye(count)):
        return t0,t0
    f = lambda t: -2*a/t**3-c/t**2+energy_force(t,b,mix,n)[1]
    prev = t0
    for end in np.geomspace(t0,128*t0,26)[1:]:
        if f(end)>0:
            return t0,bisect(f,prev,float(end))
        prev = float(end)
    return t0,None


def pulse(x,width):
    return math.sin(math.pi*x/width)**2 if 0<x<width else 0.


def return_sample(t,periods,mix,source,width=.2):
    """First two terms of the retarded seam recurrence; before 3 min(L) exact."""
    periods = np.asarray(periods,float)
    if t>=3*min(periods):
        raise ValueError("third lap can reach the observation event")
    # y(t)=-D(delay) U [source(t)+y(t)]; an antiperiodic sign per lap.
    injected = mix@source
    first = -injected*np.array([pulse(t-x,width) for x in periods])
    second = np.array([sum(mix[i,j]*injected[j]*pulse(t-x-y,width)
                           for j,y in enumerate(periods)) for i,x in enumerate(periods)])
    return first+second


def commensurate_spectrum(m,n,theta):
    """Independent Dirac winding energy from discrete ladders (length unit 1)."""
    p = np.zeros(m+n+1)
    p[0]=p[-1]=1.
    p[m]+=math.cos(theta)
    p[n]+=math.cos(theta)
    roots = np.polynomial.polynomial.polyroots(p)
    if not np.allclose(abs(roots),1.,atol=2e-10,rtol=0):
        raise ArithmeticError("eigenphases must be on the unit circle")
    offsets = (np.angle(roots)/(2*math.pi))%1
    return float(math.pi*np.sum(2*(offsets-.5)**2-1/6))


def run(q=16,n=24):
    k,nu,b = finite_orbits(q)
    N = len(k)
    eye = np.eye(N)
    ua = dipole_mixer(q,k,math.pi/2)
    mid = dipole_mixer(q,k,2.)
    ub = dipole_mixer(q,k,math.pi)
    rows = []
    for label,u in (("identity",eye),("dipole_pi_over_2",ua),("dipole_2rad",mid),
                    ("dipole_pi",ub),("periodic_control",-eye)):
        t0,root = equilibrium(b,u,n=n)
        ev,force = energy_force(t0,b,u,n)
        row=dict(contact=label,unmixed_throat=t0,stationary_throat=root,
                 winding_energy_at_unmixed_throat=ev,force_ratio_at_unmixed_throat=force/identity_force(t0,b),
                 root_search_upper_over_d=128*t0,
                 first_geometric_lap_bound=(root+float(min(b))) if root is not None else None)
        if root is not None:
            periods = root+b
            source = eye[:,-1]
            lo = float(min(periods))
            ts = (0.,lo-1e-3,lo+.05,lo+.1,2*lo+.1)
            row["response"] = [{"t":t,"transfer_norm":float(np.linalg.norm(return_sample(t,periods,u,source)))} for t in ts]
        rows.append(row)
    theta = .83
    rot = np.array([[math.cos(theta),-math.sin(theta)],[math.sin(theta),math.cos(theta)]])
    e,force = energy_force(.5,(.5,2.5),rot,n)
    return dict(scope="directed graph with static shared throat, free winding Dirac vacuum, no 4D self-energy of connector",
                q=q,retained_orbitals=N,d0_over_d=.1,quadrature=n,nu=nu.tolist(),exterior_over_d=b.tolist(),
                cases=rows,commensurate={"spectrum":commensurate_spectrum(1,3,theta),"winding":e},earlier_bit="NOT_DEMONSTRATED")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--q",type=int,default=16,choices=(16,32,64))
    cli.add_argument("--nodes",type=int,default=24,choices=(24,48,64))
    args=cli.parse_args()
    out=run(args.q,args.nodes)
    args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    for r in out["cases"]:
        print("{contact}: force ratio={force_ratio_at_unmixed_throat:.10g}; stationary T/d={stationary_throat}; lap floor/d={first_geometric_lap_bound}".format(**r))
    print("Independent commensurate spectrum residual: {:.3g}".format(abs(out['commensurate']['spectrum']-out['commensurate']['winding'])))
