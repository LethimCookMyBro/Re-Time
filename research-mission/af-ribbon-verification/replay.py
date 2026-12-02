"""Evaluate exact comparison formulas with independent York-kernel quadrature."""
import argparse
from dataclasses import asdict, replace
import json
from math import pi
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"chronos"/"chronos_next_drive"))
from af_ribbon import (Ribbons, floor_upper, momentum_moments, point_and_band_bounds, probe,
                       quadrature, seed_needed_for_floor)
from cross_ribbon import potential


def run():
    shape=Ribbons()
    block={str(a):{**point_and_band_bounds(shape,a,.2),"whole_plateau_floor_upper":floor_upper(shape,a)}
           for a in (1.08,1.50,3.,10.,100.)}
    targets={str(a):seed_needed_for_floor(shape,a) for a in (1.,1.08,1.50)}
    thin=[]
    for f in (1.,.1,.01,.001,.0001,.00001,.000001,1e-7):
        a=replace(shape,pulse=shape.pulse*f,halfwidth=shape.halfwidth*f)
        b=point_and_band_bounds(a,1.50,.2)
        thin.append(dict(narrowing_factor=f,**b))
    assert block["1.5"]["alpha_slice_upper"]<.66
    assert thin[-1]["arbitrary_amplitude_alpha_cap"]<1

    positions=[(0.,0.,0.),(0.,.5,0.),(2.,.4,.25)]
    rows=[]
    scalar=[]
    for n,m in ((12,54),(22,140),(26,200)):
        nodes=quadrature(shape,n,m)
        rows.append([dict(at=list(p),U=u,Aij=A.tolist(),Jz=J)
                     for p in positions for u,A,J in [probe(shape,nodes,p)]])
        scalar.append([np.r_[a["U"],np.ravel(a["Aij"]),a["Jz"]] for a in rows[-1]])
    error=np.max(np.abs(np.array(scalar[-1])-np.array(scalar[-2])))
    assert error<4e-7
    S=quadrature(shape,18,96)
    x=np.array([.15,.16,.10]); deriv=[]
    for h in (.01,.004,.001):
        r=np.zeros(3)
        for j,e in enumerate(np.eye(3)):
            r+=(probe(shape,S,x+h*e)[1]-probe(shape,S,x-h*e)[1])[:,j]/(2*h)
        deriv.append(float(np.linalg.norm(r)))
    assert deriv[-1]<deriv[0]/85

    far=[float(np.linalg.norm(probe(shape,S,(r,.23*r,.10*r))[1])) for r in (8.,16.,32.)]
    ratios=[far[i]/far[i+1] for i in range(2)]
    assert all(7.9<v<8.1 for v in ratios)
    heat=momentum_moments()
    assert 0<heat["min_null_projection_over_rho_omega2"]<1e-5
    # Old pp profile's continuation value, not new conformal tidal data.
    tidal={str(a):float(2*potential(a)[2]/.01) for a in (1.08,1.50)}
    assert min(tidal.values())>0
    for tag in ("1.08","1.5"):
        r=block[tag]
        print(f"seed {tag}: alpha_slice <= {r['alpha_slice_upper']:.12g}; "
              f"plateau floor <= {r['whole_plateau_floor_upper']:.12g}; "
              f"psi >= {r['psi_lower']:.12g}",flush=True)
    for tag,n in targets.items():
        print(f"target floor {tag}: alpha_seed >= {n:.12g}",flush=True)
    print(f"For narrowing factor {thin[-1]['narrowing_factor']:.1e}, all-amplitude alpha cap "
          f"{thin[-1]['arbitrary_amplitude_alpha_cap']:.12g}.",flush=True)
    print(f"York quadrature difference {error:.12g}; vacuum div norms {deriv}; far ratios {ratios}.",flush=True)
    print(f"Strict null-projection fraction {heat['min_null_projection_over_rho_omega2']:.12g}. "
          "No evolution or non-Cauchy extension evaluated.",flush=True)
    return dict(geometry=asdict(shape),bounds=block,target_seed_lower=targets,narrowing=thin,
                newton_york_probes=rows,quadrature_refinement_delta=float(error),
                York_vacuum_divergence=deriv,York_far_doubling_ratios=ratios,
                momentum=heat,old_pp_transverse_Phi_yy=tidal,
                causal_status="analytic AF preparation only; no extension or backward intervention run")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8")
