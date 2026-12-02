"""Replay finite-source incoming shock diagnostics; no postcollision metric assumed."""
import argparse
import json
from math import pi, sqrt, tan
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.polynomial import polyval

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"chronos"/"chronos_next_drive"))
from finite_gott import (box_clearance,closed_ng,diagnostics,gott_index,line_impulse,
                         necessary_alpha,point_control,ribbon,slab_width,solve_boundary,symmetric_route)


def run():
    L,d,w,taper=1.,.1,.006,.025
    e=L-taper
    gap=d-2*w
    af=necessary_alpha(e,gap)
    trial=1.08
    gmu=trial/(4*pi*64)
    xx,yy=symmetric_route(d,gmu,64)
    x0=d*trial/(trial**2-1)
    y0=trial*x0-d/2
    kick,tidal=line_impulse(L,y0,trial)
    kick_lo=line_impulse(L-2*taper,y0+w,trial)[0]
    kick_hi=line_impulse(L,y0-w,trial)[0]
    strict_kick_ratio=(trial**2-1)/(trial**2+1)*tan(pi*(trial-1)/(2*trial))
    assert 1<gott_index(gmu,64)<af and 2*x0>L and kick_lo<kick<kick_hi<.5
    assert d/L>strict_kick_ratio
    print(f"Finite exclusion α<={af:.12g}; Gott-index(64)={gott_index(gmu,64):.12g}; "
          f"thin inherited route 2x={2*x0:.12g}, kick fraction={kick:.12g}.",flush=True)
    print(f"Smooth ribbon kick fraction bracket=[{kick_lo:.12g},{kick_hi:.12g}]; "
          f"thin alpha*kick>1 would require d/L<{strict_kick_ratio:.12g}.",flush=True)

    # Exact closed loop stress integral in flat spacetime before gravitational matching.
    ct=[]
    T=.17
    for g in (8,32,128,512):
        ds,x,v,q=closed_ng(L,d,g,T)
        beta=sqrt(1-1/g**2)
        straight=np.abs(v[:,0])>=beta-2e-14
        fraction=float(ds[~straight].sum()/ds.sum())
        assert abs(ds.sum()-2*(g*L+d))<2e-12 and np.linalg.norm(ds@v)<2e-12
        assert abs(fraction-(d+2*T)/(g*L+d))<2e-12
        ct.append({"gamma":g,"closure_and_end_energy_fraction":fraction,
            "total_over_2_lambda_L":float(ds.sum()/(2*g*L)),
            "slice_Tuu_over_lambda_L":float(ds@(((1+v[:,0])**2-q[:,0]**2)/4)/(g*L)),
            "forward_plateau_integrated_Tuu_factor_at_fixed_v":(1+beta)/2})
    print("Conserved flat NG end fractions:",[x["closure_and_end_energy_fraction"] for x in ct],flush=True)

    c=point_control(1.,.37)
    p=polyval(.37,c)
    control=diagnostics(c,1.,np.array([complex(p)]),np.array([1.]))
    assert control["max_relative_flux_product_residual"]<2e-12
    support_radius=sqrt((d/2+w)**2+(L/2)**2)
    ample=16*pi*support_radius/e

    # Validate the same physical profiles on finer, shifted grids.
    rows=[]
    previous=None
    fine={}
    for degree,nz,ny in ((63,28,8),(111,44,10),(239,96,12)):
        q1,w1=ribbon(L,d,w,taper,nz,ny)
        q2,w2=ribbon(L,d,w,taper,nz+22,ny+6)
        if previous is None:
            previous,_=solve_boundary(2.2,q1,w1,degree)
        for alpha in (1.5,1.45):
            c,it=solve_boundary(alpha,q1,w1,degree,previous)
            D=diagnostics(c,alpha,q2,w2,2100)
            D["full_box_margin_lower"]=box_clearance(c,L,d,w)
            D.update(alpha=alpha,degree=degree,source_nodes=[nz,ny],iterations=it)
            assert D["full_box_margin_lower"]>0 and D["re_derivative_lower"]>0
            rows.append(D)
            if degree==239:
                assert D["max_relative_flux_product_residual"]<9e-6
                fine[str(alpha)]=c.tolist()
            if alpha==1.5:
                previous=c
            print(degree,alpha,D,flush=True)
    for f in (1.5,1.45):
        rr=[a["max_relative_flux_product_residual"] for a in rows if a["alpha"]==f]
        assert rr[0]>rr[1]>rr[2]
    print("No future collision evolution or earlier-bit channel evaluated.",flush=True)
    return {"scope":"exact flat NG matter control and GR incoming null dust, not finite EAH evolution",
        "parameters":{"L":L,"separation":d,"halfwidth":w,"taper":taper,"effective_length":e,"gap":gap},
        "analytic":{"strict_necessary_alpha":af,"ample_density_sufficient_alpha":ample,
            "at_alpha":trial,"gott_index_gamma64":gott_index(gmu,64),
            "finite_compact_sheet_ruled_out_at_trial":True,"infinite_slab_width":slab_width(d,trial),
            "symmetric_gott_halfspan_gamma64":xx,"symmetric_gott_seam_radius_gamma64":yy,
            "symmetric_gott_halfspan_null_limit":x0,"symmetric_gott_seam_radius_null_limit":y0,
            "finite_uniform_thin_line_kick_over_infinite_at_seam":kick,
            "finite_smooth_ribbon_kick_fraction_bounds_at_seam":[kick_lo,kick_hi],
            "strict_superunit_thin_kick_requires_d_over_L_below":strict_kick_ratio,
            "finite_uniform_thin_line_Phi_yy_at_seam":tidal},
        "ng_at_t_over_L":T,"ng":ct,"exact_point_control":control,
        "finite_ribbon_candidates":rows,"fine_map_coefficients":fine,
        "causal_status":{"future_collision_region":"not evolved","matched_EAH":"not established",
                         "observed_earlier_bit":False}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+"\n",encoding="utf-8",newline="\n")
