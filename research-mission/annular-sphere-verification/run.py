"""Compare exact embedded incoming spheres and screen the finite exterior."""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/"chronos/chronos_next_drive"))
from annular_sphere import R, WIDTH, expansion_bound, incoming_lower, measure, reference, sphere


def checks(v):
    assert abs(v["gauss_bonnet"]-4*math.pi)<1e-7,v
    assert all(abs(a)<3e-8 for k in ("P","L","G") for a in v["charges"][k]),v


def main():
    prev=here.parent/"annular-chart-verification/collar_summary.json"
    old=json.loads(prev.read_text())["fine"]
    assert old["radius"]==8. and old["eps"]==.03 and old["sampled_theta_out"][0]<0<old["sampled_theta_out"][1]
    p0=reference(8.)
    continuum=expansion_bound((7.75,8.25),.03,p0)
    assert continuum["margin"]>.016 and incoming_lower(8.25,.03,p0)>.5
    print("selected reference",p0,"whole collar expansion margin",continuum["margin"])
    resolutions=[measure(8.,.03,p0,n,ang,h) for n,ang,h in ((16,16,4e-5),(24,24,2e-5),(36,32,1e-5))]
    for x in resolutions: checks(x)
    fine=resolutions[-1]
    low=resolutions[-2]
    E=abs(fine["charges"]["E"]-low["charges"]["E"])
    h6=abs(fine["X_H6_outgoing_trace"]["lower_bound"]/low["X_H6_outgoing_trace"]["lower_bound"]-1)
    h4=abs(fine["H4_boost_invariant_product"]["lower_bound"]/low["H4_boost_invariant_product"]["lower_bound"]-1)
    assert E<1e-7 and max(h6,h4)<1e-7
    assert fine["theta_out"][0]>continuum["margin"] and fine["theta_in"][1]<-continuum["margin"]
    print("centered sphere theta_out",fine["theta_out"],"theta_in",fine["theta_in"])
    print("CR raw charges",fine["charges"],"Schwarzschild-normalized E",fine["E_mass_normalized"])
    print("H6 outgoing trace bound",fine["X_H6_outgoing_trace"]["lower_bound"],
          "H4 boost-invariant product bound",fine["H4_boost_invariant_product"]["lower_bound"])
    print("refinement deltas E absolute / H6 relative / H4 relative:",E,h6,h4)

    amplitudes=[]
    for eps in (1e-6,.00375,.0075,.015,.03,.045,.06):
        v=measure(8.,eps,p0,24,24)
        checks(v)
        amplitudes.append(v)
        print("eps",eps,"normalized E/eps",v["E_mass_normalized"]/eps,
              "H6 lower",v["X_H6_outgoing_trace"]["lower_bound"])
    assert abs(amplitudes[0]["E_mass_normalized"]/amplitudes[0]["eps"]-2.5997241597741852)<1e-3

    candidates=[]
    for r in (3.25,3.75,4.5,6.,8.,10.):
        for d in (0.,.5,1.5):
            if math.hypot(R+WIDTH,d+1)>=r:
                continue
            P=reference(math.sqrt(r*r-(d+.5)**2))
            bounds=expansion_bound((r,r),.03,P,d)
            if incoming_lower(r,.03,P)>0:
                v=measure(r,.03,P,16,16,depth=d)
                checks(v)
                v["bound"]=bounds
                candidates.append(v)
    admissible=[v for v in candidates if v["bound"]["margin"] is not None and v["bound"]["margin"]>0]
    assert len(admissible)>0
    best=min(admissible,key=lambda v:v["X_H6_outgoing_trace"]["lower_bound"])
    best_replay=measure(best["radius"],.03,best["p0"],32,32,depth=best["depth"])
    checks(best_replay)
    assert abs(best_replay["X_H6_outgoing_trace"]["lower_bound"]/best["X_H6_outgoing_trace"]["lower_bound"]-1)<1e-6
    print("certified candidates",len(admissible),"of",len(candidates),"least tested H6",
          best_replay["radius"],best_replay["depth"],best_replay["X_H6_outgoing_trace"]["lower_bound"])

    M,a,R_join,r_s,earlier=.125,8.,16.,18.,.05
    gap=(2*math.sqrt(4*math.pi)*M-fine["charges"]["E"])/a
    rstar=lambda r: r+2*M*math.log(r/(2*M)-1)
    connector=earlier/math.sqrt(1-2*M/r_s)+2*(rstar(r_s)-rstar(R_join))
    assert gap>0 and connector>2*(r_s-R_join)+earlier
    print("hypothetical Schwarzschild charge gap (rescaled) / minimum Killing regression",gap,connector)
    # Portable corner jet without pretending that a null hypersurface has been propagated.
    mu=(np.arange(416)+.5)/208-1
    az=2*math.pi*np.arange(48)/48
    corner=sphere(8.,.03,p0,np.arccos(mu)[:,None],az[None,:])
    points=here/"S8_CORNER.npz"
    keys=("q","chr_out","chr_in","eta","theta_out","theta_in","alpha_out","alpha_in","rho")
    np.savez_compressed(points,mu=mu,azimuth=az,Omega=np.ones_like(corner["rho"]),
                        **{k:corner[k] for k in keys})
    with np.load(points,allow_pickle=False) as f:
        assert all(np.array_equal(f[k],corner[k]) for k in keys)
        assert f["q"].shape==(416,48,2,2)
    print("reopened corner jet:",416*48,"samples")
    # Both are necessary screens only. No glued collar or physical connector is modeled.
    out=dict(previous_sha256=hashlib.sha256(prev.read_bytes()).hexdigest(),previous_sphere=old,
             matched_reference=p0,collar_radii=[7.75,8.25],entire_ball_normal_lower=incoming_lower(8.25,.03,p0),
             expansion_bound=continuum,resolutions=resolutions,refinement=[E,h6,h4],
             amplitudes=amplitudes,candidate_sweep=candidates,best_replay=best_replay,
             corner=dict(path=points.name,sha256=hashlib.sha256(points.read_bytes()).hexdigest(),
                         basis="round orthonormal unit-sphere angular frame, unrescaled radius 8",
                         fields=list(keys)+["Omega"],null_lapse_jets="NOT_INCLUDED",samples=416*48),
             conditional_exterior=dict(M=M,join_areal_radius=R_join,station_areal_radius=r_s,early_proper=earlier,
                                       energy_projection_gap_scaled=gap,Killing_time_regression_min=connector),
             full_X_norm="NOT_EVALUATED",vacuum_seam="NOT_CONSTRUCTED",earlier_bit="NOT_DEMONSTRATED")
    (here/"sphere_results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
