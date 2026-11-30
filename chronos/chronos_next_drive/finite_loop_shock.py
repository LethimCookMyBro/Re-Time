"""Finite null annuli: incoming-sheet trapping, ribbon holonomy and causal scope."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss


def root(fn, lo, hi):
    flo, fhi = fn(lo), fn(hi)
    if flo*fhi >= 0:
        raise ValueError("strict root bracket required")
    for _ in range(56):
        mid = (lo+hi)/2
        if fn(mid)*flo > 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def eg_scales(a):
    """Dimensionless impact, nearest clearance and one-domain area divided by pi*S^2."""
    if not 0 <= a < 1:
        raise ValueError("EG parameter must be in [0,1)")
    if a == 0:
        return 0.,1.,1.
    factor = (1-a*a)/a
    u = math.atanh(a*a)
    return (2*factor*u, factor*math.atanh(a/(1+a+a*a)),
            (1-a*a)**2*u/(a*a))


def thresholds():
    best_a = root(lambda a:a+a*a+a**3-1,0.,1.)
    # b'(a)=0 has one positive root: ((1+x)^2 atan h(x)/x) increases in x=a^2.
    xmax = root(lambda x:(1+x)**2*math.atanh(x)/x-2,.01,.99)
    bmax = eg_scales(math.sqrt(xmax))[0]
    impact,clear,_ = eg_scales(best_a)
    return dict(best_disjoint_a=best_a,max_full_disjoint_Rout_over_S=clear,
                disjoint_S_over_Rout_threshold=1/clear,disjoint_b_over_S_at_limit=impact,
                point_impact_max_over_S=bmax,point_impact_max_a=math.sqrt(xmax))


def annular_fraction(r,w):
    """Unit-radius fiducial annulus, mass per radial interval ∝ (1-x^2)^3."""
    if not 0 < w < 1:
        raise ValueError("require a positive half-width below the mean radius")
    x = (r-1)/w
    if x <= -1:
        return 0.
    if x >= 1:
        return 1.
    return (35/32)*(x-x**3+3*x**5/5-x**7/7+16/35)


def head_on(w,S):
    # In circular domains r=S*F(r); maximize F(r)/r to find the first root.
    def stationarity(r):
        x=(r-1)/w
        return annular_fraction(r,w)-r*(35/32)*max(0.,1-x*x)**3/w
    peak=root(stationarity,1.,1+w)
    threshold=peak/annular_fraction(peak,w)
    return dict(half_width=w,S_over_R=S,threshold_for_circular_incoming_seam=threshold,
                threshold_radius_over_R=peak,
                outer_seam_over_R=S if S>1+w else None)


def ribbon_holonomy(S,b,w,inner,outer):
    """Compose two based ribbon holonomies in a common flat incoming frame."""
    if not (S>0 and w>0 and b>2*(1+w) and 0 < inner < 1-w <= 1+w < outer < b-(1+w)):
        raise ValueError("require disjoint annuli and radii sampling a facing inner/outer ribbon")
    # u-rotation kick = (grad Phi_out-grad Phi_in)/2, and v-rotation opposite.
    q=S/outer
    N=np.array([[1.,0.,0.],[-q,1.,0.],[q*q,-2*q,1.]])
    M=np.array([[1.,2*q,q*q],[0.,1.,q],[0.,0.,1.]])
    P=M@N
    eta=np.array([[0.,0.,-.5],[0.,1.,0.],[-.5,0.,0.]])
    trace=float(np.trace(P))
    return dict(S_over_R=S,b_over_R=b,support_gap_over_R=b-2*(1+w),
                ribbon_inner_over_R=inner,ribbon_outer_over_R=outer,
                kick_magnitude=q,lorentz_trace_2plus1=trace,
                lorentz_metric_error=float(np.max(np.abs(P.T@eta@P-eta))),
                hyperbolic=bool(q>2),
                full_support_disk_excluded_by_point_impact_cap=bool(b>S*thresholds()['point_impact_max_over_S']))


def annular_seam(S,a,w,azimuth_samples=512):
    """Check EG normal derivatives using the extended positive energy measure itself."""
    b0,d0,area0=eg_scales(a)
    R_out=1+w
    b,d=S*b0,S*d0
    if not (0<a<1 and 0<w<1 and b>2*R_out and d>R_out):
        raise ValueError("require strict separation and containment of both support disks")
    f=S*(1-a*a)/a
    cir=np.exp(2j*math.pi*np.arange(azimuth_samples)/azimuth_samples)
    x,wt=leggauss(16)
    energies=(1-x*x)**3*wt*(35/32)
    rim=np.exp(2j*math.pi*np.arange(129)/129)
    derivative=S*(1-a*a)/abs(1-a*a*rim**2)
    normals=[]
    max_preimage=0.
    for sign in (-1,1):
        # Push the radial physical mass measure through the inverse conformal map.
        src=sign*b/2+(1+w*x[:,None])*cir
        disk=np.tanh(src/f)/a
        max_preimage=max(max_preimage,float(np.max(np.abs(disk))))
        vals=[]
        inside=1-abs(disk)**2
        for z in rim:
            kernel=inside/abs(z-disk)**2
            vals.append(float(energies@np.mean(kernel,axis=1)))
        normals.append(2*S*np.array(vals)/derivative)
    mismatch=np.max(abs(normals[0]*normals[1]-4))
    return dict(S_over_R=S,a=a,b_over_R=b,support_gap_over_R=b-2*R_out,
                min_clearance_over_R=d,containment_margin_over_R=d-R_out,
                max_source_disk_preimage_radius=max_preimage,azimuth_samples=azimuth_samples,
                max_normal_product_minus_four=float(mismatch),
                two_piece_surface_area_over_R2=2*math.pi*S*S*area0)


def report():
    gate=thresholds()
    margins=[annular_seam(2.75,gate["best_disjoint_a"],.02,i) for i in (128,256,512)]
    return dict(thresholds=gate,head_on_smooth_annulus=[head_on(w,2.) for w in (.02,.1,.25)],
                local_hyperbolic_witness=ribbon_holonomy(2.25,2.20,.02,.95,1.05),
                disjoint_trapped_surface_refinement=margins,
                infinite_Gott_limit_S_over_R=2.,
                incoming_regular_patch_time_function=True,
                post_collision_clock_order="NOT_CALCULATED",
                physical_independent_bit="NOT_DEMONSTRATED")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    out=report()
    args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    a=out["local_hyperbolic_witness"]
    b=out["disjoint_trapped_surface_refinement"][-1]
    print(f"Finite null annuli: ribbon trace={a['lorentz_trace_2plus1']:.9f}; "
          f"disjoint trapped boundary normal residual={b['max_normal_product_minus_four']:.3g}; "
          f"full-support threshold S/Rout>{out['thresholds']['disjoint_S_over_Rout_threshold']:.9f}; "
          "post-collision clock NOT_CALCULATED")
