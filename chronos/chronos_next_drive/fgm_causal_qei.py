"""Conditional affine null budget for the sourced FGM precursor."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from fgm_precursor_gate import KAPPA, source
from fkz_finite_core import quad
from shell_front import bisect


def window(a, b, plateau):
    """H^1_0 sampler: ramp in common history, then nonincreasing until b."""
    if not (0 < a < b and 0 <= plateau < 1):
        raise ValueError("invalid affine interval or plateau")
    start = a + plateau * (b-a)
    width = b-start

    def sampler(x):
        if x <= 0 or x >= b:
            return 0.
        if x < a:
            return x/a
        if x <= start:
            return 1.
        return math.cos(math.pi*(x-start)/(2*width))

    return sampler, 1/a + math.pi**2/(8*width)


def budget(data, coupling=1e-8):
    """Affine on the frozen RN horizon; coupling = G*c_ws in units M^2."""
    if not (math.isfinite(coupling) and coupling > 0):
        raise ValueError("coupling must be finite and positive")

    def affine(v):
        return math.expm1(KAPPA*v)/KAPPA

    a, b = (affine(data["shell"](s)[3]) for s in (2.,5.))

    def weighted(func, breaks=()):
        # P=m_v exp(-2*kappa*v); d(lambda)=exp(kappa*v) dv.
        def integrand(s):
            state=data["shell"](s)
            v=state[3]
            dmdv=data["mass"](v)[1]
            dvds=data["velocity"](state)[2]
            return func(affine(v))*math.exp(-KAPPA*v)*dmdv*dvds
        return quad(integrand,2.,5.,breaks)

    def trial(p):
        g, d=window(a,b,p)
        breaks=(bisect(lambda s:affine(data["shell"](s)[3])-a-p*(b-a),2.,5.),) if p else ()
        j=weighted(lambda x:g(x)**2,breaks)
        return 12*math.pi*j/d,j,d,p

    necessary, j, d, p = max(trial(i/40) for i in range(37))
    # If y'' = -12*pi*P*y/(G*c), y(a)=1, y'(a)=0, then y>0
    # throughout the pulse whenever the Volterra first iterate stays positive.
    sufficient=12*math.pi*weighted(lambda x:b-x)
    return {
        "model":"single local chiral conformal channel, frozen round RN affine chart",
        "input_coupling_over_M2":coupling,
        "affine_onset_over_M":a,
        "affine_end_over_M":b,
        "sampler_plateau_fraction":p,
        "sampler_derivative_norm_times_M":d,
        "weighted_geometric_positive_leak_over_M":j,
        "necessary_Gc_over_M2_for_no_positive_prefix_at_zero_baseline":necessary,
        "necessary_over_nominal":necessary/coupling,
        "unweighted_positive_geometric_leak_over_M":weighted(lambda _:1),
        "max_prefix_lower_bound_over_M_at_zero_baseline":j-coupling*d/(12*math.pi),
        "minimum_positive_baseline_weighted_geometric_flux_over_M":max(0.,j-coupling*d/(12*math.pi)),
        "sufficient_Gc_over_M2_for_local_pointwise_affine_vacuum_compensation":sufficient,
        "baseline_is_not_assigned_to_FGM":True,
        "matched_two_mouth_solution":False,
    }


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    result=budget(source())
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("Necessary Gc/M^2 = {:.9f}; nominal factor {:.4g}; no matched FGM evolution".format(
        result["necessary_Gc_over_M2_for_no_positive_prefix_at_zero_baseline"],
        result["necessary_over_nominal"]))
