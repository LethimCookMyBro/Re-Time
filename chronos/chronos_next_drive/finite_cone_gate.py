"""Verify the orbit-cone curvature identity and finite rotating-source obstructions."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from van_stockum_return import Cylinder, report as cylinder_report


def bonnor(x, eps=0.):
    """Exact Bonnor for eps=0; otherwise an inferred-stress core, not dust."""
    r, z = x
    s = r*r+z*z+eps*eps
    N = r*r/s**1.5
    mu = r*r*(r*r-8*z*z)/(8*s**4)
    return np.array([[-1., N], [N, r*r-N*N]]), math.exp(mu), np.array([1.,0.])


def kerr(x):
    # x=(chi, latitude coordinate theta), with dr/dchi=sqrt(Delta) outside r_+.
    chi, theta = x
    a = .8
    r = 1+.6*math.cosh(chi)
    S = math.sin(theta)**2
    Sigma = r*r+a*a*(1-S)
    B = np.array([[-1+2*r/Sigma, -2*a*r*S/Sigma],
                  [-2*a*r*S/Sigma, S*(r*r+a*a+2*a*a*r*S/Sigma)]])
    return B, Sigma, np.array([1.,-B[0,1]/B[1,1]])


def axial_vacuum(x):
    r, _ = x
    cyl = Cylinder()
    return cyl.block(r)[0], cyl.scale(r)**2, cyl.transport(r,np.array([1.,0.]))


def future_null(B, U, sign):
    vals, vecs = np.linalg.eigh(B)
    if not (vals[0] < 0 < vals[1]) or U@B@U >= 0:
        raise ValueError("require a Lorentzian orbit and a future timelike reference")
    for root in (-1,1):
        k = math.sqrt(vals[1])*vecs[:,0]+root*math.sqrt(-vals[0])*vecs[:,1]
        k /= np.linalg.norm(k)
        if k@B@U > 0:
            k = -k
        if sign*(k@B@np.array([-k[1],k[0]])) > 0:
            return k
    raise ArithmeticError("failed to label the null direction")


def orbit_identity(metric, point, sign, h):
    """Compare a direct block Ricci jet with the independently differentiated cone angle."""
    x = np.array(point,dtype=float)
    B, f, U = metric(x)
    k = future_null(B,U,sign)
    ell = np.array([-k[1],k[0]])
    inv = np.linalg.inv(B)
    ricci, lap, drift, norm = np.zeros((2,2)), 0., 0., 0.
    for offset in h*np.eye(2):
        vals = [metric(x+sgn*offset) for sgn in (-1,1)]
        D = (vals[1][0]-vals[0][0])/(2*h)
        DD = (vals[1][0]+vals[0][0]-2*B)/h**2
        dlogV = math.log(np.linalg.det(vals[1][0])/np.linalg.det(vals[0][0]))/(4*h)
        angles = []
        for b, _, u in vals:
            a = future_null(b,u,sign)
            angles.append(math.atan2(ell@a,k@a))
        da = (angles[1]-angles[0])/(2*h)
        ricci += (D@inv@D-DD-dlogV*D)/(2*f)
        lap += sum(angles)/h**2/f
        drift += da*dlogV/f
        norm += da*da/f
    rkk = float(k@ricci@k)
    angle = float((k@B@ell)*(lap+drift)-(ell@B@ell)*norm)
    return dict(gtt=float(B[0,0]), axial_norm=float(B[1,1]), ray_angle=math.atan2(k[1],k[0]),
                null_ricci=rkk, angle_ricci=angle, absolute_residual=abs(rkk-angle),
                clock_ray_energy=float(-U@B@k))


def softened_core(eps):
    if eps <= 0:
        raise ValueError("choose a regular positive core size")
    # m=1. At this radius grad N=0 and the off-diagonal source cannot be dust.
    r = math.sqrt(2)*eps
    S = r*r+eps*eps
    B,f,_ = bonnor((r,0.),eps)
    negative = -15*eps**2*r/S**3.5/f
    return dict(epsilon_over_m=eps, witness_r_over_m=r,
                max_N_over_r=2/(3*math.sqrt(3)*eps**2),
                axial_norm_at_stress_witness=float(B[1,1]),
                null_ricci_min_unit_dust_energy=negative,
                null_ricci_min_times_positive_base_factor=negative*f)


def twist_control(a=.37, h=1e-4):
    """Full-coordinate Ricci check of the extra twist square in a noncircular metric."""
    def connection(x):
        g = np.eye(4)
        g[0,0], g[0,3],g[3,0],g[3,3] = -1.,-a*x,-a*x,1-a*a*x*x
        dg = np.zeros((4,4,4))
        dg[2,0,3] = dg[2,3,0] = -a
        dg[2,3,3] = -2*a*a*x
        return np.einsum('ml,ijl->mij',np.linalg.inv(g),
                         dg+dg.swapaxes(0,1)-dg.transpose(1,2,0))/2

    C = connection(0.)
    D = (connection(h)-connection(-h))/(2*h)
    k = np.array([1.,1.,0.,0.])
    # The Ricci derivative trace ∂_b Γ^α_{aα} drops out for a,b=t,phi.
    R = D[2]+np.einsum('iia,ajk->jk',C,C)-np.einsum('ija,aik->jk',C,C)
    actual = float(k@R@k)
    return dict(full_ricci=actual, positive_twist_square=a*a/2, error=abs(actual-a*a/2))


def report():
    cases = (('kerr_ergoregion',kerr,(math.acosh(4/3),1.5)),
             ('infinite_Class_III',axial_vacuum,(4.,.17)),
             ('singular_Bonnor',bonnor,(.8,.2)),
             ('softened_Bonnor',lambda x:bonnor(x,.5),(math.sqrt(2)*.5,0.)))
    checks = {name:[dict(step=h,**orbit_identity(metric,x,-1,h)) for h in (.002,.001,.0005)]
              for name,metric,x in cases}
    path = cylinder_report()['outer_station_refinement'][-1]
    s = path['guide_slowness']
    ring = path['annular_tangent_norm']
    qnorm = ring+2*path['annular_future_dot']**2
    target = checks['infinite_Class_III'][-1]
    return dict(orbit_identity=checks, soft_core=[softened_core(e) for e in (.35,.5,.75,1.)],
                noncircular_twist_control=twist_control(),
                Class_III_ring_angle_overshoot=-math.pi/2-target['ray_angle'],
                Class_III_path_C0_fraction_bound=min((s*s-1)/(s*s+1), -ring/qnorm),
                classical_circular_regular_isolated_NEC_gate="EXCLUDED_BY_MAXIMUM_PRINCIPLE",
                physical_independent_bit="NOT_DEMONSTRATED")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    opt=p.parse_args()
    out=report()
    opt.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"Regular isolated circular+NEC gate: EXCLUDED; soft-core null Ricci (eps=.5, base-scaled) "
          f"{out['soft_core'][1]['null_ricci_min_times_positive_base_factor']:.9f}; "
          f"Class III angle excess {out['Class_III_ring_angle_overshoot']:.9f} rad; "
          "physical independent bit NOT_DEMONSTRATED")
