"""Independent fixed-cap G^theta_theta - Q^2/r^4 check (a=Q=1); no solver imports."""
import json
import math
from pathlib import Path

import numpy as np

D, L, S = 8., 4., 3.
H = 2*D/math.pi
T = S/2


def sample(u, inv_k):
    v = np.clip(u/T, 0., 1.)
    def bump(w):
        return np.exp(-1/np.where(w > 0, w, 1.))*(w > 0)
    chi = bump(v)/(bump(v)+bump(1-v))
    rn = 1/(S-u)
    br = 1/(H*np.cos((L+u)/H))
    b = (1-chi)*br+chi*rn
    dr = inv_k*chi*rn
    return b/(1+dr), dr, b*(1+dr)  # kN, r-1, dy/du


def check(inv_k, n):
    h = T/n
    u = np.arange(-2, n+3)*h
    z, dr, p = sample(u, inv_k)
    def derivatives(f):
        first = (f[:-4]-8*f[1:-3]+8*f[3:-1]-f[4:])/(12*h)
        second = (-f[:-4]+16*f[1:-3]-30*f[2:-2]+16*f[3:-1]-f[4:])/(12*h*h)
        return first, second
    zu, zuu = derivatives(z)
    ru, ruu = derivatives(dr)
    pu = derivatives(p)[0]
    sl = slice(2,-2)
    z, r, p, u = z[sl], 1+dr[sl], p[sl], u[sl]
    # G^theta_theta = z_yy/z + (r_yy + z_y*r_y/z)/r.
    residual = ((zuu-zu*pu/p)/z+(ruu-ru*pu/p+zu*ru/z)/r)/p**2-r**-4
    j = (zu/p)**2-z**2
    zout = (1/T)/(1+inv_k/T)
    j_exact = [-1/H**2, zout**2*((1+inv_k/T)**-4-1)]
    ends = [0,-1]
    assert np.max(np.abs(j[ends]-j_exact)) < 2e-8
    assert np.max(np.abs(residual[ends])) < 3e-6  # exact BR and RN
    i = int(np.argmax(residual))
    return dict(cells=n, max_signed=float(residual[i]), u_at_max=float(u[i]),
                min_signed=float(min(residual)), endpoint_residual=residual[ends].tolist(),
                endpoint_J_measured=j[ends].tolist(), endpoint_J_exact=j_exact)


def horn_control():
    """Invert the proper-distance integral directly, without the arccos expression."""
    b0, v0 = 1/(H*math.cos(L/H)), math.tan(L/H)/H
    stop = 40.
    def run(n):
        y = np.linspace(0., stop, n+1)
        def length(c):
            f = 1/(b0*np.cosh(c*y)+(v0/c)*np.sinh(c*y))
            return float((f[0]+f[-1]+4*f[1:-1:2].sum()+2*f[2:-1:2].sum())*stop/(3*n))
        lo, hi = 1., 2.
        assert length(lo) > S > length(hi)
        for _ in range(50):
            c = (lo+hi)/2
            if length(c) > S:
                lo = c
            else:
                hi = c
        c = (lo+hi)/2
        return dict(cells=n, length_at_unit_curvature=length(1), c=c,
                    excess=c*c-1, length_at_root=length(c))
    coarse, fine = run(8192), run(16384)
    # For c >= 1, the positive comparison solution is >= b0*exp(c*y)/2.
    tail = 2*math.exp(-stop)/b0
    assert abs(fine["length_at_unit_curvature"]-(D-L)) < 1e-10
    assert abs(fine["excess"]-coarse["excess"]) < 1e-9
    return dict(y_stop=stop, omitted_length_upper=tail, coarse=coarse, fine=fine)


def main():
    floor = 1/((H/T)**2-1/math.cos(L/H)**2)
    rows = {}
    for k in [1, 10, 100, 1000, math.inf]:
        a,b = [check(1/k, n) for n in (2000, 4000)]
        delta = abs(a["max_signed"]-b["max_signed"])
        assert delta < 1e-4
        rows[str(k) if math.isfinite(k) else "product_limit"] = {
            "coarse": a, "fine": b, "peak_refinement_delta": delta}
    control = horn_control()
    assert rows["product_limit"]["fine"]["max_signed"] >= control["fine"]["excess"] > floor
    assert abs(rows["1000"]["fine"]["max_signed"]-rows["product_limit"]["fine"]["max_signed"]) < .05
    result = dict(a=1, Q=1, D_base=D, L_base=L, S_base=S,
                  residual="a^2 (G^theta_theta - Q^2/r^4); fixed metric, not a quantum stress calculation",
                  product_limit_weighted_mean_floor=floor, horn_integral_control=control,
                  refinement="fourth-order centered u differences; sampled extrema are not certified global extrema", rows=rows)
    out = Path(__file__).with_name("cap-results.json")
    out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("k, fine maximum, refinement difference")
    for k,row in rows.items():
        print(f"{k}: {row['fine']['max_signed']:.9f} {row['peak_refinement_delta']:.3g}")
    print(f"Product-limit weighted-mean floor: {floor:.9f}")
    print(f"Horn integral: c={control['fine']['c']:.12f}, excess={control['fine']['excess']:.12f}")


if __name__ == "__main__":
    main()
