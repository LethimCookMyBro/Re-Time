"""Same-clock causal path with an exact DEC Rindler cap on a Class III cylinder."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np

from fkz_finite_core import quad


@dataclass(frozen=True)
class Cylinder:
    w: float = .65  # a R; dimensionless radial and time coordinates use R=1.

    def __post_init__(self):
        if not .5 < self.w < 1:
            raise ValueError("require Class III with no azimuthal CTC inside the dust")

    @property
    def wave(self):
        return math.sqrt(4*self.w**2-1)

    @property
    def beta(self):
        return math.atan(self.wave)

    def radius(self, phase):
        return math.exp(phase/self.wave)

    @property
    def first_band(self):
        return tuple(self.radius(n*math.pi-3*self.beta) for n in (1, 2))

    def block(self, r):
        """Orbit matrix and analytic r derivative; Gaussian normal uses H_rr."""
        w = self.w
        if r <= 1:
            return (np.array([[-1., w*r*r], [w*r*r, r*r*(1-w*w*r*r)]]),
                    np.array([[0., 2*w*r], [2*w*r, 2*r-4*w*w*r**3]]))
        H0 = np.array([[-1., w], [w, 1-w*w]])
        C = np.array([[1., w], [w, 1-3*w*w]])
        phase = self.wave*math.log(r)
        c, s = math.cos(phase), math.sin(phase)
        block = c*H0+s*C/self.wave
        return r*block, block-self.wave*s*H0+c*C

    def scale(self, r):
        return math.exp(-self.w**2/2)*r**(-self.w**2) if r >= 1 else math.exp(-(self.w*r)**2/2)

    def transport(self, r, vector):
        """Parallel transport a t-phi vector radially from the dust surface."""
        H0, D = self.block(1.)
        Jv = np.linalg.solve(H0, (D-H0) @ vector)
        half = self.wave*math.log(r)/2
        return (math.cos(half)*vector-math.sin(half)*Jv/self.wave)/math.sqrt(r)

    def negative_flux(self, r):
        _, dH = self.block(r)
        k = self.transport(r, np.array([1-self.w, -1.]))
        return float(r*(k @ dH @ k)/2)  # V*K_kk; V = r*sqrt(H_rr).


def rindler_dec_window(cyl, gap):
    """Open interval of scaled accelerations with strict type-I DEC."""
    if not 0 < gap < math.pi:
        raise ValueError("cut must lie on the post-annulus positive-L arc")
    w2 = cyl.w**2
    denom = cyl.wave/math.tan(gap)+1+2*w2
    upper = 1-2*w2
    if upper <= 0 or denom <= 0:
        return None
    lower = 2*w2*(2+w2)/denom
    return (lower, upper) if lower < upper else None


def rindler_cap(cyl, gap=.02, accel=.07):
    """Glue where the first chronology band has ended. accel = V_s*A_proper."""
    if not (0 < gap < math.pi and accel > 0):
        raise ValueError("positive acceleration and cut in the next L>0 arc required")
    r = cyl.radius(2*math.pi-3*cyl.beta+gap)
    H, dH = cyl.block(r)
    M, L = H[0, 1], H[1, 1]
    eps = math.copysign(1, cyl.transport(r, np.array([1., 0.]))[0])
    u = eps*np.array([math.sqrt(L)/r, -M/(r*math.sqrt(L))])
    ortho = np.column_stack((u, [0., 1/math.sqrt(L)]))
    KM = np.diag([0., 0., -cyl.w**2])
    KM[:2, :2] = r/2 * (ortho.T @ dH @ ortho)  # both K matrices scaled by the same V_s
    KP = np.diag([-accel, 0., 0.])
    eta = np.diag([-1., 1., 1.])
    jump = KP-KM
    S = np.trace(eta@jump)*eta-jump
    E, j, p, pz = S[0, 0], S[0, 1], S[1, 1], S[2, 2]
    if E+p <= 2*abs(j):
        raise ValueError("shell has no strict type-I boost in the t-phi block")
    disc = math.sqrt((E+p)**2-4*j*j)
    rho, pa = (E-p+disc)/2, (p-E+disc)/2
    V = r*cyl.scale(r)
    return dict(radius=r, M=float(M), L=float(L), future_t_sign=eps,
                post_annulus_phase=gap, scaled_acceleration=accel, proper_acceleration=accel/V, V=V,
                strict_DEC_scaled_acceleration_window=rindler_dec_window(cyl,gap),
                scaled_rest_density=float(rho), scaled_axial_pressure=float(pz),
                scaled_azimuthal_pressure=float(pa), scaled_DEC_margin=float(rho-max(abs(pa),abs(pz))),
                scaled_normal_balance=float(np.sum((KP+KM)/2*(eta@S@eta))),
                induced_frame_error=float(np.max(np.abs(ortho.T@H@ortho-eta[:2,:2]))),
                scaled_cone_cap_NEC_upper_bound=float(cyl.negative_flux(r)))


def outside_return(cyl, cap, turn=4., station=1., extra_turns=0, panels=16):
    """Piecewise timelike directed path, not a freely propagating closed ray."""
    b0, b1 = cyl.first_band
    if not (b0 < turn < b1 and 0 < station and isinstance(extra_turns,int) and extra_turns >= 0
            and isinstance(panels,int) and panels >= 1):
        raise ValueError("use the first chronology band and an outside station")
    H, _ = cyl.block(turn)
    A, r, eps = cap['proper_acceleration'], cap['radius'], cap['future_t_sign']
    L, M = cap['L'], cap['M']
    B = M/L
    slowness = 1.01  # each radial leg is strictly inside the future cone
    xb, xs = math.log(turn), math.log(r)
    breaks = tuple(xb+(xs-xb)*i/panels for i in range(1,panels))
    u0 = np.array([1.,0.])

    def drift(x, j):
        rr = math.exp(x)
        return rr*cyl.scale(rr)*cyl.transport(rr,u0)[j]

    dt, dphi = (float(2*slowness*quad(lambda x: drift(x,j),xb,xs,breaks)) for j in (0,1))
    dT_end = 2*slowness*math.log1p(A*station)/A
    d = -eps*(-H[1,1]/(H[0,1]+turn))/2  # choose the sign that decreases the station T
    tangent = np.array([d,-1.])
    norm, future_dot = float(tangent@H@tangent), float(tangent@H@cyl.transport(turn,u0))
    factor = 1-B*d
    if not (norm < 0 and future_dot < 0 and factor > 0):
        raise ValueError("prescribed annular guide is not future timelike with usable winding")
    raw_phase = dphi+B*dt
    angle = (raw_phase%(2*math.pi)+2*math.pi*extra_turns)/factor
    phase = raw_phase-factor*angle
    T = dT_end+eps*r/math.sqrt(L)*(dt+d*angle)
    return dict(station_proper_offset=station, annular_radius=turn, guide_slowness=slowness,
                radial_t=dt, radial_phi=dphi, outer_radial_T=dT_end, annular_dtdangle=float(d),
                annular_angle=float(angle), station_phase_error=float(math.remainder(phase,2*math.pi)),
                annular_tangent_norm=norm, annular_future_dot=future_dot,
                station_proper_return=float((1+A*station)*T))


def report():
    cyl = Cylinder()
    cap = rindler_cap(cyl)
    return dict(spin_aR=cyl.w, chronology_band=list(cyl.first_band),
                stationary_dust_chart_ergo_radius=cyl.radius(cyl.beta),
                conical_cap_flux_at_dust=1-2*cyl.w,
                vacuum_flux_checks=[cyl.negative_flux(r) for r in (1., 4., 10., cap['radius'])],
                rindler_cap=cap, outer_station_refinement=[outside_return(cyl,cap,panels=n) for n in (4,16,64)],
                local_end_is_causal=True, physical_independent_bit="NOT_DEMONSTRATED")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    data = report()
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"Rindler DEC margin 8piG*V={data['rindler_cap']['scaled_DEC_margin']:.9f}; "
          f"same exterior clock delta_tau/R={data['outer_station_refinement'][-1]['station_proper_return']:.9f}; "
          "independent physical bit NOT_DEMONSTRATED")
