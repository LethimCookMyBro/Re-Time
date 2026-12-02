"""Retarded first-order exterior of finitely translated massive/null graphs (c=1)."""
from dataclasses import dataclass
from math import dist, exp, isfinite, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss


@dataclass(frozen=True)
class Beam:
    direction: int
    emission: float
    offset: float
    length: float
    energy: float
    emitter: float
    absorber: float

    def __post_init__(self):
        values = (self.emission, self.offset, self.length, self.energy, self.emitter, self.absorber)
        if not (self.direction in (-1, 1) and all(map(isfinite, values)) and
                self.length > 0 and 0 < 2*self.energy < self.emitter and self.absorber > 0):
            raise ValueError("positive masses/length, sub-threshold recoil and axial direction required")

    @property
    def endpoints(self):
        x = self.direction*self.length/2
        return np.array((-x, self.offset, 0.)), np.array((x, self.offset, 0.))


def _bump(x):
    return np.exp(-1/np.maximum(1-x*x, np.finfo(float).tiny))


_norm_x, _norm_w = leggauss(96)
_BUMP_INTEGRAL = float(_norm_w @ _bump(_norm_x))


class RetardedAperture:
    def __init__(self, beams, aperture, time_width, coupling, order, time_order):
        self.beams = tuple(beams)
        self.aperture = np.asarray(aperture, dtype=float)
        self.time_width = time_width
        self.coupling = coupling
        if not (self.beams and self.aperture.shape == (3,) and np.isfinite(self.aperture).all() and
                (self.aperture > 0).all() and isfinite(time_width) and time_width > 0 and
                isfinite(coupling) and coupling > 0 and order >= 2 and time_order >= 2):
            raise ValueError("positive smoothing widths, gravitational coupling and quadrature orders required")
        x, w = leggauss(order)
        weighted = w*_bump(x)
        weighted /= weighted.sum()
        self.points = np.stack(np.meshgrid(*(x,)*3, indexing="ij"), axis=-1).reshape(-1, 3)*self.aperture
        self.weights = np.einsum("i,j,k->ijk", weighted, weighted, weighted).ravel()
        self.nodes_t, self.weights_t = leggauss(time_order)

    def choice_front(self, xyz, choice_time):
        """Infimum of branch support and minimum time slack for a common trigger."""
        point = np.asarray(xyz, dtype=float)
        early, slack = [], []
        for beam in self.beams:
            e, _ = beam.endpoints
            distance = np.abs(e-point)
            early.append(beam.emission-self.time_width+np.linalg.norm(np.maximum(distance-self.aperture, 0)))
            slack.append(beam.emission-self.time_width-choice_time-np.linalg.norm(distance+self.aperture))
        return float(min(early)), float(min(slack))

    def _integrate(self, start, end, integrand):
        width = self.time_width
        low, high = np.maximum(-width, start), np.minimum(width, end)
        indices = np.flatnonzero(high > low)
        if not indices.size:
            return np.zeros(3)
        midpoint, half = (high[indices]+low[indices])/2, (high[indices]-low[indices])/2
        tau = midpoint[:, None]+half[:, None]*self.nodes_t
        weights = (self.weights[indices]*half/(width*_BUMP_INTEGRAL))[:, None]*self.weights_t*_bump(tau/width)
        return np.einsum("ij,ijk->k", weights, integrand(tau, indices))

    def trace_reversed(self, time, xyz, active=True):
        """Return upper components (bar h^00, bar h^0x, bar h^xx)."""
        point = np.asarray(xyz, dtype=float)
        # shortcut: exclude the beam slab in numerical quadrature; use singularity-aware cubature inside it.
        if not (point.shape == (3,) and np.isfinite(point).all() and isfinite(time) and abs(point[2]) > self.aperture[2]):
            raise ValueError("sample a finite event outside the source z slab")
        values = np.zeros(3)
        for beam in self.beams:
            e, a = beam.endpoints
            p = point-self.points
            retarded = []
            for origin, vertex, mass, change in (
                    (e, beam.emission, beam.emitter, -beam.energy),
                    (a, beam.emission+beam.length, beam.absorber, beam.energy)):
                dx, dy, dz = (p-origin).T
                transverse2 = dy*dy+dz*dz
                radius = np.sqrt(dx*dx+transverse2)
                values[0] += mass*(self.weights @ (1/radius))
                front = time-vertex-radius
                retarded.append(front)
                if not active:
                    continue
                energy, momentum = mass+change, beam.direction*change
                velocity = momentum/energy
                moments = np.array((energy, momentum, momentum*velocity))

                def change_at(tau, i):
                    longitudinal = dx[i, None]-velocity*(time-vertex-tau)
                    denom = np.sqrt(longitudinal**2+(1-velocity**2)*transverse2[i, None])
                    new = moments/denom[..., None]
                    new[..., 0] -= (mass/radius[i])[:, None]
                    return new

                values += self._integrate(np.full_like(front, -self.time_width), front, change_at)
            if active:
                def light(tau, i):
                    denom = time-beam.emission-beam.direction*(p[i, 0, None]-e[0])-tau
                    if not (denom > 0).all():
                        raise ArithmeticError("null retarded denominator must be positive outside the beam")
                    return beam.energy*np.array((1, beam.direction, 1))/denom[..., None]

                values += self._integrate(retarded[1], retarded[0], light)
        return 4*self.coupling*values

    def global_bound(self):
        # Lower Riemann sum proves the exact dimensionless bump integral is >0.42.
        assert sum(exp(-1/(1-(i/32)**2)) for i in range(1,32))/16 > .42
        peak = exp(-1)/.42
        radius = (3*float(np.prod(self.aperture))/(4*pi*peak**3))**(1/3)
        potential_bound = 3/(2*radius)
        moments = 0.
        for b in self.beams:
            moments += 2*b.energy*b.length*peak/self.time_width
            for m, dm in ((b.emitter,-b.energy),(b.absorber,b.energy)):
                v = dm/(m+dm)
                moments += m+(m+dm)*(1+v*v)/sqrt(1-v*v)
        return 2*self.coupling*potential_bound*moments

    def route_bound(self, x0, x1, y, z):
        """Conservative upper bound on h00 across a fixed spatial line, all times."""
        d = abs(z)-self.aperture[2]
        if d <= 0 or x1 < x0:
            raise ValueError("ordered line must be outside the source z slab")
        out = 0.
        for b in self.beams:
            for m, dm in ((b.emitter, -b.energy), (b.absorber, b.energy)):
                v = dm/(m+dm)
                out += max(m, (m+dm)*(1+v*v)/sqrt(1-v*v))/d
            rmax = dist((0, 0, 0), (max(abs(x0),abs(x1))+b.length/2+self.aperture[0],
                                    abs(y-b.offset)+self.aperture[1], abs(z)+self.aperture[2]))
            out += 4*b.energy*rmax/d**2
        return 2*self.coupling*out


def axial_metric(bar):
    b00, b01, b11 = bar
    return (b00+b11)/2, -b01, (b00+b11)/2


def proper_echo(metric, send, station, mirror, panels, dx):
    """First variation of same-clock ranging with initially resting free endpoints."""
    length = mirror-station
    if not (length > 0 and panels > 0 and dx > 0):
        raise ValueError("positive range, panel count and derivative step required")
    nodes, weights = leggauss(6)

    def integral(f, duration):
        half = duration/(2*panels)
        return half*sum(float(w)*f(half*(2*i+1+z))
                        for i in range(panels) for z, w in zip(nodes, weights))

    def leg(s, start, x0):
        def delay(u):
            h00, h01, h11 = metric(start+u, x0+s*u)
            return .5*(h00+2*s*h01+h11)
        return integral(delay, length)

    def displacement(x, duration):
        def acceleration_integral(u):
            t = send+u
            d1 = metric(t, x+dx)[0]-metric(t, x-dx)[0]
            d2 = metric(t, x+2*dx)[0]-metric(t, x-2*dx)[0]
            return .5*(duration-u)*(8*d1-d2)/(12*dx)-metric(t, x)[1]
        return integral(acceleration_integral, duration)+duration*metric(send, x)[1]

    light = leg(1, send, station)+leg(-1, send+length, mirror)
    station_shift, mirror_shift = displacement(station, 2*length), displacement(mirror, length)
    endpoint = 2*mirror_shift-station_shift
    lapse = -.5*integral(lambda u: metric(send+u, station)[0], 2*length)
    return {"light": light, "endpoint": endpoint, "clock": lapse, "elapsed": 2*length+light+endpoint+lapse,
            "station_dx": station_shift, "mirror_dx": mirror_shift}
