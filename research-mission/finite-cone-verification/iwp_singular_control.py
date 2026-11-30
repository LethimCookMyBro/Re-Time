"""Earlier station return in the singular Bonnor–Ward electrovac control.

Use G=c=1, signature (+---), phi modulo 2*pi, and K=partial_t future.
The metric is f(dt+omega*dphi)^2-f^-1(drho^2+rho^2*dphi^2+dz^2).
Use L, M, and f from Eqs. (3)–(4), and omega=-rho^2*Omega from
Eq. (5) of Rosa–Letelier, https://arxiv.org/pdf/gr-qc/0703148.
The unequal parameters are the first example of their later comment,
https://arxiv.org/pdf/0804.0357: m1*mu2+m2*mu1=0 gives alpha=0 and
removes the torsion line, not the two point Perjeon singularities at
rho=0, z=+/-a. Neither point lies on the carrier path.

This is an eternal exact exterior with prescribed accelerated test
carriers, not a regular material source, a formation or backreaction
calculation, a signal-front result, or an independently selectable bit.
The script writes only to stdout and uses no third-party packages.
"""

from math import hypot, log, pi, sqrt


A, Z = 5.0, -0.1
M1, M2, MU1, MU2 = 0.1, 0.001, 1800.0, -18.0
RING, STATION, ETA, TURNS = 12.0, 100.0, 1.01, 10


def inverse_f(rho):
    r1, r2 = hypot(rho, Z - A), hypot(rho, Z + A)
    return (1 + M1 / r1 + M2 / r2) ** 2 + (MU1 * (Z - A) / r1**3 + MU2 * (Z + A) / r2**3) ** 2


def orbit_metric(rho):
    r1, r2 = hypot(rho, Z - A), hypot(rho, Z + A)
    d = rho**2 + Z**2 - A**2
    omega = -rho**2 * (
        MU1 / r1**3 * (2 + M1 / r1)
        + M1 * MU2 / rho**2 * (r1 / (2 * A**2 * r2) + (Z + A) * d / (A * r1 * r2**3))
        + MU2 / r2**3 * (2 + M2 / r2)
        + M2 * MU1 / rho**2 * (r2 / (2 * A**2 * r1) - (Z - A) * d / (A * r2 * r1**3))
    )
    f = 1 / inverse_f(rho)
    return f, omega, f * omega**2 - rho**2 / f


def radial_time(panels):
    assert panels > 0 and panels % 2 == 0
    step = (STATION - RING) / panels
    weighted = sum((4 if i % 2 else 2) * inverse_f(RING + i * step) for i in range(1, panels))
    return 2 * ETA * step / 3 * (inverse_f(RING) + weighted + inverse_f(STATION))


def integrated_bound(mass, moment):
    # Twice the integral of ETA*((1+mass/rho)^2+moment^2/rho^6).
    return 2 * ETA * (
        STATION - RING + 2 * mass * log(STATION / RING)
        + mass**2 * (1 / RING - 1 / STATION)
        + moment**2 / 5 * (RING**-5 - STATION**-5)
    )


def main():
    assert abs(M1 * MU2 + M2 * MU1) < 1e-12
    f, omega, ring_phi = orbit_metric(RING)
    fs, _, station_phi = orbit_metric(STATION)
    assert abs(ring_phi - 254.03612) < 5e-6 and station_phi < 0 < fs
    assert ETA > 1  # Radial g(v,v)=(ETA^2-1)/f>0 and g(v,K)=ETA>0.
    delta = (abs(omega) - RING / f) / 2
    future_product = f * (abs(omega) - delta)
    ring_norm = future_product**2 / f - RING**2 / f
    assert delta > 0 and future_product > 0 and ring_norm > 0
    # omega<0 fixes dphi/ds=-1; both radial legs hold phi fixed.
    assert omega < 0
    dt_turn = -2 * pi * delta
    radial = radial_time(16384)
    assert abs(radial - radial_time(8192)) < 1e-9

    # rho <= r_i <= scale*rho uniformly; dipole terms have the same sign.
    assert MU1 * (Z - A) * MU2 * (Z + A) > 0
    scale = hypot(1, max(abs(Z - A), abs(Z + A)) / RING)
    mass, moment = M1 + M2, abs(MU1 * (Z - A)) + abs(MU2 * (Z + A))
    lower = integrated_bound(mass / scale, moment / scale**3)
    upper = integrated_bound(mass, moment)
    tau_lower, tau, tau_upper = (sqrt(fs) * (t + TURNS * dt_turn) for t in (lower, radial, upper))
    assert lower <= radial <= upper and tau_upper < 0
    print(f"ring_f={f:.15g} omega={omega:.15g} g_phi_phi={ring_phi:.12f}")
    print(f"station_f={fs:.15g} g_phi_phi={station_phi:.12f}")
    print(f"ring_g_vv={ring_norm:.12f} g_vK={future_product:.12f} dt_each_turn={dt_turn:.12f}")
    print(f"turns={TURNS} radial_dt={radial:.12f} analytic_radial_dt=[{lower:.12f}, {upper:.12f}]")
    print(f"same_station_delta_tau={tau:.12f} analytic_delta_tau=[{tau_lower:.12f}, {tau_upper:.12f}]")


if __name__ == "__main__":
    main()
