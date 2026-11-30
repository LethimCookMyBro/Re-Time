"""Fixed-background two-delta CFT force spectrum, not wall stability.

Use the archived lambda*|Q|=5 static optical separation to evaluate the flat
two-defect stress-jump force of a massless scalar in its static vacuum.
The selected band [Omega/2, 2*Omega] is an integration window, not a
physical filter or a model for the rest of the spectrum. Normal-lapse
variation of the defect action, contact/anomaly terms, gravity, material
supports, and recoil are omitted. The Israel rest energy is a comparator,
not the low-frequency radial inertia or an impedance/passivity test.
Natural units are used (hbar=c=1). The one-wall control is the band
moment of Jaekel-Reynaud: https://arxiv.org/abs/quant-ph/0101080.
"""

import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss


def left_wall(k, separation):
    """Mode values and average normal derivatives for both incident channels.

    Work in Omega=1 units, so the derivative jump is lambda*phi=2*phi.
    Incoming waves are referenced to the respective wall positions.
    """
    r = -1 / (1 - 1j * k)
    t = 1 + r
    if math.isinf(separation):
        reflection, transmission = r, t
    else:
        phase = np.exp(1j * k * separation)
        denominator = 1 - (r * phase)**2
        reflection = r + t*t*r*phase**2 / denominator
        transmission = t*t*phase / denominator
    values = np.stack((1 + reflection, transmission), axis=-1)
    derivative = np.stack((1j*k*(1 - reflection) + values[..., 0],
                           (1 - 1j*k)*transmission), axis=-1)
    unitarity_error = np.max(np.abs(abs(reflection)**2 + abs(transmission)**2 - 1))
    return values, derivative, unitarity_error


def resonance_breaks(separation):
    points = [0., .5, 2.]
    if not math.isinf(separation):
        count = int((2*separation + math.atan(2)) / math.pi)
        for n in range(1, count + 1):
            k = n * math.pi / (separation + 1)
            for _ in range(5):
                k -= (k*separation + math.atan(k) - n*math.pi) / (separation + 1/(1 + k*k))
            assert abs(k*separation + math.atan(k) - n*math.pi) < 1e-12
            width = k*k / (2*(separation + 1/(1 + k*k)))
            points.extend(k + np.array([-8, -2, 0, 2, 8])*width)
    return np.unique(np.clip(points, 0, 2))


def moment(separation, nodes):
    """Return mu_B/Omega for one-sided, even, odd outward displacements."""
    inner = resonance_breaks(separation)
    outer = np.unique(np.clip(np.r_[inner, .5 - inner, 2 - inner], 0, 2))
    t, w = leggauss(nodes)
    dx = np.diff(outer)[:, None] / 2
    xs = (outer[:-1, None] + dx*(1 + t)).ravel()
    wx = (dx*w).ravel()
    area = np.zeros(3)
    error = 0.
    for i in range(0, len(xs), 16):
        k = xs[i:i+16, None, None]
        lo = np.maximum(inner[:-1][None, :, None], .5 - k)
        hi = np.minimum(inner[1:][None, :, None], 2 - k)
        dy = np.maximum(0., (hi - lo)/2)
        kp = np.where(dy == 0, 1., lo + dy*(1 + t))
        f, df, err = left_wall(k, separation)
        g, dg, errp = left_wall(kp, separation)
        error = max(error, err, errp)
        # Vacuum pair matrix element of the symmetrized delta stress jump.
        pair = f[..., None]*dg[..., None, :] + df[..., None]*g[..., None, :]
        reflected = pair[..., ::-1, ::-1]
        weights = wx[i:i+16, None, None]*dy*w/(k*kp*(k + kp)**3)
        for j, channel in enumerate((pair, (pair + reflected)/math.sqrt(2),
                                     (pair - reflected)/math.sqrt(2))):
            area[j] += np.sum(weights*np.sum(abs(channel)**2, axis=(-1, -2)))
    # Two vacuum Wick contractions, continuum mode normalization, and the
    # 2/pi in the positive-frequency inverse-cubic dispersion moment.
    area /= 4*math.pi**2
    assert abs(area[0] - np.mean(area[1:])) < 1e-13
    assert error < 1e-10
    return area, error


def main():
    archive = Path(__file__).resolve().parents[2] / "chronos/chronos_next_drive/transparent_cavity_results.json"
    data = json.loads(archive.read_text(encoding="utf-8"))
    row = next(row for row in data["continuation"] if row["lambda_times_Q"] == 5)
    assert row["status"] == "STATIC_MATCH"
    omega_q = row["lambda_times_Q"]/2
    separation = row["wall_optical_time"]*omega_q
    g_n_omega_per_q = 12*math.pi*data["g_over_Q2"]*omega_q

    def fraction(x):
        return 2/math.pi*((1 - 1/x**2)*math.atan(x) + (1 - math.log1p(x*x))/x)

    exact = (fraction(2) - fraction(.5))/(2*math.pi)
    isolated, _ = moment(float("inf"), 64)
    assert abs(isolated[0] - exact) < 1e-9
    print("FIXED_BACKGROUND_FIELD_ONLY; band=[Omega/2,2*Omega]; channel=left,even,odd")
    print(f"D*Omega={separation:.12f}; isolated={isolated[0]:.12f}; exact={exact:.12f}")
    previous = None
    for nodes in (8, 12, 20):
        band, error = moment(separation, nodes)
        ratio = band*g_n_omega_per_q/row["G_surface_rest_energy"]
        print(f"nodes={nodes} unitarity_error={error:.2e} "
              f"mu_B/Omega={','.join(f'{v:.9f}' for v in band)} "
              f"ratio_to_static_rest_energy={','.join(f'{v:.6f}' for v in ratio)}",
              flush=True)
        if nodes == 20:
            assert np.max(abs(band - previous)) < 2e-5
        previous = band


if __name__ == "__main__":
    main()
