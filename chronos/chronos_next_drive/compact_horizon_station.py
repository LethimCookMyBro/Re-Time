"""Same-station geometric readout on the one-sided, periodic Brill extension."""
from math import hypot, isfinite, log, log1p, pi, sqrt


def horizons(mass, nut, charge):
    """Restrict to nonnegative mass and a nondegenerate compact Taub region."""
    if not (all(map(isfinite, (mass, nut, charge))) and mass >= 0 and nut > 0):
        raise ValueError("finite mass>=0 and nut>0 required")
    a, q = hypot(mass, nut), abs(charge)
    gap = (a - q)*(a + q)
    if not (isfinite(gap) and gap > 0):
        raise ValueError("two distinct Brill horizons required")
    d = sqrt(gap)
    return mass - d, mass + d


def _optics(station, mirror, mass, nut, lower, outer):
    a, b = station-outer, station-lower
    d = mirror-station
    plus, minus = log1p(d/a), log1p(d/b)
    delta = (outer-lower)/2
    # Combine the two large tortoise residues before near-degenerate subtraction.
    skew = log1p(d*(2*delta)/(a*(b+d)))/(2*delta)
    delay = 2*(d+mass*(plus+minus)+(mass**2+nut**2+delta**2)*skew)
    return delay, a*b/(station**2+nut**2)


def radial_echo(mass, nut, charge, station, mirror):
    """Return lift delay, station lapse and one-winding proper-time offset (G=c=1)."""
    lower, outer = horizons(mass, nut, charge)
    if not (isfinite(station) and isfinite(mirror) and outer < station < mirror):
        raise ValueError("both distinct radii must belong to the r>r_+ stationary side")
    delay, lapse2 = _optics(station, mirror, mass, nut, lower, outer)
    period = 8*pi*nut
    return delay, sqrt(lapse2), sqrt(lapse2)*(delay-period)


def one_wrap_limit(mass, nut, charge, station):
    """Unique mirror radius with radial delay 8πn; not the onset of CTCs."""
    lower, outer = horizons(mass, nut, charge)
    if not (isfinite(station) and station > outer):
        raise ValueError("station must be strictly outside the outer horizon")
    period = 8*pi*nut
    lo, hi = station, station+period/2  # f<1 on the tested branch.
    for _ in range(60):
        mid = (lo+hi)/2
        if mid in (lo, hi):
            break
        if _optics(station, mid, mass, nut, lower, outer)[0] < period:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def log_fluid_null(enth, rapidity, frequency=1.):
    """ln(Tkk) for a positive-enthalpy core; no false zero from high-boost underflow."""
    if not (all(map(isfinite, (enth, rapidity, frequency))) and enth > 0 and frequency > 0):
        raise ValueError("positive finite enthalpy and local k frequency required")
    return log(enth)+2*log(frequency)-2*rapidity
