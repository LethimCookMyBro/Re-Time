"""Local current-free charged recoil source and conditional compact-clock budget."""
from math import isfinite, log1p, sqrt


def required_luminosity(q,m,a,jerk):
    """Minimum -dm/du for NEC of the exact outgoing dust, and worst cosine."""
    if not all(map(isfinite,(q,m,a,jerk))) or m<=0:
        raise ValueError('finite source parameters with m>0 required')
    c=(q*a)**2
    dipole=3*m*a-2*q*q*jerk
    if abs(dipole)>=18*c:
        z=-1. if dipole>0 else 1.
        return abs(dipole)-6*c,z
    z=-dipole/(18*c)
    return 3*c+dipole*dipole/(36*c),z


def dust(q,m,a,jerk,loss,z):
    """4πr² times the outgoing material density (excluding Maxwell)."""
    return loss+(3*m*a-2*q*q*jerk)*z+3*(q*a)**2*(3*z*z-1)


def lapse_floor(q,m,r,peak):
    """Minimum g^(rr) over the full sphere in the current-free branch."""
    if not all(map(isfinite,(q,m,r,peak))) or min(r,m)<=0 or peak<0:
        raise ValueError('positive radius/mass and nonnegative peak acceleration required')
    return ((r-abs(q))/r)**2-2*(m-abs(q))/r-2*peak*(r+2*q*q/r)


def compact_clock_budget(q,r,m_floor,excursion_radius):
    """Optimistic recoil limit with a fixed timelike cut and a local mass floor."""
    if (not all(map(isfinite,(q,r,m_floor,excursion_radius)))
        or min(m_floor,excursion_radius)<=0 or r<=abs(q)):
        raise ValueError('outer cut and positive mass floor/excursion radius required')
    # Work with excess over |q| to resolve tight near-extremal mass budgets.
    excess_max=(r-abs(q))**2/(2*r)
    reserve=excess_max+(abs(q)-m_floor)
    if reserve<=0:
        raise ValueError('even the lower permitted mass has no timelike cut')
    acc_max=lapse_floor(q,m_floor,r,0)/(2*(r+2*q*q/r))
    gain_factor=max(sqrt(3),3-6*q*q*acc_max/m_floor)
    log_budget=log1p(reserve/m_floor)
    return dict(static_mass_ceiling=abs(q)+excess_max,mass_floor=m_floor,
                peak_acceleration_ceiling=acc_max,log_mass_budget=log_budget,
                minimum_cost_per_rapidity=gain_factor,
                auxiliary_clock_lag_ceiling=excursion_radius*log_budget/(2*gain_factor))
