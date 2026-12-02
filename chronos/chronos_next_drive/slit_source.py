"""Exact Q_e×S² controls: bank transfer, spectator scalar channel and source test."""
from math import exp, expm1, isfinite


PREP = -2.
STATION = 5/4
CHOICE = 1/32
READ = -1/2
WIDTH = 1/64
EMIT_U, EMIT_V = -9/8, 11/8
RELAY_U, RELAY_V = 1/4, -5/8
RADIUS = 1/64
TIPS = ((-1., -1.),(-1., 1.),(1., -1.),(1., 1.))


def trace_to_prep(t, x, direction, glued=True):
    """Past radial null segments (direction is future dx/dt), and prep footpoint."""
    if direction not in (-1, 1) or not all(map(isfinite,(t,x))) or t < PREP:
        raise ValueError("finite endpoint above prep and radial direction ±1 required")
    if glued and t in (-1., 1.) and abs(x)<=1.:
        raise ValueError("start on a specified open bank, not on its identification")
    segments = []
    if glued:
        for cut in (1.,-1.):
            if cut >= t:
                continue
            hit = x+direction*(cut-t)
            if abs(hit)==1.:
                raise ValueError("null ray terminates at an excised tip")
            if abs(hit)<1.:
                segments.append(((t,x),(cut,hit)))
                t,x = -cut,hit
                break
        # After the translation, monotone x makes a second crossing impossible:
        # 2 units of t between cuts, with the slit open and of width 2.
    end = (PREP,x+direction*(PREP-t))
    segments.append(((t,x),end))
    return tuple(segments),end[1]


def echo(relay_after_bank=1/32, glued=True):
    """Two radial null legs with a local reflection off the identification."""
    if not 0<relay_after_bank<.25:
        raise ValueError("mirror offset is outside the benchmark collar")
    when = 1/8
    x_bank = STATION-(1-when)
    delta = relay_after_bank
    exit_time = -1. if glued else 1.
    mirror = (exit_time+delta, x_bank-delta)
    reception = (mirror[0]+STATION-mirror[1], STATION)
    return ((when,STATION),(1.,x_bank),(exit_time,x_bank),mirror,reception)


def cap(t, x):
    """Conformal multiplier f and Gauss curvature K of f^-2 (-dt²+dx²)."""
    for a,b in TIPS:
        u,v = t-a,x-b
        s = 64*(u*u+v*v)
        if s == 0.:
            raise ValueError("the four zero points are excised")
        if s < 1.:
            z = 1/(1-s)
            p = exp(1-z)
            f = -expm1(-s*z)
            eta1 = p*z*z
            eta2 = eta1*z*(2-z)
            K = 4*64**2*(v*v-u*u)*(f*eta2-eta1*eta1)
            return f,K
    return 1.,0.


def _bump(z, centre, width):
    y = (z-centre)/width
    if abs(y)>=1:
        return 0.,0.
    d=1-y*y
    p=exp(1-1/d)
    return p,-2*y*p/(width*d*d)


def _step(z, centre):
    y=(z-centre)/WIDTH
    if abs(y)>=1:
        return float(y>0),0.
    p,q=exp(-1/(1+y)),exp(-1/(1-y))
    a=p/(p+q)
    return a,p*q/(p+q)**2*((1+y)**-2+(1-y)**-2)/WIDTH


def trial(t, x, bit, relay=True):
    """(fields, local external current, symmetric mass coefficients, exact wave box)."""
    if bit not in (0,1):
        raise ValueError("choose a binary actuator")
    if t in (-1.,1.) and abs(x)<=1.:
        raise ValueError("take limits at glued banks")
    u,v=t-x,t+x
    a,ja,b,jb,m11,m12=0.,0.,0.,0.,0.,0.
    if t<1.:
        inc,inc_v=_bump(v,EMIT_V,2*WIDTH)
        gate,gate_u=_step(u,EMIT_U)
        a=inc*gate
        ja=-4*inc_v*gate_u
    if t>-1.:
        a+=_bump(v+2,EMIT_V,2*WIDTH)[0]
        if relay:
            b=_bump(u+2,RELAY_U,WIDTH)[0]
            if t<1.:
                emitted,emitted_u=_bump(u,RELAY_U,WIDTH)
                gate,gate_v=_step(v,RELAY_V)
                b+=emitted*gate
                jb=-4*emitted_u*gate_v
                if jb:
                    # Here f=1 and incident A is uniformly positive (v width is half its support).
                    m12=jb/a
                    m11=-m12*b/a
    return (bit*a,bit*b),(bit*ja,0.),(m11,m12,0.),(bit*ja,bit*jb)


def electric_branch(K, kinetic=0.):
    """For comparison, square-root NLED E, displacement and pressures (8πG=μ=1)."""
    energy=RADIUS**-2
    E=energy-K
    if not (isfinite(E) and E>0 and isfinite(kinetic) and kinetic>=0):
        raise ValueError("the electric comparison requires E>0 and finite kinetic>=0")
    D=1+kinetic*E
    L=E-energy+kinetic*E*E/2
    return E,D,E*D-L,L
