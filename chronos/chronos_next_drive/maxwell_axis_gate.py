"""Algebraic checks for the smooth mixed axial Maxwell reduction on Fermi's metric."""
from __future__ import annotations

import math


def coefficients(r,X,a,b):
    if not (r>0 and 0<=X<=1 and min(a,b)>0):
        raise ValueError("evaluate off axis on a regular Fermi metric")
    u=1-X
    D=r*u*u+a*b*X*X
    gtt=b*b*X*X-u*u
    axial=(r*u)**2-(a*X)**2
    twist=-u*X*(a+b*r)
    regular=D-twist
    return D,gtt,axial,twist,-gtt/regular,axial/regular


def core_rayleigh(s0,b,epsilon):
    """Quadratic form sign for the compact parabolic H1 trial on a core disk."""
    if not (s0>0 and b>0 and 0<epsilon<=.6):
        raise ValueError("trial disk must fit inside one flat core cross-section")
    return s0*s0-6*b*b/(epsilon*epsilon)


def negative_trial_radius(s0,b):
    if s0<=0 or b<=0:
        raise ValueError("need a real positive spectral parameter")
    return min(.3,math.sqrt(6)*b/(2*s0))

