"""Retarded null stress of a localized kinetic drive, on the fixed FGM cylinder."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from fgm_precursor_gate import rk4


TAU = 2*np.pi
CUT = 1.025
RIGHT = (1., .4, 10)
LEFT = (np.pi, 2.3, 12)


def envelope(q, params, sine=False):
    center, width, k = params
    x = (q-center)/width
    b = np.maximum(1-x*x, 0.)
    y = b**5
    d = -10*x*b**4/width
    dd = (-10*b**4+80*x*x*b**3)/width**2
    t = k*(q-center)
    f, g = (np.sin(t), np.cos(t)) if sine else (np.cos(t), -np.sin(t))
    return y*f, d*f+k*y*g, (dd-k*k*y)*f+2*k*d*g


def cumulative(x, h):
    return np.r_[0., np.cumsum(h*(x[:-1]+x[1:])/2)]


def ramp(x):
    x = np.clip(x,0.,1.)
    return x**3*(10-15*x+6*x*x)


def profile(n=4096, separable=False, flip=False):
    if n<128 or n%2:
        raise ValueError("choose an even grid with at least 128 intervals")
    h = TAU/n
    q = h*np.arange(n)
    f, p, pp = envelope(q, RIGHT)
    F, P, PP = envelope(q, RIGHT, sine=True)
    g, d, _ = envelope(q, LEFT)
    G, D, _ = envelope(q, LEFT, sine=True)
    scale = 0 if separable else (-1 if flip else 1)
    F, P, PP = F*scale, P*scale, PP*scale
    m = np.arange(1, n//2)
    left = TAU*np.fft.ifft([g,G], axis=1)[:,1:n//2]
    z = left*np.sqrt(m/(4*np.pi))
    cov = z.conj()@z.T
    omega = h*np.dot(g,D)
    weights = np.cos(q/4)**2
    kernel = np.fft.rfft(np.r_[0.,1/np.tan(q[1:]/2)],2*n)

    def conv(x):
        return np.fft.irfft(kernel*np.fft.rfft(x,2*n))[:n]

    variance = cov[0,0].real*p*p+cov[1,1].real*P*P+2*cov[0,1].real*p*P
    contact = omega/(4*np.pi)*(pp*F-PP*f)
    # Trapezoid endpoint at coincidence: half of the finite cotangent limit.
    ordered = omega/(4*np.pi)*h*(p*conv(P)-P*conv(p)-p*PP+P*pp)
    stress = np.r_[variance+contact+ordered, 0.]
    q = np.r_[q,TAU]
    affine = cumulative(4*np.r_[weights,0.]*stress,h)
    moments = [cumulative(stress*v,h) for v in (np.ones_like(q),np.cos(q),np.sin(q))]
    moebius = moments[0]-np.cos(q)*moments[1]-np.sin(q)*moments[2]
    decomposition = .5*moebius[-1]+np.trapezoid(.75*np.sin(q/2)*moebius,q)
    gate = 4*np.cos(q/4)**2*ramp((q-.15)/.30)*ramp((CUT+.05-q)/.10)
    coeffs = np.fft.rfft(gate[:-1])/n
    freq = np.arange(len(coeffs))
    vacuum_rms = np.sqrt(np.sum(freq*(freq**2-1)*abs(coeffs)**2)/12)

    # Independent total chiral energy from the first-order pair amplitude.
    right = TAU*np.fft.ifft([f,F],axis=1)[:,1:n//2]
    r = right*m
    energy = np.sum(r.conj()*(cov@r)).real/np.pi
    return q, stress, affine, {
        "n":n, "separable":separable, "flip_second_component":flip,
        "fixed_cut_q":CUT, "fixed_cut_U_over_L":float(np.tan(CUT/4)),
        "fixed_cut_affine_coefficient_times_L":float(np.interp(CUT,q,affine)),
        "min_prefix_affine_coefficient_times_L":float(affine.min()),
        "min_prefix_q":float(q[affine.argmin()]), "pointwise_min_coefficient":float(stress.min()),
        "live_half_affine_coefficient_times_L":float(affine[-1]),
        "free_final_state_full_affine_coefficient_times_L":float(4*energy),
        "total_chiral_energy_coefficient":float(energy),
        "energy_pair_crosscheck_error":float(abs(moments[0][-1]-energy)),
        "commutator_crosscheck_error":float(abs(omega-4*cov[0,1].imag)),
        "min_moebius_prefix_coefficient":float(moebius.min()),
        "moebius_remix_error":float(abs(decomposition-affine[-1])),
        "local_contact_peak":float(max(abs(contact))),
        "smooth_gate_mean_coefficient_times_L":float(np.trapezoid(gate*stress,q)),
        "smooth_gate_vacuum_rms_times_L":float(vacuum_rms),
    }


def canonical_check(modes, steps, epsilon):
    """Finite oscillator truncation, exact kinetic multiplier; independent of point splitting."""
    n = np.r_[np.arange(1,modes+1),-np.arange(1,modes+1)]
    k = abs(n)
    cross = np.sign(n[:,None]*n)
    w = np.sqrt(k[:,None]*k)/2
    diff, pair = n[:,None]-n,n[:,None]+n
    delta, total = k[:,None]-k,k[:,None]+k
    x = TAU*np.arange(512)/512
    lo = (RIGHT[0]-RIGHT[1]+LEFT[0]-LEFT[1]-TAU)/2
    hi = (RIGHT[0]+RIGHT[1]+LEFT[0]+LEFT[1]-TAU)/2
    dt = (hi-lo)/steps

    def rhs(t, y):
        q,v = t-x+TAU,t+x
        h = (envelope(q,RIGHT)[0]*envelope(v,LEFT)[0]+
             envelope(q,RIGHT,True)[0]*envelope(v,LEFT,True)[0])
        a = np.fft.fft(np.expm1(-2*epsilon*h))/len(x)
        b = np.fft.fft(np.expm1(2*epsilon*h))/len(x)
        A = w*(a[diff]+cross*b[diff])*np.exp(1j*delta*t)
        B = -w*(a[pair]+cross*b[pair])*np.exp(1j*total*t)
        U,V = y
        return -1j*np.array([A@U+B@V.conj(), A@V+B@U.conj()])

    eye = np.eye(len(n))
    y = np.array([eye,np.zeros_like(eye)],dtype=complex)
    for j in range(steps):
        y = rk4(rhs,lo+j*dt,y,dt)
    U,V = y
    N = V.conj()@V.T
    M = U@V.T
    q = np.unique(np.r_[np.linspace(0,TAU,4097), CUT])
    p = np.sqrt(k[:modes,None]/(4*np.pi))*np.exp(-1j*k[:modes,None]*q)
    t = 2*np.real(np.sum(p.conj()*(N[:modes,:modes]@p)-p*(M[:modes,:modes]@p),axis=0))
    weighted = 4*np.cos(q/4)**2*t/epsilon**2
    early = q<=CUT
    return {"modes_per_chirality":modes, "steps":steps, "epsilon":epsilon,
            "fixed_cut_affine_divided_by_epsilon_squared_times_L":float(np.trapezoid(weighted[early],q[early])),
            "live_half_affine_divided_by_epsilon_squared_times_L":float(np.trapezoid(weighted,q)),
            "chiral_energy_divided_by_epsilon_squared":float(k[:modes]@N.diagonal()[:modes].real/epsilon**2),
            "CCR_error":float(max(np.max(abs(U@U.conj().T-V@V.conj().T-eye)),np.max(abs(M-M.T))))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    rows = [profile(n)[-1] for n in (512,1024,2048,4096,8192)]
    q,t,i,main = profile(8192)
    output = {"refinement":rows, "separable_control":profile(2048,separable=True)[-1],
              "flip_control":profile(2048,flip=True)[-1],
              "independent_canonical": [canonical_check(m,steps,e) for m,steps,e in
                  ((24,420,.005),(48,700,.005),(48,700,.0025),(56,1000,.0025))],
              "trace_q_stress_affine_coefficient_times_L":np.column_stack([q,t,i])[::32].tolist()}
    args.output.write_text(json.dumps(output,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("FGM stiffness: finite prefix {:.9g}; live half {:+.9g}; final-state full {:+.9g} (coefficients times L)".format(
        main["fixed_cut_affine_coefficient_times_L"],main["live_half_affine_coefficient_times_L"],
        main["free_final_state_full_affine_coefficient_times_L"]))
