"""Causal neutral return on the leading, fixed MMP magnetic itineraries."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mmp_static_gate import line_lengths, stationary_root


def moment(q, pol):
    """Exact diagonal LLL projection via Beta moments in t=(1+cos theta)/2."""
    m = np.arange(q)-(q-1)/2
    coeff = pol(Polynomial([-1.,2.])).coef
    a = m+(q+1)/2
    v, out = np.ones(q),np.full(q,coeff[0])
    for n,c in enumerate(coeff[1:]):
        v = v*(a+n)/(q+1+n)
        out += c*v
    return out


def addresses(q,p=7):
    if q < 2*p+5 or p<1:
        raise ValueError("angular profile exceeds LLL angular rank")
    a = np.arange(1.,q+1)
    b = q+1-a
    mask = np.ones(q)
    for k in range(p):
        mask *= 4*(a+k)*(b+k)/((q+1+2*k)*(q+2+2*k))
    h = q+1+2*p
    t2 = (a+p)*(b+p)/(h*(h+1))
    t22 = t2*(a+p+1)*(b+p+1)/((h+2)*(h+3))
    j = 2*p+3
    raw = mask[:,None]*np.array([1-4*t2-1/j,1-8*t2+16*t22-3/(j*(j+2))]).T
    if np.max(abs(raw.mean(axis=0))) > 1.e-12:
        raise ArithmeticError("nonzero monopole in source")
    raw -= raw.mean(axis=0)
    return np.linalg.qr(raw,mode="reduced")[0]


def photon(q,g,l):
    """Isolated, real axisymmetric Proca multipole at the constant-radius throat."""
    if not (q>l>=0 and g>0):
        raise ValueError("need a nonzero projected multipole and positive g")
    b = math.prod((q-k)/(q+k) for k in range(1,l+1))
    m2 = l*(l+1)
    k2 = g*g*q*b/(4*math.pi**2)
    return m2/(m2+k2),math.sqrt(m2+k2)


def scales(q,g,nu_min,hi,lmax=18):
    """Stationarity of the leading massless Eq. (5.47), with lengths in r_e."""
    if not (q>10 and g>0 and 0<nu_min<1 and hi>0):
        raise ValueError("outside the reduced scan domain")
    ell0 = 16*math.pi*q/g**2
    d = ell0**(5/6)
    x,w = leggauss(192)
    f = line_lengths(x+1,48)
    y, residual = stationary_root(f,w,math.pi*ell0/d)
    ell = d*y/math.pi
    binding_d = -math.pi*q/6*(3*math.pi*ell0/(8*d*y*y)+1/(4*y)-np.dot(w/2,1/(y+f)))
    if not binding_d>0:
        raise ArithmeticError("not a bound stationary branch")
    residue2,gap2 = photon(q,g,2)
    gaps = [photon(q,g,l)[1] for l in range(2,lmax+1,2)]
    outside_gap_d = math.sqrt(q)/(1+1/nu_min)**1.5
    throat_gap_d = d*math.sqrt(q+1)/ell
    return dict(q=q,g=g,ell_r_e=ell,d_r_e=d,through_d=math.pi*ell/d,stationary_residual=residual,
                orbit_per_ell=2*ell/d**1.5,schwarzian_ratio=ell*g*g/(math.pi*q*q),
                magnetic_gap_ratio=hi/min(outside_gap_d,throat_gap_d),
                photon_gap_ratio=hi*ell/(d*min(gaps)),quadrupole_pole_residue=residue2,
                residue_ceiling_for_point2_gap=6*(.2*d/(hi*ell))**2,
                binding_d=binding_d,energy_fraction_32quanta=32*hi/binding_d)


def kernels(delay,ports,dt):
    """Causal linear-split histogram; no Fourier wrap or circular time convolution."""
    z = delay/dt
    idx = z.astype(int)
    size = int(idx.max())+2
    k = np.empty((ports.shape[1],size))
    for i,a in enumerate(ports.T):
        k[i]=np.bincount(idx,a*(1-z+idx),minlength=size)+np.bincount(idx+1,a*(z-idx),minlength=size)
    return k


def encoded(h,pulse):
    return np.array([np.convolve(h[1],pulse),-np.convolve(h[0],pulse)])


def arrive(k,u):
    return sum(np.convolve(v,x) for v,x in zip(k,u))


def pulse_power(v,dt):
    return float(sum(np.sum(np.diff(a)**2)/dt for a in np.atleast_2d(v)))


def run(q=2**19,g=.3,dt=.04,nu_min=.2,taper=7):
    hi,carrier = .95,.65
    phys = scales(q,g,nu_min,hi,lmax=2*taper+4)
    c = addresses(q,taper)
    # Semiclassical equal-flux cell centers; omitted far-pole lanes carry bounded input norm.
    nu = (2*np.arange(q)+1)/q
    keep = nu>=nu_min
    ck = c[keep]
    max_discard = float(np.linalg.eigvalsh(c[~keep].T@c[~keep])[-1])
    b = np.concatenate([line_lengths(x,40) for x in np.array_split(nu[keep],64)])
    h = kernels(b,ck/math.sqrt(q),dt)
    k = np.array([kernels(b,ck[:,i,None]*ck,dt) for i in range(2)])
    t = np.arange(round(64/dt)+1)*dt
    f = np.sin(math.pi*t/t[-1])**4*np.cos(carrier*t)
    f[[0,-1]]=0.
    u = encoded(h,f)
    fixed = np.array([f,np.zeros_like(f)])
    energy = pulse_power(u,dt)
    common0 = arrive(h,fixed)
    common1 = arrive(h,u)
    pulled = np.array([arrive(item,u) for item in k])
    drift = []
    for eps in (.005,.01,.02):
        ts = np.arange(math.ceil((u.shape[1]-1)*(1+eps))+1)*dt
        warped = np.array([np.interp(ts/(1+eps),dt*np.arange(len(x)),x,left=0.,right=0.) for x in u])
        # Profile-clock stretch, not a solved moving-mouth model.
        drift.append(pulse_power(arrive(h,warped),dt)/pulse_power(warped,dt))
    wave = np.fft.rfft(u,n=8192)
    freq = 2*math.pi*np.fft.rfftfreq(8192,dt)
    spec = np.sum(abs(wave)**2,axis=0)*freq**2
    base = np.fft.rfft(f,n=8192)
    phase = np.exp(1j*carrier*b)
    hc = phase@ck/math.sqrt(q)
    sc = np.exp(1j*carrier*dt*np.arange(h.shape[1]))@h.T
    lead = phys["through_d"]
    return dict(physical=phys,q=q,dt_d=dt,taper=taper,nu_min=nu_min,admitted=int(np.sum(keep)),
       discard_power_bound=max_discard,trace_error=float(max(abs(c.sum(axis=0)))),
       dipole_range_d=[float(b.min()),float(b.max())],
       fixed_common_power=pulse_power(common0,dt)/pulse_power(fixed,dt),
       encoded_common_power=pulse_power(common1,dt)/energy,
       encoded_recovered_power=pulse_power(pulled,dt)/energy,
       encoded_launch_power=energy/pulse_power(f,dt),
       encoded_offband_power=float(sum(spec[freq>hi])/sum(spec)),
       input_offband_power=float(sum(abs(base[freq>hi]*freq[freq>hi])**2)/sum(abs(base*freq)**2)),
       drift_common_power=drift,
       local_return_earliest_d=lead+int(b.min()/dt)*dt,
       b_leading_open_d=lead,
       same_clock_return_peak_d=lead+int(np.argmax(np.linalg.norm(pulled,axis=0)))*dt,
       no_prefront=bool(np.all(pulled[:,:2*int(b.min()/dt)]==0)),
       link_open_return_power=pulse_power(arrive(np.zeros_like(h),u),dt)/energy,
       rn_opposite_port_power=pulse_power(np.zeros_like(u),dt)/energy,
       histogram_carrier_error=float(np.max(abs(hc-sc))))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    results=run()
    results["refined"]=run(dt=.02)
    results["tapers"]=[run(taper=p) for p in (3,11)]
    results["gap_scan"]=[scales(2**k,.3,.2,.95) for k in (19,23,27)]
    print(json.dumps(results,indent=2,allow_nan=False),flush=True)
    a.output.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n",encoding="utf-8")
