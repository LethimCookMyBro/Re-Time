"""Numerical checks of the radial retarded kernel and the closed energy exchange."""
import argparse
import cmath
import json
from math import cos, exp, inf, log, log1p, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.special import exp1

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"chronos"/"chronos_next_drive"))
from closed_scalar_pump import BUMP, GAUSSIAN, energy, gaussian_density, gaussian_prime, log_integrand, pump_sampled_null, timelike_potential, vacuum_null_rms, wave, weak_time_bounds


def wick(t, r, mu=1., profile=GAUSSIAN, tol=1.e-11):
    """Unit coupling Wick-square response; finite subtraction in log_ret, not in-out."""
    v0 = wave(t,r,profile)**2
    u, v = t-r, t+r
    f, df = profile
    center = (u/2,v/2)
    end = max(r+6,8,v/2+6.5)
    cuts = sorted({0.,r,end,*(max(0,c+d) for c in center for d in (-4.,0.,4.))})
    value = sum(quad(lambda q: log_integrand(t,r,q,mu,v0,profile),a,b,
                     epsabs=tol,epsrel=3.e-10,limit=100)[0]
                for a,b in zip(cuts,cuts[1:]))
    # Past both shifted packet arguments the tail is analytic (Gaussian remainder < exp(-84)).
    tail = ((f(v)**2*log1p(r/end)+f(u)**2*log1p(-r/end))/(2*r*r)
            if r else -f(t)**2/(2*end**2)+2*f(t)*df(t)/end)
    return -(value+tail-v0*exp1(mu*end))/(8*pi*pi)


def null_second(t, h, mu):
    f0 = wick(t,0.,mu)
    a,b,c,d = [wick(t+n*h,abs(n*h),mu) for n in (-2,-1,1,2)]
    return (-a+16*b-30*f0+16*c-d)/(12*h*h)


def log_symbol_error():
    s, k, mu = .3-1.2j,.6,.9
    def f(t):
        return -2*(cmath.exp(-s*t)*cos(k*t)-exp(-mu*t))/t
    direct = quad(lambda t: f(t).real,0,inf,epsabs=1.e-10)[0]+1j*quad(
        lambda t: f(t).imag,0,inf,epsabs=1.e-10)[0]
    return abs(direct-cmath.log((s*s+k*k)/(mu*mu)))


def spectral_work(lorentzian):
    def density(omega):
        spectrum = quad(lambda k: k*k*timelike_potential(omega,k,1.,1.,lorentzian=lorentzian)**2,
                        0,omega,epsabs=8.e-11)[0]
        return spectrum/(64*pi**4)
    e = quad(lambda omega: omega*density(omega),0,32,epsabs=2.e-10)[0]
    return e, quad(density,0,32,epsabs=2.e-10)[0]


def outgoing_derivative(u, radii, weights):
    """Unit coefficient of derivative of r*delta_chi at future null infinity."""
    s = 0.
    for r, w in zip(radii,weights):
        r,w = float(r),float(w)
        ta,tb = u+r,u-r
        diff = wave(ta,r)*wick(ta,r)-wave(tb,r)*wick(tb,r)
        s += w*r*diff
    return -.5*s


def recoil_work(n_u, n_r):
    nodes, weights = leggauss(n_r)
    x = (nodes+1)/2
    radii, weights = x/(1-x), weights/(2*(1-x)**2)
    u, w = leggauss(n_u)
    cuts = (-7.,-3.,-1.,0.,1.,3.,7.)
    work = 0.
    for lo,hi in zip(cuts,cuts[1:]):
        half = (hi-lo)/2
        work -= 8*pi*half*sum(float(wj)*gaussian_prime(float(z))*outgoing_derivative(float(z),radii,weights)
                              for z,wj in zip((lo+hi)/2+half*u,w))
    return {"u_order": n_u, "r_order": n_r, "loss": work,
            "recoil_wave_derivative": [[z,outgoing_derivative(z,radii,weights)] for z in (-2.,-1.,0.,1.,2.)]}


def sampled_null():
    samples = []
    for width in (.0005,.001,.00140,.00145,.002):
        pump = pump_sampled_null(1.,width,4.)
        q = []
        for order,h in ((10,.008),(16,.004)):
            x, w = hermgauss(order)
            q.append(.02*sum(float(wj)*null_second(1+sqrt(2)*width*float(z),h,1.)/6
                              for z,wj in zip(x,w))/sqrt(pi))
        assert abs(q[1]-q[0]) < 1.e-8
        noise = vacuum_null_rms(width)
        samples.append({"width":width,"pump":pump,"field_mu1":q[1],"combined":pump+q[1],
                        "quad_difference":q[1]-q[0],"vacuum_rms_reference":noise,
                        "mean_over_vacuum_rms":(pump+q[1])/noise})
    assert samples[2]["combined"]<0<samples[3]["combined"]
    assert abs(samples[2]["combined"]) > 100*abs(samples[2]["quad_difference"])
    print("Smeared mean changes sign between widths .00140 and .00145; "
          f"at width .001 mean/RMS_vac={samples[1]['mean_over_vacuum_rms']:+.6g}.",flush=True)
    return samples


def temporal_control():
    # Polar-areal linear constraints, not an eternal flat-cap Green solution.
    amplitude, coupling, gravity = 4., .02, 1.e-6
    e,_ = energy(coupling,amplitude,1.)
    base, correction = weak_time_bounds(amplitude,coupling,1.,gravity)
    assert base+correction<.002
    slices=[]
    for t in (0.,1.,3.):
        r=1.
        mass=quad(lambda s: 4*pi*s*s*gaussian_density(t,s,amplitude),0,r)[0]
        tail=quad(lambda s: 4*pi*s*s*gaussian_density(t,s,amplitude),r,inf)[0]
        nu=-gravity*(mass/r+quad(lambda s: 8*pi*s*gaussian_density(t,s,amplitude),r,inf)[0])
        assert abs(mass+tail-e)<1.e-8 and 0. <= -2*nu <= base
        slices.append({"t":t,"r":r,"mass":mass,"admissible_slice_energy":mass+tail,"nu":nu})
    print(f"Global Gaussian g_tt upper bound = {-1+base+correction:.12g} (displayed O(G)+O(Gg) only).")
    return {"G":gravity, "classical_2abs_nu_upper":base, "quantum_abs_conformal_upper":correction,
            "g_tt_upper":-1+base+correction,"slices":slices}


def run():
    c = log_symbol_error()
    assert c < 2.e-9
    compact = [{"event":[t,r],"wick":wick(t,r,profile=BUMP)} for t,r in
               ((-2.,.5),(.25,.4),(2.,0.),(2.,.5),(2.,.7),(3.,.9))]
    assert all(abs(x["wick"]) < 3.e-11 for i,x in enumerate(compact) if i!=1)
    assert abs(compact[1]["wick"]) > 1.e-5
    mu_shift = wick(.42,.36,2.)-wick(.42,.36,1.)+wave(.42,.36)**2*log(2)/(8*pi*pi)
    assert abs(mu_shift)<1.e-11
    nodes = []
    for t in (-1.,1.):
        rows = []
        for h in (.016,.008,.004):
            a,b = (null_second(t,h,mu)/6 for mu in (1.,2.))
            rows.append({"step":h,"Tkk_mu1_over_lambda":a,"Tkk_mu2_over_lambda":b})
        assert a < -.001 and b > .001 and abs(a-rows[-2]["Tkk_mu1_over_lambda"]) < 2.e-7
        nodes.append({"t":t,"r":0.,"pump_Tkk_at_free_node":0.,"samples":rows})
        print(f"Null derivative node t={t:+g}: Tkk/lambda (mu1,mu2)={a:+.12g},{b:+.12g}.",flush=True)
    (a, pa),(b, pb) = spectral_work(False),spectral_work(True)
    assert abs(pb-pi*pi/128)<1.e-10
    expected = energy(1.,1.,1.)[1]
    assert abs(a-expected) < 1.e-10
    assert abs(b-energy(1.,1.,1.,lorentzian=True)[1]) < 1.e-10
    print(f"Pair spectral work/L^(-1) at unit coupling: gaussian={a:.12g}, Lorentzian={b:.12g}.",flush=True)
    rows = []
    for nu,nr in ((6,24),(9,40),(12,64)):
        row = recoil_work(nu,nr)
        rows.append(row)
        print(f"Retarded pump loss {nu}/{nr}: {row['loss']:.12g}; relative defect {(row['loss']-expected)/expected:+.6g}.",flush=True)
    assert abs(rows[-1]["loss"]-expected) < 3.e-5*expected
    assert abs(rows[-1]["loss"]-rows[-2]["loss"]) < 3.e-5*expected
    actual_in, actual_work = energy(.02,4.,1.)
    return {
        "scope":"continuous 3+1 flat QFT and classical radial pump at leading orders, no earlier bit",
        "fourier_log_symbol_error":c, "compact_behind_wave_checks":compact, "mu_shift_residual":mu_shift,
        "local_null_stress_nodes":nodes, "temporal_control":temporal_control(), "gaussian_time_smear":sampled_null(), "spectral_pair_energy_gaussian":a, "spectral_pair_energy_lorentzian":b,
        "analytical_gaussian_pair_energy":expected,
        "pair_probability_coefficients":{"gaussian":pa,"lorentzian":pb},
        "retarded_pump_loss_convergence":rows,
        "weak_coupling_example":{"amplitude":4.,"lambda":.02,"width":1.,
                                 "incoming_pump_energy":actual_in,"produced_energy":actual_work,
                                 "fraction":actual_work/actual_in,"leading_pair_probability":pa*.02**2}
    }


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    args.output.write_bytes((json.dumps(run(),indent=2,allow_nan=False)+"\n").encode())


if __name__=="__main__":
    main()
