"""Autonomous positive-energy phase transfer on the exact classical FGM exterior."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fgm_axial_retarded import SEED


MU, MASS, AMP = .8, .3, .003
CENTER_R, REF_Z, CODE_Z, SENSOR_Z = 10., -4.8, -1.6, 1.6
END = 12.


def solve(h=.1, gamma=18., pad=0., amplitude=AMP, born=False, reference=True):
    if h not in (.2, .1, .05, .025) or pad not in (0., .8) or not (0<=gamma<=18 and 0<=amplitude<=AMP):
        raise ValueError("unsupported grid, padding or source parameters")

    def grid(lo, hi):
        return np.linspace(lo, hi, round((hi-lo)/h)+1)

    r, z = grid(3.2-pad, 17.6+pad), grid(-11.2-pad, 11.2+pad)
    rr, zz = r[:, None], z[None, :]
    f, n = SEED.field(rr, zz)
    W = rr*n**2
    w = W*f
    ar, az = (rr[1:]+rr[:-1])/2, rr
    inv = 1/W
    inv[[0,-1]] = inv[:,[0,-1]] = 0.
    T = 2*math.pi*h*h
    steps = math.ceil(END/(.32*h*float(n.min())))
    dt = END/steps

    def packet(center):
        x = (zz-center)/.95
        p = np.maximum(0., 1-((rr-CENTER_R)/1.6)**2-x*x)
        return amplitude*p**4, -8*amplitude*x*p**3/.95

    ref, ref_z = packet(REF_Z)
    code, _ = packet(CODE_Z)
    if not reference:
        ref, ref_z = 0*ref, 0*ref_z
    assert not np.any((ref != 0)&(code != 0))
    u = np.array([[ref, code], [0*ref, 0*code] if born else [ref, -code]])
    v = np.zeros_like(u)
    v[0,0] = -ref_z/n
    if not born:
        v[1,0] = v[0,0]

    def acceleration(y):
        out = np.zeros_like(y)
        edge = ar*np.diff(y, axis=-2)/h**2
        out[..., :-1, :] += edge
        out[..., 1:, :] -= edge
        edge = az*np.diff(y, axis=-1)/h**2
        out[..., :, :-1] += edge
        out[..., :, 1:] -= edge
        phi, chi = y[:,0], y[:,1]
        out[:,0] -= w*MASS**2*phi
        if born:
            out[:,1] -= w*MU**2*chi
            out[1,0] -= w*2*MU**2*phi[0]*chi[0]
            out[1,1] -= w*MU**2*phi[0]**2
        else:
            q = chi+gamma*phi**2
            out[:,0] -= w*2*MU**2*gamma*phi*q
            out[:,1] -= w*MU**2*q
        return out*inv

    def energy(y, vel):
        kinetic = np.sum(W*vel**2, axis=(-2,-1))
        edges = (np.sum(ar*(np.diff(y,axis=-2)/h)**2, axis=(-2,-1))+
                 np.sum(az*(np.diff(y,axis=-1)/h)**2, axis=(-2,-1)))
        terms = np.stack((MASS**2*y[:,0]**2, MU**2*(y[:,1]+gamma*y[:,0]**2)**2),axis=1)
        return T/2*(kinetic+edges+np.sum(w*terms,axis=(-2,-1)))

    def power(y,vel):
        return -T*np.sum(w*2*MU**2*gamma*y[:,0]*(y[:,1]+gamma*y[:,0]**2)*vel[:,0],axis=(-2,-1))

    i = round((CENTER_R-r[0])/h)
    j = round((SENSOR_Z-z[0])/h)
    assert math.isclose(r[i], CENTER_R) and math.isclose(z[j], SENSOR_Z)
    def distance(packet):
        data = np.argwhere(packet != 0)
        return int(np.min(abs(data-[i,j]).sum(axis=1))) if data.size else steps+1

    prefront_until = (max(distance(ref), distance(code))-1)*dt
    prefront = 0.
    a = acceleration(u)
    records = []
    if not born:
        initial = energy(u,v)
        scale = max(float(initial.sum(axis=1).max()),1e-30)
        drift = np.zeros(2)
        ph_error = np.zeros(2)
        work = np.zeros(2)
        old_power = power(u,v)
        phase_residual = 0.
        max_phase_work = 0.
        min_mass2 = math.inf
    for k in range(steps+1):
        t = k*dt
        at = u[:,:,i,j]
        d_r = (u[:,:,i+1,j]-u[:,:,i-1,j])/(2*h)
        d_z = (u[:,:,i,j+1]-u[:,:,i,j-1])/(2*h)
        d_t = v[:,:,i,j]
        # Static observer energy includes both fields, gradients, and the interaction.
        D = f[i,j]*n[i,j]**2
        if born:
            # Derivative of rho_plus at gamma=0, including V_mix at fixed fields.
            p, c = at[0]
            p1, c1 = at[1]
            rho = (d_t[0]@d_t[1]/f[i,j]+(d_r[0]@d_r[1]+d_z[0]@d_z[1])/D+
                   MASS**2*p*p1+MU**2*c*(c1+p*p))
            row = (t, 2*p1, 2*rho)
        else:
            rho = ((np.sum(d_t**2,axis=1)/f[i,j]+np.sum(d_r**2+d_z**2,axis=1)/D+
                    MASS**2*at[:,0]**2+MU**2*(at[:,1]+gamma*at[:,0]**2)**2)/2)
            row = (t, at[0,0]-at[1,0], rho[0]-rho[1])
            if t < prefront_until:
                prefront = max(prefront,abs(row[1]),abs(row[2]))
            if k:
                pr = power(u,v)
                work += .5*dt*(old_power+pr)
                old_power = pr
            if k%8==0 or k==steps:
                e = energy(u,v)
                drift = np.maximum(drift,abs(e.sum(axis=1)-initial.sum(axis=1))/scale)
                ph_error = np.maximum(ph_error, abs(e[:,0]-initial[:,0]-work)/scale)
                phase_residual = max(phase_residual,abs(e[0,0]-e[1,0]-work[0]+work[1]))
                max_phase_work = max(max_phase_work,abs(work[0]-work[1]))
                min_mass2 = min(min_mass2,float(np.min(MASS**2+2*MU**2*gamma*(u[:,1]+3*gamma*u[:,0]**2))))
        records.append(row)
        if k==steps:
            break
        u = u+dt*v+.5*dt*dt*a
        a_n = acceleration(u)
        v = v+.5*dt*(a+a_n)
        a = a_n

    ts, sig, st = np.asarray(records).T
    probe_t = np.arange(0, END+.01, .25)
    samples = np.column_stack((probe_t, np.interp(probe_t,ts,sig), np.interp(probe_t,ts,st)))
    gate = np.where(ts>=8., np.sin(np.pi*(ts-8.)/4)**4, 0.)
    stats = {"h":h, "pad":pad, "gamma":gamma, "amplitude":amplitude, "born_derivative":born,
             "reference":reference, "dt":dt, "cut_sensor":[CENTER_R,SENSOR_Z],
             "cut_sensor_prefront_stencil_limit_t":prefront_until,
             "peak_phi_contrast":float(np.max(abs(sig))),
             "peak_static_energy_density_contrast":float(np.max(abs(st))),
             "weighted_static_density_proper_time_contrast":float(math.sqrt(f[i,j])*np.trapezoid(gate*st,ts)),
             "sensor_trace_t_delta_phi_delta_rho":samples.tolist()}
    if not born:
        stats.update(initial_total_energies=initial.sum(axis=1).tolist(),
                     initial_sector_energies=initial.tolist(),
                     total_energy_relative_drift=drift.tolist(),
                     phi_work=work.tolist(), phi_work_relative_residual=ph_error.tolist(),
                     max_phi_phase_work_difference=float(max_phase_work),
                     max_phi_phase_work_residual=float(phase_residual),
                     minimum_sampled_local_phi_mass_squared=min_mass2,
                     max_prefront_detector_contrast=float(prefront))
    return stats


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    rows = [solve(h) for h in (.2,.1,.05,.025)]
    rows += [solve(.1,pad=.8), solve(.1,gamma=1.), solve(.1,born=True,gamma=0.),
             solve(.1,gamma=0.), solve(.1,reference=False), solve(.1,amplitude=AMP/2)]
    args.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    fine=rows[3]
    print("FGM two-field source: peak phase contrast {:.9g}; gated density contrast {:+.9g}; energy drift {:.3g}".format(
        fine["peak_phi_contrast"],fine["weighted_static_density_proper_time_contrast"],max(fine["total_energy_relative_drift"])))
