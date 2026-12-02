"""Reproduce the finite-aperture exterior, same-clock echo and numerical error controls."""
import argparse
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"chronos"/"chronos_next_drive"))
from finite_aperture_source import Beam, RetardedAperture, axial_metric, proper_echo

BEAMS = (Beam(1, 0., .55, 2.4, .22, 1., 1.25), Beam(-1, .30, -.55, 2.4, .22, 1., 1.25))
WIDTH = (.12,.21,.17)
SIGMA, G = .22, 2.e-4
SEND, S, M, Y, Z = -3.2, -.8, 2.5, .05, .95
STATION = (S, Y, Z)
FLAT = 2*(M-S)


def make(order, time_order, coupling=G, beams=BEAMS):
    return RetardedAperture(beams, WIDTH, SIGMA, coupling, order, time_order)


def echo(model, panels, dx, active):
    return proper_echo(lambda t,x: axial_metric(model.trace_reversed(t,(x,Y,Z),active)),
                       SEND,S,M,panels,dx)


def equations(model, event, step):
    event = np.asarray(event)
    def f(z):
        return model.trace_reversed(z[0], z[1:])
    f0 = f(event)
    first, second = [], []
    for e in np.eye(4)*step:
        a,b,c,d = [f(event+i*e) for i in (-2,-1,1,2)]
        first.append((a-8*b+8*c-d)/(12*step))
        second.append((-a+16*b-30*f0+16*c-d)/(12*step**2))
    ward = np.asarray(first[0][:2])+first[1][1:]
    box = np.sum(second[1:],axis=0)-second[0]
    return {"ward_max": float(np.max(np.abs(ward))), "vacuum_box_max": float(np.max(np.abs(box)))}


def load_matching():
    u = make(11, 22).trace_reversed(SEND, STATION, False)[0]/(4*G)
    rows = []
    for g in (4*G,2*G,G,G/2):
        psi = 1.+g*u/2
        error = (psi-1)**2*(psi*psi+2*psi+3)
        rows.append({"G": g, "psi": psi, "gamma_minus_linear": error, "error_over_G2": error/g**2})
    assert 3.99 < rows[-2]["gamma_minus_linear"]/rows[-1]["gamma_minus_linear"] < 4.01
    return {"ADM_mass": sum(b.emitter+b.absorber for b in BEAMS), "station": rows}


def range_scan():
    # Fixed nonzero baseline and common prepared coordinates for each ON/OFF pair.
    y, z, length, send, g = .55, .35, 8., -4., G/100
    table = []
    positions = (.70,.90,.95,1.00,1.05,1.10,1.20,1.60)
    for order, nt, panels, dx, samples in ((11,24,34,.003,positions),
                                           (15,32,56,.0015,(.70,1.10,1.20,1.60))):
        model = make(order,nt,coupling=g)
        for station in samples:
            x = (station,y,z)
            _, slack = model.choice_front(x,send)
            assert slack > 0.
            def evaluate(active):
                return proper_echo(lambda t,p: axial_metric(model.trace_reversed(t,(p,y,z),active)),
                                   send,station,station+length,panels,dx)
            off,on = evaluate(False),evaluate(True)
            diffs = [on[key]-off[key] for key in ("light","endpoint","clock")]
            table.append({"station_x": station, "spatial_order": order, "time_order": nt, "panels": panels,
                          "dx": dx, "trigger_slack": slack, "off": off, "on": on,
                          "contrast_components": diffs, "contrast": sum(diffs)})
    coarse = {r["station_x"]: r for r in table[:len(positions)]}
    fine = table[len(positions):]
    assert all(min(r["off"]["elapsed"],r["on"]["elapsed"]) > 15.99 for r in table)
    discrepancy = max(abs(coarse[r["station_x"]]["contrast"]-r["contrast"]) for r in fine)
    assert discrepancy < 8.e-7
    left, right = fine[1:3]
    assert left["contrast"] > 3*discrepancy and right["contrast"] < -10*discrepancy
    assert coarse[left["station_x"]]["contrast"] > 0. > coarse[right["station_x"]]["contrast"]
    bracket = [left["station_x"],right["station_x"]]
    print(f"Echo contrast changes sign on x in {bracket} at fixed baseline 8; "
          f"extremal displayed contrasts {fine[0]['contrast']:+.9g}, {fine[-1]['contrast']:+.9g}.", flush=True)
    return {"G": g, "send": send, "y": y, "z": z, "range": length,
            "bracket_not_a_chronology_threshold": bracket, "max_sampled_grid_difference": discrepancy,
            "samples": table}


def run():
    levels = [(5,12,8,.010),(8,18,12,.006),(11,22,18,.003),(16,32,32,.0015)]
    convergence = []
    for n, nt, panels, dx in levels:
        model = make(n,nt)
        off, on = [echo(model,panels,dx,active) for active in (False,True)]
        convergence.append({"space_order": n, "time_order": nt, "panels": panels, "dx": dx,
                            "off": off, "on": on, "on_minus_off": on["elapsed"]-off["elapsed"]})
        print(f"Echo order {n}/{nt}/{panels}: off={off['elapsed']:.12g}, on={on['elapsed']:.12g}, "
              f"delta={convergence[-1]['on_minus_off']:+.12g}", flush=True)

    a, b = convergence[-2:]
    assert abs(a["on_minus_off"]-b["on_minus_off"]) < 3.e-7
    assert min(b["off"]["elapsed"],b["on"]["elapsed"]) > 0.
    assert abs(b["on_minus_off"]) > 4.e-6

    front, slack = model.choice_front(STATION, SEND)
    assert slack > 0.
    bound = model.global_bound()
    assert bound < .12
    safe_speed = sqrt((1-2*bound)/(1+2*bound))
    required_speed = max(float(np.linalg.norm(np.abs(b.endpoints[0]-STATION)+WIDTH))/
                         (b.emission-SIGMA-SEND) for b in BEAMS)
    assert required_speed < safe_speed
    sampled_prefront = [SEND-1., SEND, front-.10, front-1.e-6]
    for t in sampled_prefront:
        assert np.array_equal(model.trace_reversed(t,STATION),model.trace_reversed(t,STATION,False))

    cert = model.route_bound(S-.02,M+.02,Y,Z)
    probes = ((SEND,S,Y,Z), (1.6,.8,Y,Z), (3.68,1.9,Y,Z), (4.5,-.8,Y,Z))
    assert cert < .015
    local = []
    for t, x, y, z in probes:
        bar = model.trace_reversed(t,(x,y,z))
        A,h01,_ = axial_metric(bar)
        assert abs(h01) <= A <= cert
        local.append({"coordinates": [t,x,y,z], "h00": A, "min_light_projection": 2*(A-abs(h01)),
                      "g_inv_tt": -(1+A)/(1-A*A+h01*h01),
                      "stencil": [{"step": h, **equations(model,(t,x,y,z),h)} for h in (.005,.0025)]})
    assert max(r["stencil"][-1]["ward_max"] for r in local) < 2.e-7
    assert max(r["stencil"][-1]["vacuum_box_max"] for r in local) < 5.e-6

    matching = load_matching()
    scan = range_scan()
    energy_scale = b["on_minus_off"]/(G*BEAMS[0].energy)
    print(f"Common trigger causal slack >= {slack:.9g}; no station branch field before {front:.9g}.")
    print(f"Route h00 <= {cert:.9g}; both proper-clock durations positive; contrast / (G E) = {energy_scale:+.9g}.")
    print(f"Global h00 upper <= {bound:.9g}; common trigger speed {required_speed:.9g} < certified timelike {safe_speed:.9g}.")
    print("Exact constraint slice: shared ADM mass =",matching["ADM_mass"],"; leading spatial match checked.")
    return {
        "claim": "first-order retarded Einstein field of a flat conserved kinetic source, not 2PM or matter backreaction",
        "inputs": {"beams": [vars(b) for b in BEAMS], "spatial_halfwidths": WIDTH, "time_halfwidth": SIGMA,
                   "G": G, "choice_and_probe_send": SEND, "station": STATION, "mirror": (M,Y,Z), "flat_echo": FLAT},
        "support": {"min_trigger_slack": slack, "station_earliest_field": front, "equal_field_times": sampled_prefront},
        "echo_convergence": convergence,
        "echo_contrast_per_GE": energy_scale,
        "global_proxy": "Lorentzian region shares the future Minkowski orientation and admits common t",
        "route_h00_upper": cert, "global_h00_upper": bound,
        "trigger_velocity_certificate": {"required_maximum": required_speed, "strict_timelike_below": safe_speed},
        "finite_range_echo_contrast_scan": scan,
        "local_vacuum_checks": local,
        "exact_prechoice_constraint": matching,
        "quotient_geometry_only_control": {"return_minus_choice_over_period": -np.sqrt(3.)/4,
                                            "physically_selectable_bit": "not tested"}
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True, type=Path)
    a = p.parse_args()
    a.output.write_bytes((json.dumps(run(),indent=2,allow_nan=False)+"\n").encode())


if __name__ == "__main__":
    main()
