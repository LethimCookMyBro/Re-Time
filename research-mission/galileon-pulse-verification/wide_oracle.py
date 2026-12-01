"""Replay finer/wider numerical controls, then summarize against analytic gates."""
import json
from pathlib import Path

import numpy as np

from galileon_pulse import cover, readout

here = Path(__file__).resolve().parent
base = json.loads((here/"results.json").read_bytes())
raw = {}
for n,m,pad in ((840,.4,17.),(1680,.4,10.)):
    clk,z,e = cover(n,m,order=8,pad=pad)
    assert np.array_equal(clk,base["clock"])
    raw[f"{n}/{m}/pad{pad:g}"] = dict(meta=e,raw=z.tolist())
    print(f"wide n={n} x pad={pad:g}: edge={e['edge_max']:.6g}, winding trace peak={max(abs(z[1])):.9g}",flush=True)

def stat(row):
    y,z = np.array(row["raw"])
    e = row["meta"]
    g1,g2 = clk<=50.19,clk<=50.43
    peak = lambda a:float(max(abs(a)))
    return dict(pre_gate_winding=peak(z[g1]),all_lifts_window_winding=peak(z[g2]),
                tagged_winding=peak(z),tagged_winding_at_peak=float(clk[np.argmax(abs(z))]),
                direct_in_gate=peak(y[g2]),truncated_total_in_gate=peak((y+z)[g2]),
                edge=e["edge_max"],energy_error=abs(e["balance_error"])/(abs(e["source_work"])+abs(e["background_work"])))

both = base["runs"]|raw
rows = {k:stat(v) for k,v in both.items()}
padded = np.asarray(raw["840/0.4/pad17"]["raw"])
fine = np.asarray(raw["1680/0.4/pad10"]["raw"])
normal = np.asarray(base["runs"]["840/0.4/o8"]["raw"])
fourth = np.asarray(base["runs"]["1120/0.4/o4"]["raw"])
def delta(x,y):
    return {"winding_early":float(np.max(np.abs((x-y)[1,clk<=50.43]))),
            "winding_all_tagged":float(np.max(np.abs((x-y)[1])))}
comparison = dict(same_grid_wider_box=delta(padded,normal),
                  eighth_order_grid_refinement=delta(fine,padded),
                  cross_stencil=delta(fine,fourth))
receiver = {}
for omega in (5.,20.,80.):
    output = [readout(clk,z,omega) for z in fine]
    receiver[str(omega)] = dict(trace=[z.tolist() for z in output],**stat(
        dict(raw=output,meta=raw["1680/0.4/pad10"]["meta"])))
drive_rms = dict(omega=(75/11)**.5/.045,k_x=(75/11)**.5/.06)
report = dict(clock=clk.tolist(),runs=raw,statistics=rows,comparison=comparison,
              receiver=receiver,drive_rms=drive_rms,
              filters_scope="causal response diagnostics only; numerical precursor not removed or interpreted as signal")
(here/"wide-results.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
print("statistics:",json.dumps(rows,indent=1),flush=True)
print("comparison:",json.dumps(comparison),flush=True)
print("source spectral RMS:",drive_rms,flush=True)
for k,v in receiver.items():
    print("receiver",k, v["pre_gate_winding"],v["all_lifts_window_winding"],v["tagged_winding"])
