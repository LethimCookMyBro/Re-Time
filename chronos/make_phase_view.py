"""Embed verified batch outputs for offline (file://) research dashboard use."""
import csv
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parent
folder = root/"results"
names = ("misner_summary.json","misner_phase.csv","misner_scaling.csv","ellis_kg.json")
blobs = {n: (folder/n).read_bytes() for n in names}
summary = json.loads(blobs[names[0]])
records = list(csv.DictReader(blobs[names[1]].decode().splitlines()))
scaling = list(csv.DictReader(blobs[names[2]].decode().splitlines()))
audit = json.loads(blobs[names[3]])
data = {
    "sha256": {n:hashlib.sha256(b).hexdigest() for n,b in blobs.items()},
    "example":summary["example"],
    "normalization":summary["normalization"],
    "num_cells":len(records),
    "cells": {k: sorted([[float(r["mu"]),int(r["echo_count_strict"]),float(r["theta"])]
                          for r in records if r["kmax"]==k]) for k in sorted({r["kmax"] for r in records})},
    "thresholds":[[t["kmax"],t["n"],t["critical_mu"]] for t in summary["thresholds"]],
    "scaling": next(r for r in scaling if r["windings"]=="8" and r["delta_fixed"]=="1.0" and r["grid"]=="8192"),
    "ellis":{"coefficients":audit["cleared_residual_low_to_high"],
             "c3":audit["actual_regular_series"][3],"cases":len(audit["finite_box_lowest_omega_squared"])}
}
(root/"phase-data.js").write_text("window.CHRONOS_PHASE = "+json.dumps(data,ensure_ascii=True,separators=(",",":"),allow_nan=False)+";\n",encoding="utf-8")
print(f"phase-data.js matches {len(names)} inputs; {len(records)} cells")
