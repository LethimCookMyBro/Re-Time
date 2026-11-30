"""Rebuild all data, regression-test the application, and audit paper manifest."""
from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

root = Path(__file__).resolve().parent
out = root/"results"
repo = root.parent
out.mkdir(exist_ok=True)
os.environ["PYTHONDONTWRITEBYTECODE"]="1"


def main():
    log = []
    def run(args):
        cmd = [str(a) for a in args]
        p = subprocess.run(cmd,cwd=root,env=os.environ,capture_output=True,encoding="utf-8",errors="replace")
        log.append("COMMAND "+subprocess.list2cmdline(cmd)+"\nEXIT "+str(p.returncode)+"\n"+p.stdout+p.stderr)
        print("exit",p.returncode,subprocess.list2cmdline(cmd),flush=True)
        if p.returncode:
            (out/"verification.txt").write_text("\n".join(log),encoding="utf-8")
            raise SystemExit(p.returncode)
    run([sys.executable,"--version"])
    run(["node","--version"])
    for f in ("experiments.py","aperture.py","ellis_kg.py","misner_phase.py",
              "misner_scaling_check.py","run_phase_order.py","make_phase_view.py"):
        run([sys.executable,f])
    run([sys.executable,"-m","unittest","discover","-s",".","-p","test_*.py","-v"])
    for f in root.glob("*.js"):
        run(["node","--check",f.name])
    run(["node","--test","model.test.js"])
    run(["node","browser.test.js"])

    data_files = list(out.glob("*.json"))+list(out.glob("*.csv"))
    log.append("DATA")
    for f in sorted(data_files):
        if f.suffix==".json":
            records=len(json.loads(f.read_text(encoding="utf-8")))
        else:
            with f.open(encoding="utf-8",newline="") as stream:
                records=sum(1 for _ in csv.DictReader(stream))
        log.append(f"{f.name} count={records} sha256={hashlib.sha256(f.read_bytes()).hexdigest()}")

    phase_js = (root/"phase-data.js").read_text(encoding="utf-8")
    phase = json.loads(phase_js.removeprefix("window.CHRONOS_PHASE = ").strip().removesuffix(";"))
    for name,sha in phase["sha256"].items():
        assert hashlib.sha256((out/name).read_bytes()).hexdigest()==sha, name
    misner = json.loads((out/"misner_summary.json").read_text(encoding="utf-8"))
    assert misner["phase_rows"]==misner["darboux_count_confirmed"]==183
    assert len(misner["thresholds"])==18
    event_order = json.loads((out/"event_order.json").read_text(encoding="utf-8"))
    assert event_order["misner"]["result"]["margin"] is None
    assert event_order["misner"]["result"]["classification"]=="ctc_excluded_in_stated_domain"
    assert event_order["misner"]["would_mix_branches"]["classification"]=="different_model_or_clock"

    paper=repo/"PAPER"
    manifest=(paper/"CHRONOS_PDF_MANIFEST.md").read_text(encoding="utf-8")
    listed={}
    for ln in manifest.splitlines():
        if m:=re.match(r"\| \[[^]]+\]\(([^()]+\.pdf)\).*\|\s*([0-9a-fA-F]{64})\s*\|",ln):
            listed[m[1]]=m[2].lower()
    assert len(listed)>=26
    assert {f.name for f in paper.glob("*.pdf")}==set(listed)
    for name,sha in listed.items():
        b=(paper/name).read_bytes()
        assert b.startswith(b"%PDF-") and b.rstrip().endswith(b"%%EOF"),name
        assert hashlib.sha256(b).hexdigest()==sha,name
    log.append(f"PAPERS {len(listed)} PDFs reopened; signature, EOF, file set and SHA-256 match manifest")
    print(log[-1])

    expected=("index.html","README.md","RESEARCH.md","EXPERIMENTS.md","APERTURE.md","GAP_MATRIX.md",
              "COUNCIL.md","PAPER_DRAFT.md","ELLIS_KG_AUDIT.md","MISNER_PHASE.md","MISNER_SCALING.md",
              "PHASE_PROTOCOL.md","RESEARCH_LOG.md")
    log.append("ARTIFACTS")
    for name in expected:
        b=(root/name).read_bytes()
        txt=b.decode("utf-8")
        assert "\ufffd" not in txt and len(txt)>500,name
        log.append(f"{name} {len(b)} bytes sha256={hashlib.sha256(b).hexdigest()}")
    log.append("CHECK PASS: inputs, outputs, metadata, local dashboard and mathematical/computational checks.")
    (out/"verification.txt").write_text("\n".join(log)+"\n",encoding="utf-8")
    print(log[-1])


if __name__=="__main__":
    main()
