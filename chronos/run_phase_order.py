"""Reconcile the delivered benchmarks without mixing clocks or spacetimes."""
from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path

from phase_order import Event, Status, order


def main() -> None:
    results = Path(__file__).with_name("results")
    source = json.loads((results/"misner_summary.json").read_text(encoding="utf-8"))
    m = "ET2022:induced-chronal-kappa-1:alpha=2:ell=.01:r0=.8"
    clock = "gamma(chi,phi const); origin emission; L3/c"
    ctc = Event(m, clock, "ctc_onset", Status.EXCLUDED_IN_DOMAIN,
                evidence="f(r)=1-r^2+mu/r>0, g^rr=-f<0 throughout tested chronal interior")
    break_ = Event(m,clock,"physical_break",Status.NOT_DEFINED,
                   evidence="No monitored bidirectional wormhole throat in this branch")
    d = order(ctc, break_)
    alternative = Event("ET2022:classical-alternate:q=0",clock,"ctc_onset",Status.UNKNOWN)
    result = {
        "misner": {"ctc":asdict(ctc),"physical_break":asdict(break_),"result":asdict(d),
                   "clock_endpoint":source["example"]["receiver_time_to_singular_limit"],
                   "first_echo":source["example"]["same_observer"]["None"],
                   "echo_is_ctc":False,"cutoff_kind":"diagnostic, not an EFT validity proof",
                   "would_mix_branches":asdict(order(alternative,break_))},
        "ellis_ordinary_test_scalar":{
            "model":"ultrastatic two-ended Ellis, stable time direction, no mouth shift",
            "ctc":"excluded in metric by temporal function t",
            "throat_collapse":"not evaluated by the test-field equation",
            "margin_M":None
        },
        "shinkai_hayward_2002":{
            "source_doi":"10.1103/PhysRevD.66.044005",
            "model":"published spherically symmetric two-ended dual-null Einstein + scalar simulation",
            "ctc":"not tested as competing onset; no same-exterior moving-mouth matching",
            "throat_outcomes":"collapse or inflationary expansion, depending on pulse",
            "margin_M":None,"evidence":"literature-only; not a reproduced time-evolution"
        }
    }
    p=results/"event_order.json"
    p.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print("Event order:", d.classification, "; M =",d.margin)


if __name__ == "__main__":
    main()
