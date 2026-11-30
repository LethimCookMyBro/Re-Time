"""Observer-based chronology event ordering; no surrogate quantum physics."""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from math import isfinite


class Status(str, Enum):
    BOUNDED = "bounded"  # proven bracket in observer proper time; equal endpoints allowed
    NOT_SEEN = "not_seen"
    EXCLUDED_IN_DOMAIN = "excluded_in_domain"
    NOT_DEFINED = "not_defined"
    UNKNOWN = "unknown"


@dataclass(frozen=True)
class Event:
    model: str   # immutable geometry + matter/quantum state + boundaries + approximation
    clock: str   # specific timelike worldline + proper time convention
    kind: str    # ctc_onset | physical_break | validity_limit
    status: Status
    sec: tuple[float, float] | None = None
    evidence: str = ""

    def __post_init__(self) -> None:
        if not self.model or not self.clock or self.kind not in (
            "ctc_onset", "physical_break", "validity_limit"
        ):
            raise ValueError("Model, clock and recognized event kind are mandatory")
        if self.status == Status.BOUNDED:
            if (self.sec is None or len(self.sec) != 2 or not all(map(isfinite, self.sec))
                    or self.sec[0] > self.sec[1]):
                raise ValueError("A bounded event needs an ordered finite proper-time interval")
        elif self.sec is not None:
            raise ValueError("No time bracket may be assigned to a non-observed event")
        if self.status in (Status.BOUNDED, Status.EXCLUDED_IN_DOMAIN) and not self.evidence:
            raise ValueError("Bound/exclusion requires an evidence reference")


@dataclass(frozen=True)
class Phase:
    classification: str
    margin: tuple[float, float] | None = None  # t_other - t_CTC; never impute
    validity: str = ""


def order(ctc: Event, other: Event, limit: Event | None = None) -> Phase:
    """Compare CTC onset with a break or validity boundary on the same clock.

    If limit overlaps an observed bracket, leave the order unclassified rather than
    certify any event outside the model's validity domain. Domain exclusions are
    supplied from external proofs, never inferred from non-detection.
    """
    if ctc.kind != "ctc_onset" or other.kind not in ("physical_break", "validity_limit"):
        raise ValueError("Expected ctc_onset and a break or validity event")
    if limit is not None and limit.kind != "validity_limit":
        raise ValueError("The optional gate must be a validity limit")
    events = (ctc, other) if limit is None else (ctc, other, limit)
    if len({(e.model, e.clock) for e in events}) != 1:
        return Phase("different_model_or_clock")
    if ctc.status == Status.EXCLUDED_IN_DOMAIN:
        return Phase("ctc_excluded_in_stated_domain", validity=ctc.evidence)
    if ctc.status != Status.BOUNDED or other.status != Status.BOUNDED:
        return Phase("indeterminate:" + ctc.status.value + ":" + other.status.value)
    assert ctc.sec is not None and other.sec is not None
    if limit is not None:
        if limit.status != Status.BOUNDED:
            return Phase("validity_unverified")
        assert limit.sec is not None
        if max(ctc.sec[1], other.sec[1]) >= limit.sec[0]:
            return Phase("validity_cutoff_or_overlap", validity=limit.evidence)
    c0, c1 = ctc.sec
    b0, b1 = other.sec
    margin = (b0 - c1, b1 - c0)
    name = "ctc_first" if margin[0] > 0 else "other_first" if margin[1] < 0 else (
        "coincident_exact" if margin == (0., 0.) else "overlap_unresolved"
    )
    return Phase(name, margin)


def affine_proper_clock(rate: float, coordinate: float, offset: float = 0.0) -> float:
    """Only for a chart whose lapse on the chosen observer is constant."""
    if not all(map(isfinite, (rate, coordinate, offset))) or rate <= 0:
        raise ValueError("A constant proper-time rate must be finite and positive")
    return rate * coordinate + offset
