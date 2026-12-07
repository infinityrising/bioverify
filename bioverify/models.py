"""Typed data models for biomedical claim verification and provenance reports."""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any


class Verdict(str, Enum):
    PASS = "PASS"
    DRIFT = "DRIFT"
    FAIL = "FAIL"
    UNVERIFIED = "UNVERIFIED"
    ERROR = "ERROR"


@dataclass
class Claim:
    """A single structured biomedical claim extracted from an agent output or draft."""

    id: str
    kind: str
    statement: str
    expected: dict[str, Any] = field(default_factory=dict)
    source: dict[str, Any] = field(default_factory=dict)
    tolerance: dict[str, float] = field(default_factory=dict)

    @classmethod
    def from_dict(cls, raw: dict[str, Any]) -> "Claim":
        return cls(
            id=str(raw.get("id") or "UNNAMED"),
            kind=str(raw.get("kind") or "").strip().lower(),
            statement=str(raw.get("statement") or "").strip(),
            expected=dict(raw.get("expected") or {}),
            source=dict(raw.get("source") or {}),
            tolerance=dict(raw.get("tolerance") or {}),
        )


@dataclass
class AuditResult:
    """Outcome of deterministically auditing one Claim against its primary source."""

    claim_id: str
    kind: str
    statement: str
    verdict: Verdict
    reasons: list[str] = field(default_factory=list)
    observed: dict[str, Any] = field(default_factory=dict)
    expected: dict[str, Any] = field(default_factory=dict)
    primary_url: str = ""

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["verdict"] = self.verdict.value
        return d


@dataclass
class AuditReport:
    """Complete deterministic audit report for a claim ledger."""

    title: str
    audited_at_utc: str
    results: list[AuditResult] = field(default_factory=list)

    @property
    def counts(self) -> dict[str, int]:
        out = {v.value: 0 for v in Verdict}
        for r in self.results:
            out[r.verdict.value] += 1
        return out

    @property
    def passed_all(self) -> bool:
        return all(r.verdict == Verdict.PASS for r in self.results)

    def to_dict(self) -> dict[str, Any]:
        return {
            "title": self.title,
            "audited_at_utc": self.audited_at_utc,
            "summary": {
                "total": len(self.results),
                "passed_all": self.passed_all,
                "counts": self.counts,
            },
            "results": [r.to_dict() for r in self.results],
        }
