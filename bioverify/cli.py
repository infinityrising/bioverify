"""Command-line entry point for bioverify."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from bioverify.engine import audit_claims, load_claims, render_markdown


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="bioverify",
        description="Deterministic primary-source provenance verifier for AI-generated biomedical claims.",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)
    chk = sub.add_parser("check", help="Audit a YAML or JSON claim ledger against primary databases")
    chk.add_argument("ledger", type=Path, help="Path to claims YAML/JSON file")
    chk.add_argument("--out", type=Path, default=None, help="Write Markdown audit scorecard to this path")
    chk.add_argument("--json", dest="json_out", type=Path, default=None, help="Write JSON audit report to this path")
    chk.add_argument("--strict", action="store_true", help="Exit non-zero if any claim is not PASS")

    args = parser.parse_args(argv)
    title, claims = load_claims(args.ledger)
    report = audit_claims(claims, title=title)
    md = render_markdown(report)

    if args.out:
        args.out.write_text(md)
    else:
        print(md)

    if args.json_out:
        args.json_out.write_text(json.dumps(report.to_dict(), indent=2) + "\n")

    counts = report.counts
    print(
        f"[bioverify] total={len(report.results)} PASS={counts['PASS']} "
        f"DRIFT={counts['DRIFT']} FAIL={counts['FAIL']} UNVERIFIED={counts['UNVERIFIED']} ERROR={counts['ERROR']}",
        file=sys.stderr,
    )
    if args.strict and not report.passed_all:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
