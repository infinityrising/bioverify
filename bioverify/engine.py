"""Deterministic biomedical claim verification engine and provenance gates."""
from __future__ import annotations

import ast
import datetime as dt
import json
import math
import operator
import re
from pathlib import Path
from typing import Any

import yaml

from bioverify.models import AuditReport, AuditResult, Claim, Verdict
from bioverify.sources import PrimarySources

_BIN_OPS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
}
_UNARY_OPS = {
    ast.UAdd: operator.pos,
    ast.USub: operator.neg,
}
_SAFE_FUNCS = {
    "abs": abs,
    "round": round,
    "min": min,
    "max": max,
    "sqrt": math.sqrt,
    "log": math.log,
    "log10": math.log10,
}


def safe_eval_math(expression: str, variables: dict[str, float]) -> float:
    """Safely evaluate a numeric expression via Python AST without eval()."""
    tree = ast.parse(expression, mode="eval")

    def _eval(node: ast.AST) -> float:
        if isinstance(node, ast.Expression):
            return _eval(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.Name):
            if node.id not in variables:
                raise ValueError(f"Unknown variable '{node.id}' in expression")
            return float(variables[node.id])
        if isinstance(node, ast.BinOp) and type(node.op) in _BIN_OPS:
            return float(_BIN_OPS[type(node.op)](_eval(node.left), _eval(node.right)))
        if isinstance(node, ast.UnaryOp) and type(node.op) in _UNARY_OPS:
            return float(_UNARY_OPS[type(node.op)](_eval(node.operand)))
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            fn = _SAFE_FUNCS.get(node.func.id)
            if fn is None:
                raise ValueError(f"Disallowed function '{node.func.id}'")
            return float(fn(*[_eval(a) for a in node.args]))
        raise ValueError(f"Unsupported syntax node: {type(node).__name__}")

    return _eval(tree)


def _within_tolerance(expected: float, observed: float, rel_tol: float = 0.05, abs_tol: float = 1e-6) -> bool:
    return math.isclose(expected, observed, rel_tol=rel_tol, abs_tol=abs_tol)


def verify_pubmed(claim: Claim, sources: PrimarySources) -> AuditResult:
    pmid = str(claim.source.get("pmid") or "").strip()
    if not pmid:
        return AuditResult(claim.id, claim.kind, claim.statement, Verdict.UNVERIFIED, ["Missing source.pmid"])
    rec = sources.fetch_pubmed(pmid)
    if rec is None:
        return AuditResult(
            claim.id, claim.kind, claim.statement, Verdict.FAIL,
            [f"PMID {pmid} does not exist in PubMed"],
            expected=claim.expected,
            primary_url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
        )

    reasons: list[str] = []
    exp = claim.expected
    if "first_author" in exp:
        want = str(exp["first_author"]).lower()
        got = rec["first_author"].lower()
        if want not in got:
            reasons.append(f"First author mismatch: claimed '{exp['first_author']}', PubMed has '{rec['first_author']}'")
    if "year" in exp:
        m = re.search(r"\b(19|20)\d{2}\b", rec["pubdate"])
        obs_year = int(m.group(0)) if m else None
        if obs_year != int(exp["year"]):
            reasons.append(f"Publication year mismatch: claimed {exp['year']}, PubMed has {obs_year}")
    if "journal" in exp:
        if str(exp["journal"]).lower() not in rec["journal"].lower():
            reasons.append(f"Journal mismatch: claimed '{exp['journal']}', PubMed has '{rec['journal']}'")
    if "title_contains" in exp:
        needle = str(exp["title_contains"]).lower()
        if needle not in rec["title"].lower():
            reasons.append(f"Title mismatch: expected substring '{exp['title_contains']}' not found in '{rec['title']}'")

    verdict = Verdict.PASS if not reasons else Verdict.FAIL
    return AuditResult(
        claim.id, claim.kind, claim.statement, verdict,
        reasons or ["PMID, metadata, and topic verified against NCBI PubMed"],
        observed=rec, expected=exp, primary_url=rec["url"],
    )


def verify_clinvar(claim: Claim, sources: PrimarySources) -> AuditResult:
    vid = str(claim.source.get("variation_id") or "").strip()
    if not vid:
        return AuditResult(claim.id, claim.kind, claim.statement, Verdict.UNVERIFIED, ["Missing source.variation_id"])
    rec = sources.fetch_clinvar(vid)
    if rec is None:
        return AuditResult(claim.id, claim.kind, claim.statement, Verdict.FAIL, [f"ClinVar variation {vid} not found"])

    reasons: list[str] = []
    exp = claim.expected
    if "gene" in exp:
        want_gene = str(exp["gene"]).upper()
        obs_genes = [g.upper() for g in rec["genes"]]
        if want_gene not in obs_genes:
            reasons.append(f"Gene mismatch: claimed '{exp['gene']}', ClinVar lists {rec['genes']}")
    if "clinical_significance" in exp:
        want_sig = str(exp["clinical_significance"]).lower()
        obs_sig = rec["clinical_significance"].lower()
        if want_sig != obs_sig and want_sig not in obs_sig:
            reasons.append(
                f"Clinical significance mismatch: claimed '{exp['clinical_significance']}', "
                f"ClinVar reports '{rec['clinical_significance']}'"
            )
    if "variant_contains" in exp:
        if str(exp["variant_contains"]).lower() not in rec["title"].lower():
            reasons.append(f"Variant notation mismatch: '{exp['variant_contains']}' not in '{rec['title']}'")

    verdict = Verdict.PASS if not reasons else Verdict.FAIL
    return AuditResult(
        claim.id, claim.kind, claim.statement, verdict,
        reasons or ["ClinVar variation, gene, and germline classification verified"],
        observed=rec, expected=exp, primary_url=rec["url"],
    )


def verify_gnomad_af(claim: Claim, sources: PrimarySources) -> AuditResult:
    vid = str(claim.source.get("variant_id") or "").strip()
    if not vid:
        return AuditResult(claim.id, claim.kind, claim.statement, Verdict.UNVERIFIED, ["Missing source.variant_id"])
    rec = sources.fetch_gnomad_v4(vid)
    if rec is None:
        return AuditResult(
            claim.id, claim.kind, claim.statement, Verdict.FAIL,
            [f"Variant {vid} not found in gnomAD v4"],
            expected=claim.expected,
            primary_url=f"https://gnomad.broadinstitute.org/variant/{vid}?dataset=gnomad_r4",
        )

    exp = claim.expected
    if "af" not in exp:
        return AuditResult(claim.id, claim.kind, claim.statement, Verdict.UNVERIFIED, ["Missing expected.af"])

    ancestry = str(exp.get("ancestry") or "global").lower()
    if ancestry == "global":
        obs_block = rec["global"]
    else:
        obs_block = rec["populations"].get(ancestry)
        if obs_block is None:
            return AuditResult(
                claim.id, claim.kind, claim.statement, Verdict.FAIL,
                [f"Ancestry group '{ancestry}' unavailable in gnomAD v4 for {vid}"],
                observed=rec, expected=exp, primary_url=rec["url"],
            )

    claimed_af = float(exp["af"])
    obs_af = float(obs_block["af"])
    rel_tol = float(claim.tolerance.get("rel", 0.10))
    abs_tol = float(claim.tolerance.get("abs", 1e-4))

    reasons: list[str] = []
    verdict = Verdict.PASS
    if not _within_tolerance(claimed_af, obs_af, rel_tol=rel_tol, abs_tol=abs_tol):
        ratio = (obs_af / claimed_af) if claimed_af > 0 else float("inf")
        verdict = Verdict.FAIL
        reasons.append(
            f"gnomAD v4 ({ancestry}) AF mismatch: claimed {claimed_af:.6f}, "
            f"observed {obs_af:.6f} (AC={obs_block['ac']:,}/AN={obs_block['an']:,}; {ratio:.2f}x difference)"
        )
        # Diagnose common LLM error: substituting global AF for an ancestry-specific AF
        glob_af = float(rec["global"]["af"])
        if ancestry != "global" and _within_tolerance(claimed_af, glob_af, rel_tol=0.10, abs_tol=1e-4):
            reasons.append(
                f"Likely comparator bug: claimed value matches global AF ({glob_af:.6f}) instead of '{ancestry}' AF"
            )

    # Ancestry-skew provenance guard when global AF is cited on a strongly ancestry-stratified variant
    if verdict == Verdict.PASS and ancestry == "global" and bool(claim.source.get("check_ancestry_skew", True)):
        major_pops = {
            k: v["af"]
            for k, v in rec["populations"].items()
            if k in {"afr", "amr", "eas", "nfe", "sas"} and v["an"] >= 1000
        }
        if major_pops:
            max_pop = max(major_pops, key=major_pops.get)
            max_af = major_pops[max_pop]
            if obs_af > 0 and (max_af / obs_af) >= 5.0:
                verdict = Verdict.DRIFT
                reasons.append(
                    f"Ancestry-skew warning: global AF ({obs_af:.5f}) masks {max_af / obs_af:.1f}x enrichment "
                    f"in '{max_pop}' ({max_af:.5f}); report ancestry-specific AF"
                )

    observed_summary = {
        "variant_id": rec["variant_id"],
        "dataset": rec["dataset"],
        "ancestry_checked": ancestry,
        "af": round(obs_af, 6),
        "ac": obs_block["ac"],
        "an": obs_block["an"],
        "global_af": round(rec["global"]["af"], 6),
    }
    return AuditResult(
        claim.id, claim.kind, claim.statement, verdict,
        reasons or [f"gnomAD v4 ({ancestry}) AF verified: {obs_af:.6f} (AC={obs_block['ac']:,}/AN={obs_block['an']:,})"],
        observed=observed_summary, expected=exp, primary_url=rec["url"],
    )


def verify_ensembl_gene(claim: Claim, sources: PrimarySources) -> AuditResult:
    symbol = str(claim.source.get("symbol") or "").strip()
    if not symbol:
        return AuditResult(claim.id, claim.kind, claim.statement, Verdict.UNVERIFIED, ["Missing source.symbol"])
    rec = sources.fetch_ensembl_gene(symbol)
    if rec is None:
        return AuditResult(claim.id, claim.kind, claim.statement, Verdict.FAIL, [f"Gene symbol '{symbol}' not found in Ensembl"])

    reasons: list[str] = []
    exp = claim.expected
    if "ensembl_id" in exp and str(exp["ensembl_id"]).upper() != rec["ensembl_id"].upper():
        reasons.append(f"Ensembl ID mismatch: claimed {exp['ensembl_id']}, observed {rec['ensembl_id']}")
    if "chromosome" in exp and str(exp["chromosome"]).upper() != rec["chromosome"].upper():
        reasons.append(f"Chromosome mismatch: claimed chr{exp['chromosome']}, observed chr{rec['chromosome']}")
    if "canonical_transcript_prefix" in exp:
        pref = str(exp["canonical_transcript_prefix"]).upper()
        if not rec["canonical_transcript"].upper().startswith(pref):
            reasons.append(
                f"Canonical transcript mismatch: claimed prefix '{pref}', observed '{rec['canonical_transcript']}'"
            )

    verdict = Verdict.PASS if not reasons else Verdict.FAIL
    return AuditResult(
        claim.id, claim.kind, claim.statement, verdict,
        reasons or [f"Ensembl gene {rec['symbol']} ({rec['ensembl_id']}, chr{rec['chromosome']}) verified"],
        observed=rec, expected=exp, primary_url=rec["url"],
    )


def verify_pdb(claim: Claim, sources: PrimarySources) -> AuditResult:
    pdb_id = str(claim.source.get("pdb_id") or "").strip().upper()
    if not pdb_id:
        return AuditResult(claim.id, claim.kind, claim.statement, Verdict.UNVERIFIED, ["Missing source.pdb_id"])
    rec = sources.fetch_pdb(pdb_id)
    if rec is None:
        return AuditResult(
            claim.id, claim.kind, claim.statement, Verdict.FAIL,
            [f"PDB ID '{pdb_id}' does not exist in RCSB PDB"],
            expected=claim.expected,
            primary_url=f"https://www.rcsb.org/structure/{pdb_id}",
        )

    reasons: list[str] = []
    exp = claim.expected
    if "experimental_method" in exp:
        want = str(exp["experimental_method"]).lower()
        got = rec["experimental_method"].lower()
        if want not in got:
            reasons.append(f"Method mismatch: claimed '{exp['experimental_method']}', PDB reports '{rec['experimental_method']}'")
    if "resolution_angstrom" in exp:
        obs_res = rec["resolution_angstrom"]
        tol = float(claim.tolerance.get("abs", 0.15))
        if obs_res is None or abs(float(exp["resolution_angstrom"]) - obs_res) > tol:
            reasons.append(
                f"Resolution mismatch: claimed {exp['resolution_angstrom']} A, PDB reports {obs_res} A (tol ±{tol} A)"
            )
    if "title_contains" in exp:
        if str(exp["title_contains"]).lower() not in rec["title"].lower():
            reasons.append(f"Structure title mismatch: '{exp['title_contains']}' not found in '{rec['title']}'")

    verdict = Verdict.PASS if not reasons else Verdict.FAIL
    return AuditResult(
        claim.id, claim.kind, claim.statement, verdict,
        reasons or [f"PDB {pdb_id} verified ({rec['experimental_method']}, {rec['resolution_angstrom']} A)"],
        observed=rec, expected=exp, primary_url=rec["url"],
    )


def verify_arithmetic(claim: Claim) -> AuditResult:
    expr = str(claim.source.get("expression") or "").strip()
    variables = claim.source.get("inputs") or {}
    if not expr or "value" not in claim.expected:
        return AuditResult(
            claim.id, claim.kind, claim.statement, Verdict.UNVERIFIED,
            ["Arithmetic claims require source.expression, source.inputs, and expected.value"],
        )
    try:
        recomputed = safe_eval_math(expr, {k: float(v) for k, v in variables.items()})
    except Exception as exc:
        return AuditResult(claim.id, claim.kind, claim.statement, Verdict.ERROR, [f"Expression error: {exc}"])

    claimed = float(claim.expected["value"])
    rel_tol = float(claim.tolerance.get("rel", 0.01))
    abs_tol = float(claim.tolerance.get("abs", 1e-4))
    ok = _within_tolerance(claimed, recomputed, rel_tol=rel_tol, abs_tol=abs_tol)
    obs = {"expression": expr, "inputs": variables, "recomputed": round(recomputed, 6)}
    if ok:
        return AuditResult(
            claim.id, claim.kind, claim.statement, Verdict.PASS,
            [f"Recomputed value {recomputed:.6g} matches claimed {claimed:.6g}"],
            observed=obs, expected=claim.expected,
        )
    return AuditResult(
        claim.id, claim.kind, claim.statement, Verdict.FAIL,
        [f"Arithmetic mismatch: claimed {claimed:.6g}, recomputed `{expr}` = {recomputed:.6g}"],
        observed=obs, expected=claim.expected,
    )


def audit_claims(claims: list[Claim], title: str = "Biomedical Claim Audit", sources: PrimarySources | None = None) -> AuditReport:
    """Audit a list of claims deterministically against primary public sources."""
    src = sources or PrimarySources()
    results: list[AuditResult] = []
    for claim in claims:
        try:
            if claim.kind == "pubmed_citation":
                res = verify_pubmed(claim, src)
            elif claim.kind == "clinvar_classification":
                res = verify_clinvar(claim, src)
            elif claim.kind == "gnomad_af":
                res = verify_gnomad_af(claim, src)
            elif claim.kind == "ensembl_gene":
                res = verify_ensembl_gene(claim, src)
            elif claim.kind == "pdb_structure":
                res = verify_pdb(claim, src)
            elif claim.kind == "arithmetic":
                res = verify_arithmetic(claim)
            else:
                res = AuditResult(
                    claim.id, claim.kind, claim.statement, Verdict.UNVERIFIED,
                    [f"Unsupported or missing claim kind '{claim.kind}'"],
                )
        except Exception as exc:
            res = AuditResult(
                claim.id, claim.kind, claim.statement, Verdict.ERROR,
                [f"Primary source lookup error: {exc}"],
                expected=claim.expected,
            )
        results.append(res)

    now_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return AuditReport(title=title, audited_at_utc=now_utc, results=results)


def load_claims(path: Path) -> tuple[str, list[Claim]]:
    raw_text = path.read_text()
    data = json.loads(raw_text) if path.suffix.lower() == ".json" else yaml.safe_load(raw_text)
    if not isinstance(data, dict) or "claims" not in data:
        raise ValueError("Claim ledger file must be a mapping with a top-level 'claims' list")
    title = str(data.get("title") or path.stem)
    claims = [Claim.from_dict(item) for item in data["claims"]]
    return title, claims


def render_markdown(report: AuditReport) -> str:
    c = report.counts
    lines = [
        f"# {report.title}",
        "",
        f"*Audited UTC: `{report.audited_at_utc}` · Total claims: **{len(report.results)}** · "
        f"PASS: **{c['PASS']}** · DRIFT: **{c['DRIFT']}** · FAIL: **{c['FAIL']}** · "
        f"UNVERIFIED: **{c['UNVERIFIED']}** · ERROR: **{c['ERROR']}***",
        "",
        "| ID | Kind | Verdict | Statement | Audit Finding | Source |",
        "|---|---|---|---|---|---|",
    ]
    for r in report.results:
        finding = "; ".join(r.reasons).replace("|", "\\|")
        stmt = r.statement.replace("|", "\\|")
        link = f"[Primary]({r.primary_url})" if r.primary_url else "Local recompute"
        lines.append(f"| `{r.claim_id}` | `{r.kind}` | **{r.verdict.value}** | {stmt} | {finding} | {link} |")
    lines.append("")
    return "\n".join(lines)
