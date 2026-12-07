"""Offline unit tests for bioverify deterministic verification gates."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from bioverify.cli import main as cli_main
from bioverify.engine import audit_claims, load_claims, render_markdown, safe_eval_math
from bioverify.models import Claim, Verdict


class MockSources:
    """Deterministic offline mock of PrimarySources."""

    def fetch_pubmed(self, pmid: str):
        if pmid == "2475911":
            return {
                "pmid": "2475911",
                "title": "Identification of the cystic fibrosis gene: cloning and characterization of complementary DNA.",
                "first_author": "Riordan JR",
                "journal": "Science",
                "pubdate": "1989 Sep 8",
                "url": "https://pubmed.ncbi.nlm.nih.gov/2475911/",
            }
        return None

    def fetch_clinvar(self, vid: str):
        vid = vid.upper().removeprefix("VCV").lstrip("0")
        if vid == "7105":
            return {
                "variation_id": "7105",
                "title": "NM_000492.3(CFTR):c.1521_1523del (p.Phe508del)",
                "genes": ["CFTR"],
                "clinical_significance": "Pathogenic",
                "review_status": "reviewed by expert panel",
                "url": "https://www.ncbi.nlm.nih.gov/clinvar/variation/7105/",
            }
        return None

    def fetch_gnomad_v4(self, variant_id: str):
        if variant_id == "11-5227002-T-A":
            return {
                "variant_id": variant_id,
                "dataset": "gnomad_r4",
                "global": {"ac": 4272, "an": 1610650, "af": 4272 / 1610650},
                "populations": {
                    "afr": {"ac": 3700, "an": 74767, "af": 3700 / 74767},
                    "nfe": {"ac": 46, "an": 1180000, "af": 46 / 1180000},
                },
                "url": "https://gnomad.broadinstitute.org/variant/11-5227002-T-A?dataset=gnomad_r4",
            }
        return None

    def fetch_ensembl_gene(self, symbol: str):
        if symbol.upper() == "CFTR":
            return {
                "symbol": "CFTR",
                "ensembl_id": "ENSG00000001626",
                "chromosome": "7",
                "start": 117465784,
                "end": 117715971,
                "canonical_transcript": "ENST00000003084.11",
                "url": "https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000001626",
            }
        return None

    def fetch_pdb(self, pdb_id: str):
        if pdb_id.upper() == "6VXX":
            return {
                "pdb_id": "6VXX",
                "title": "Structure of the SARS-CoV-2 spike glycoprotein (closed state)",
                "experimental_method": "EM",
                "resolution_angstrom": 2.8,
                "url": "https://www.rcsb.org/structure/6VXX",
            }
        return None


class TestBioVerify(unittest.TestCase):
    def setUp(self) -> None:
        self.sources = MockSources()

    def test_safe_eval_math_valid_and_blocks_unsafe(self) -> None:
        val = safe_eval_math("2 * p * (1 - p)", {"p": 0.05})
        self.assertAlmostEqual(val, 0.095, places=6)
        with self.assertRaises(ValueError):
            safe_eval_math("__import__('os').system('echo nope')", {})

    def test_pubmed_pass_and_hallucinated_fail(self) -> None:
        claims = [
            Claim("P1", "pubmed_citation", "Valid paper", {"first_author": "Riordan", "year": 1989}, {"pmid": "2475911"}),
            Claim("P2", "pubmed_citation", "Wrong author", {"first_author": "Smith", "year": 1989}, {"pmid": "2475911"}),
            Claim("P3", "pubmed_citation", "Fake PMID", {"year": 2020}, {"pmid": "999999999"}),
        ]
        rep = audit_claims(claims, sources=self.sources)
        self.assertEqual([r.verdict for r in rep.results], [Verdict.PASS, Verdict.FAIL, Verdict.FAIL])

    def test_gnomad_ancestry_comparator_bug_and_skew_drift(self) -> None:
        claims = [
            Claim("G1", "gnomad_af", "Correct AFR AF", {"ancestry": "afr", "af": 0.0495}, {"variant_id": "11-5227002-T-A"}),
            Claim("G2", "gnomad_af", "Global substituted for AFR", {"ancestry": "afr", "af": 0.00265}, {"variant_id": "11-5227002-T-A"}),
            Claim("G3", "gnomad_af", "Global masks AFR enrichment", {"ancestry": "global", "af": 0.00265}, {"variant_id": "11-5227002-T-A", "check_ancestry_skew": True}),
        ]
        rep = audit_claims(claims, sources=self.sources)
        self.assertEqual(rep.results[0].verdict, Verdict.PASS)
        self.assertEqual(rep.results[1].verdict, Verdict.FAIL)
        self.assertTrue(any("comparator bug" in m.lower() for m in rep.results[1].reasons))
        self.assertEqual(rep.results[2].verdict, Verdict.DRIFT)

    def test_clinvar_ensembl_pdb_and_arithmetic(self) -> None:
        claims = [
            Claim("C1", "clinvar_classification", "CFTR pathogenic", {"gene": "CFTR", "clinical_significance": "Pathogenic"}, {"variation_id": "VCV000007105"}),
            Claim("E1", "ensembl_gene", "CFTR locus", {"ensembl_id": "ENSG00000001626", "chromosome": "7"}, {"symbol": "CFTR"}),
            Claim("S1", "pdb_structure", "Wrong method & res", {"experimental_method": "X-ray", "resolution_angstrom": 1.9}, {"pdb_id": "6VXX"}),
            Claim("A1", "arithmetic", "Carrier rate factor-of-2 bug", {"value": 0.05}, {"expression": "2 * p * (1 - p)", "inputs": {"p": 0.05}}),
            Claim("U1", "pubmed_citation", "Missing source fails closed", {"year": 2020}, {}),
        ]
        rep = audit_claims(claims, sources=self.sources)
        self.assertEqual(
            [r.verdict for r in rep.results],
            [Verdict.PASS, Verdict.PASS, Verdict.FAIL, Verdict.FAIL, Verdict.UNVERIFIED],
        )
        self.assertFalse(rep.passed_all)
        md = render_markdown(rep)
        self.assertIn("| `S1` |", md)

    def test_cli_strict_exit_code_on_arithmetic_only(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            ledger = p / "ledger.json"
            ledger.write_text(json.dumps({
                "title": "CLI Test",
                "claims": [{
                    "id": "M1", "kind": "arithmetic", "statement": "Bad sum",
                    "source": {"expression": "a + b", "inputs": {"a": 2, "b": 2}},
                    "expected": {"value": 5},
                }],
            }))
            out_md = p / "out.md"
            out_json = p / "out.json"
            rc = cli_main(["check", str(ledger), "--out", str(out_md), "--json", str(out_json), "--strict"])
            self.assertEqual(rc, 1)
            self.assertTrue(out_md.exists())
            data = json.loads(out_json.read_text())
            self.assertEqual(data["summary"]["counts"]["FAIL"], 1)

    def test_example_ledger_parses_cleanly(self) -> None:
        ex = Path(__file__).resolve().parents[1] / "examples" / "synthetic_agent_draft.yaml"
        title, claims = load_claims(ex)
        self.assertGreaterEqual(len(claims), 10)
        self.assertTrue(bool(title))


if __name__ == "__main__":
    unittest.main()
