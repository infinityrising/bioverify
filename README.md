# bioverify

**Deterministic primary-source provenance verification for AI-generated biomedical claims.**

LLM research agents rarely fail loudly. In bioinformatics and translational science, the most dangerous failure modes look superficially polished: a real PMID from the right journal and year that points to a different paper, a global allele frequency substituted for an ancestry-stratified comparator, a misremembered PDB method or resolution, a stale ClinVar classification, or a factor-of-2 allele-versus-carrier arithmetic error.

`bioverify` is a lightweight, fail-closed verification gate that checks structured claim ledgers directly against **live primary public biomedical APIs** and safe AST recomputation before numbers or citations enter manuscripts, grant applications, or R&D decisions.

---

## What It Checks

| Claim Kind | Primary Source | Failure Modes Caught |
|---|---|---|
| `pubmed_citation` | NCBI PubMed E-utilities | Fabricated PMIDs, right-journal/wrong-paper swaps, author/year/topic drift |
| `gnomad_af` | gnomAD v4 GraphQL API | Wrong allele frequencies, global-vs-ancestry comparator bugs, unflagged ≥5× ancestry skew (`DRIFT`) |
| `clinvar_classification` | NCBI ClinVar E-utilities | Misstated germline pathogenicity, gene-variant mismatches, wrong HGVS labels |
| `ensembl_gene` | Ensembl REST API | Wrong chromosome, Ensembl Gene ID, or canonical transcript prefix |
| `pdb_structure` | RCSB PDB REST API | Non-existent PDB IDs, wrong experimental method (e.g., X-ray vs. Cryo-EM), resolution drift |
| `arithmetic` | Safe AST math evaluator *(no `eval()`)* | Un-sourced ratios, percentages, fold-changes, Hardy-Weinberg carrier-rate errors |

**Fail-closed provenance rule:** claims missing primary identifiers or mathematical expressions are marked `UNVERIFIED` and never silently pass. Running with `--strict` returns exit code `1` on any non-`PASS` verdict for CI/CD or agent-pipeline gating.

---

## 30-Second Quickstart

```bash
pip install -e .

# Run the live 11-claim benchmark against PubMed, ClinVar, gnomAD v4, Ensembl, and RCSB PDB
bioverify check examples/synthetic_agent_draft.yaml \
  --out examples/sample_audit_report.md \
  --json examples/sample_audit_report.json

# Fail-closed CI / pre-publish gate (exits 1 if any claim is FAIL, DRIFT, UNVERIFIED, or ERROR)
bioverify check examples/synthetic_agent_draft.yaml --strict
```

Run the offline unit test suite:

```bash
python3 -m unittest discover -s tests -v
```

---

## Live Benchmark Results (`examples/synthetic_agent_draft.yaml`)

Audited live on `2026-12-07` against primary APIs (`5 PASS · 1 DRIFT · 5 FAIL · 0 UNVERIFIED · 0 ERROR`):

| ID | Kind | Verdict | Audit Finding |
|---|---|---|---|
| `C01` | `pubmed_citation` | **PASS** | PMID `2475911` (Riordan 1989, *Science*, CFTR cloning) verified |
| `C02` | `clinvar_classification` | **PASS** | `VCV000007105` (*CFTR* p.Phe508del, Pathogenic) verified |
| `C03` | `gnomad_af` | **PASS** | *CFTR* p.Phe508del gnomAD v4 `nfe` AF = `0.014943` (`17,610/1,178,514`) verified |
| `C04` | `ensembl_gene` | **PASS** | `CFTR` (`ENSG00000001626`, chr7, `ENST00000003084.11`) verified |
| `C05` | `pdb_structure` | **PASS** | PDB `1A3N` (human deoxyhemoglobin, X-ray, `1.8 Å`) verified |
| `C06` | `gnomad_af` | **DRIFT** | *HBB* p.Glu7Val global AF (`0.00265`) masks **18.7× enrichment** in `afr` (`0.04949`) |
| `C07` | `pubmed_citation` | **FAIL** | PMID `32049012` is a real 2020 *Cell Reports* paper, but wrong author (`van Dierendonck`) & topic |
| `C08` | `gnomad_af` | **FAIL** | Claimed `afr` AF `0.00265` vs observed `0.049487` (**18.67× off**; diagnosed global-vs-`afr` comparator bug) |
| `C09` | `pdb_structure` | **FAIL** | PDB `6VXX` claimed X-ray `1.9 Å`; RCSB reports Cryo-EM (`EM`) at `2.8 Å` |
| `C10` | `clinvar_classification` | **FAIL** | `VCV000015333` (*HBB* p.Glu7Val) claimed `Uncertain significance`; ClinVar reports `Pathogenic` |
| `C11` | `arithmetic` | **FAIL** | Claimed Hardy-Weinberg `2p(1-p)` = `0.0495`; recomputed `0.0940815` (allele-vs-carrier factor-of-2 bug) |

Full generated audit report: [`examples/sample_audit_report.md`](examples/sample_audit_report.md).

---

## Author & License

Built by **Zachary A. Silver, M.D., Ph.D.** ([zachsilvermdphd.com](https://zachsilvermdphd.com) · [ORCID 0000-0001-7830-2912](https://orcid.org/0000-0001-7830-2912)).
Uses exclusively public biomedical APIs and classic textbook benchmark examples. MIT Licensed.
