"""Primary public biomedical database connectors (PubMed, ClinVar, gnomAD v4, Ensembl, RCSB PDB)."""
from __future__ import annotations

import time
from typing import Any

import requests

USER_AGENT = "bioverify/0.1.0 (https://github.com/infinityrising/bioverify)"
GNOMAD_GRAPHQL_URL = "https://gnomad.broadinstitute.org/api"
NCBI_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
ENSEMBL_LOOKUP_URL = "https://rest.ensembl.org/lookup/symbol/homo_sapiens/{symbol}"
RCSB_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"

GNOMAD_VARIANT_QUERY = """
query Variant($vid: String!) {
  variant(variantId: $vid, dataset: gnomad_r4) {
    variant_id
    exome { ac an populations { id ac an } }
    genome { ac an populations { id ac an } }
  }
}
"""


class PrimarySources:
    """Rate-polite, session-cached live client for primary public biomedical APIs."""

    def __init__(self, timeout: float = 15.0, ncbi_delay: float = 0.35) -> None:
        self.timeout = timeout
        self.ncbi_delay = ncbi_delay
        self._last_ncbi_ts = 0.0
        self._cache: dict[tuple[str, str], dict[str, Any] | None] = {}
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": USER_AGENT})

    def _throttle_ncbi(self) -> None:
        elapsed = time.monotonic() - self._last_ncbi_ts
        if elapsed < self.ncbi_delay:
            time.sleep(self.ncbi_delay - elapsed)
        self._last_ncbi_ts = time.monotonic()

    def fetch_pubmed(self, pmid: str) -> dict[str, Any] | None:
        key = ("pubmed", str(pmid).strip())
        if key in self._cache:
            return self._cache[key]
        self._throttle_ncbi()
        resp = self.session.get(
            NCBI_ESUMMARY_URL,
            params={"db": "pubmed", "id": key[1], "retmode": "json"},
            timeout=self.timeout,
        )
        resp.raise_for_status()
        rec = (resp.json().get("result") or {}).get(key[1])
        if not rec or rec.get("error"):
            self._cache[key] = None
            return None
        out = {
            "pmid": key[1],
            "title": str(rec.get("title") or "").strip(),
            "first_author": str(rec.get("sortfirstauthor") or "").strip(),
            "journal": str(rec.get("source") or "").strip(),
            "pubdate": str(rec.get("pubdate") or "").strip(),
            "url": f"https://pubmed.ncbi.nlm.nih.gov/{key[1]}/",
        }
        self._cache[key] = out
        return out

    def fetch_clinvar(self, variation_id: str) -> dict[str, Any] | None:
        vid = str(variation_id).strip().upper().removeprefix("VCV").lstrip("0") or "0"
        key = ("clinvar", vid)
        if key in self._cache:
            return self._cache[key]
        self._throttle_ncbi()
        resp = self.session.get(
            NCBI_ESUMMARY_URL,
            params={"db": "clinvar", "id": vid, "retmode": "json"},
            timeout=self.timeout,
        )
        resp.raise_for_status()
        rec = (resp.json().get("result") or {}).get(vid)
        if not rec or rec.get("error"):
            self._cache[key] = None
            return None
        gc = rec.get("germline_classification") or {}
        genes = [str(g.get("symbol")) for g in (rec.get("genes") or []) if g.get("symbol")]
        out = {
            "variation_id": vid,
            "title": str(rec.get("title") or "").strip(),
            "genes": genes,
            "clinical_significance": str(gc.get("description") or "").strip(),
            "review_status": str(gc.get("review_status") or "").strip(),
            "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{vid}/",
        }
        self._cache[key] = out
        return out

    def fetch_gnomad_v4(self, variant_id: str) -> dict[str, Any] | None:
        vid = str(variant_id).strip()
        key = ("gnomad_v4", vid)
        if key in self._cache:
            return self._cache[key]
        resp = self.session.post(
            GNOMAD_GRAPHQL_URL,
            json={"query": GNOMAD_VARIANT_QUERY, "variables": {"vid": vid}},
            timeout=self.timeout,
        )
        resp.raise_for_status()
        variant = ((resp.json().get("data") or {}).get("variant"))
        if not variant:
            self._cache[key] = None
            return None

        exome = variant.get("exome") or {}
        genome = variant.get("genome") or {}
        total_ac = int(exome.get("ac") or 0) + int(genome.get("ac") or 0)
        total_an = int(exome.get("an") or 0) + int(genome.get("an") or 0)

        pops_counts: dict[str, list[int]] = {}
        for block in (exome, genome):
            for pop in block.get("populations") or []:
                pid = str(pop.get("id") or "").lower()
                if not pid or "_" in pid:
                    # Keep top-level genetic ancestry groups (afr, nfe, sas, eas, amr, fin, asj, mid, remaining)
                    continue
                pops_counts.setdefault(pid, [0, 0])
                pops_counts[pid][0] += int(pop.get("ac") or 0)
                pops_counts[pid][1] += int(pop.get("an") or 0)

        populations = {
            pid: {
                "ac": ac,
                "an": an,
                "af": (ac / an) if an > 0 else 0.0,
            }
            for pid, (ac, an) in pops_counts.items()
            if an > 0
        }
        out = {
            "variant_id": variant.get("variant_id", vid),
            "dataset": "gnomad_r4",
            "global": {
                "ac": total_ac,
                "an": total_an,
                "af": (total_ac / total_an) if total_an > 0 else 0.0,
            },
            "populations": populations,
            "url": f"https://gnomad.broadinstitute.org/variant/{vid}?dataset=gnomad_r4",
        }
        self._cache[key] = out
        return out

    def fetch_ensembl_gene(self, symbol: str) -> dict[str, Any] | None:
        sym = str(symbol).strip().upper()
        key = ("ensembl", sym)
        if key in self._cache:
            return self._cache[key]
        resp = self.session.get(
            ENSEMBL_LOOKUP_URL.format(symbol=sym),
            params={"expand": 1},
            headers={"Accept": "application/json"},
            timeout=self.timeout,
        )
        if resp.status_code in (400, 404):
            self._cache[key] = None
            return None
        resp.raise_for_status()
        j = resp.json()
        out = {
            "symbol": str(j.get("display_name") or sym),
            "ensembl_id": str(j.get("id") or ""),
            "chromosome": str(j.get("seq_region_name") or ""),
            "start": j.get("start"),
            "end": j.get("end"),
            "canonical_transcript": str(j.get("canonical_transcript") or ""),
            "url": f"https://www.ensembl.org/Homo_sapiens/Gene/Summary?g={j.get('id', '')}",
        }
        self._cache[key] = out
        return out

    def fetch_pdb(self, pdb_id: str) -> dict[str, Any] | None:
        pid = str(pdb_id).strip().upper()
        key = ("pdb", pid)
        if key in self._cache:
            return self._cache[key]
        resp = self.session.get(RCSB_ENTRY_URL.format(pdb_id=pid), timeout=self.timeout)
        if resp.status_code == 404:
            self._cache[key] = None
            return None
        resp.raise_for_status()
        j = resp.json()
        info = j.get("rcsb_entry_info") or {}
        res_list = info.get("resolution_combined") or []
        out = {
            "pdb_id": pid,
            "title": str((j.get("struct") or {}).get("title") or "").strip(),
            "experimental_method": str(info.get("experimental_method") or "").strip(),
            "resolution_angstrom": float(res_list[0]) if res_list else None,
            "url": f"https://www.rcsb.org/structure/{pid}",
        }
        self._cache[key] = out
        return out
