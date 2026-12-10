"""Survey public CHO datasets that could extend the framework, and record it.

An earlier version of this project's documentation said that a model linking a
genetic perturbation to CHO cellular state could not be built because no such
measurements existed. That claim was true of this repository and wrong about
the public record: GEO holds CHO datasets in which a gene is knocked down or
knocked out and the transcriptome is then sequenced.

This script re-runs that search against NCBI GEO and writes what it finds, so
the survey is reproducible and every accession can be checked rather than
taken on trust. Each entry below was confirmed to exist at NCBI with the
organism, sample count and description recorded here; nothing is quoted from a
search engine summary.

The survey is a feasibility assessment, not an integration: none of these
datasets is downloaded or used by the pipeline. Whether any should be is a
separate decision, recorded in DECISIONS.md.

Run:  python scripts/17_public_dataset_survey.py
"""
from __future__ import annotations

import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import METADATA, ensure_dirs  # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

# Accessions found by the GEO queries recorded in SEARCH_TERMS and then
# inspected individually. "layer" names the part of the intended chain the
# dataset could serve.
CANDIDATES = [
    ("GSE217637", "perturbation=no; state=fed-batch growth->production",
     "IN USE: cell-state features, k-NN similarity, redundancy prior"),
    ("GSE326386", "perturbation=no; state=high vs low producer clones",
     "IN USE: pool selection, up-direction estimates"),
    ("GSE221308", "perturbation=YES (Xbp1 siRNA knockdown); state=transcriptome",
     "CANDIDATE: independent perturbation->cell-state benchmark; Xbp1 is the "
     "gene of the Week 2 design"),
    ("GSE144624", "perturbation=YES (multiplex secretome gene knockouts); "
     "state=transcriptome; product=purity",
     "CANDIDATE: a second perturbation->product-quality point beyond Myc"),
    ("GSE30321", "perturbation=no; state=121 CHO cultures, producers and "
     "non-producers, many scales",
     "CANDIDATE, HIGHEST VALUE: 295 arrays would give the k-NN a far better "
     "similarity metric than 35 fed-batch samples"),
    ("GSE157729", "perturbation=no; state=secretory-pathway bottlenecks for "
     "difficult-to-express proteins",
     "CANDIDATE: directly about the DTE problem this project targets"),
    ("GSE232813", "perturbation=no; state=ammonia/lactate/osmolality stress",
     "CANDIDATE: the metabolic/stress layer, currently absent entirely"),
    ("GSE140671", "perturbation=no; state=growth and IgG productivity",
     "CANDIDATE: growth, currently descriptive only"),
    ("GSE72945", "perturbation=no; state=high/low/non-producers, biphasic "
     "fed-batch (non-coding RNA)",
     "CANDIDATE: producer state; note it profiles miRNA, not mRNA"),
    ("GSE79512", "perturbation=YES (mRNA depletion); state=ribosome profiling; "
     "phenotype=growth and titre",
     "CANDIDATE: perturbation->growth+titre, one target gene"),
]

SEARCH_TERMS = [
    '"Cricetulus griseus"[Organism] AND CRISPR',
    '"Cricetulus griseus"[Organism] AND (knockout OR knockdown OR siRNA OR overexpression)',
    '"Cricetulus griseus"[Organism] AND (productivity OR titer OR producer)',
    '"Cricetulus griseus"[Organism] AND (unfolded protein response OR "ER stress" OR secretory)',
]


def summary(acc: str) -> dict:
    """Confirm an accession exists and read its record from NCBI."""
    u = EUTILS + "esearch.fcgi?db=gds&term=" + urllib.parse.quote(f"{acc}[Accession]")
    ids = [x.text for x in ET.fromstring(
        urllib.request.urlopen(u, timeout=60).read()).iter("Id")]
    if not ids:
        return {"verified": False}
    s = ET.fromstring(urllib.request.urlopen(
        EUTILS + "esummary.fcgi?db=gds&id=" + ids[0], timeout=60).read())
    d = {it.get("Name"): (it.text or "") for it in s.iter("Item")
         if it.get("Name") in ("title", "summary", "taxon", "n_samples", "gdsType")}
    d["verified"] = True
    return d


def main() -> None:
    ensure_dirs()
    rows = []
    for acc, content, role in CANDIDATES:
        d = summary(acc)
        time.sleep(0.4)
        rows.append({
            "accession": acc,
            "verified_at_ncbi": d.get("verified", False),
            "organism": d.get("taxon", ""),
            "n_samples": d.get("n_samples", ""),
            "assay_type": d.get("gdsType", ""),
            "title": d.get("title", ""),
            "perturbational_or_observational": (
                "PERTURBATIONAL" if "perturbation=YES" in content
                else "OBSERVATIONAL"),
            "biological_content": content,
            "status_and_potential_role": role,
            "currently_used": role.startswith("IN USE"),
            "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}",
        })
        print(f"  {acc} verified={d.get('verified')} n={d.get('n_samples','?'):>3} "
              f"{d.get('taxon','')[:28]}")

    df = pd.DataFrame(rows)
    df.to_csv(METADATA / "public_dataset_survey.csv", index=False)
    (METADATA / "public_dataset_search_terms.txt").write_text(
        "GEO queries used (db=gds), re-runnable at any time:\n\n"
        + "\n".join(SEARCH_TERMS) + "\n", encoding="utf-8")

    n_pert = int((df["perturbational_or_observational"] == "PERTURBATIONAL").sum())
    print(f"\n{len(df)} datasets recorded; all verified: {bool(df['verified_at_ncbi'].all())}")
    print(f"perturbational: {n_pert}   observational: {len(df) - n_pert}   "
          f"currently used: {int(df['currently_used'].sum())}")
    print("wrote data/metadata/public_dataset_survey.csv")


if __name__ == "__main__":
    main()
