"""Focused check of the bispecific-specific product-quality layer.

The question put to this step was narrow: is there additional public data on
bispecific assembly, correct pairing, mispairing, aggregation, purity,
glycosylation, charge variants, stability, self-association or polyreactivity
that can be integrated today?

The search was deliberately brief and its outcome is recorded in
data/metadata/bispecific_product_data_check.csv. The short answer is that the
release already in this project is the relevant one, and that it contains a
format-specific assembly measurement the pipeline had been underusing.

That measurement is intact-mass-spectrometry purity: the percentage of the
expressed material that is the intended bispecific species rather than a
mispaired or partially assembled one. It is reported for the 160 bispecifics
and for none of the 71 monospecific parents, which makes sense -- a
monospecific IgG has no wrong pairing to make -- and which has a consequence
for how it may be used. An attribute measured in only one cohort cannot enter
the monospecific-versus-bispecific format comparison that sets the trade-off
weight lambda, because there is nothing to compare it against. It can, and
should, be used within the bispecific cohort, which is the cohort this project
is actually about.

This script does three things:

  1. Confirms, from the data, which attributes exist for which cohort, so no
     bispecific-only attribute leaks into the format comparison.
  2. Quantifies the measured assembly burden across the 160-member library.
  3. Tests whether assembly is a distinct axis or is already captured by the
     aggregation, hydrophobicity, self-association and stability attributes
     the ranking already carries. If it were redundant, adding it would be
     decoration; if it is not, the project has been missing the one attribute
     most specific to the format it targets.

Nothing here perturbs a CHO gene, and nothing here is a cell-line
measurement. This layer describes the product, and it enters the ranking as a
preference over product properties, never as evidence that a host-gene change
causes a product outcome.

Run:  python scripts/19_bispecific_assembly_check.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import METADATA, PROCESSED, VALIDATION, ensure_dirs  # noqa: E402
from src.product_objective import split_formats  # noqa: E402

# The measured assembly attribute, and the attributes the ranking already
# carries that it might be redundant with.
ASSEMBLY = "purity_pct"            # intact-MS % intended bispecific species
ALREADY_CARRIED = ["sehplc_pct_mono", "production_purity_sechplc_pct",
                   "production_purity_sdspage_pct", "acsins_delta_Lmax",
                   "hihplc_normretentiontime", "hachplc_retentiontime",
                   "thermostability_tm1", "thermostability_tonset",
                   "pr_score_norm", "bvp_score_norm",
                   "production_amount_mg", "production_concentration_mg_ml"]

# Outcome of the focused external search, so the decision is auditable and the
# limitation is stated rather than implied. Each row is a source that was
# checked, what it holds, and why it is or is not integrable today.
EXTERNAL_CHECK = [
    {
        "source": "GDPa4 (Ginkgo Datapoints) bispecific developability release",
        "format_specificity": "BISPECIFIC-SPECIFIC",
        "attributes_measured": "intact-MS purity (correct bispecific species), "
                               "SEC %monomer, SDS-PAGE and SEC-HPLC purity, "
                               "AC-SINS self-association, HIC hydrophobicity, "
                               "HAC charge, SMAC colloidal stability, "
                               "polyreactivity, BVP, nanoDSF Tm1/Tm2/Tonset, "
                               "yield and concentration",
        "n_molecules": "160 bispecifics + 71 monospecific parents",
        "integrable_today": "YES - already downloaded and in use",
        "decision": "RETAINED as the bispecific product layer; intact-MS "
                    "purity now used within the bispecific cohort",
    },
    {
        "source": "GDPa1 / AbDev public antibody developability sets",
        "format_specificity": "MONOSPECIFIC",
        "attributes_measured": "aggregation, hydrophobicity, thermostability, "
                               "polyreactivity for clinical-stage IgGs",
        "n_molecules": "246 antibodies (plus a blinded 80-member test set)",
        "integrable_today": "NO",
        "decision": "EXCLUDED - monospecific only; GDPa4 already contains the "
                    "71 monospecific parents needed for the format "
                    "comparison, and these molecules add no bispecific "
                    "assembly information",
    },
    {
        "source": "Bauer et al. 2022 Table S5 (control vs Myc knockout)",
        "format_specificity": "PRODUCT QUALITY UNDER A REAL CHO PERTURBATION",
        "attributes_measured": "glycan and product-quality attributes",
        "n_molecules": "paired control / Myc-KO material",
        "integrable_today": "YES - already in use",
        "decision": "RETAINED as the only measured perturbation -> product "
                    "quality evidence in the project",
    },
    {
        "source": "Published mispairing characterisation methods for "
                  "asymmetric bispecifics",
        "format_specificity": "BISPECIFIC-SPECIFIC",
        "attributes_measured": "analytical methodology for detecting chain "
                               "mispairing",
        "n_molecules": "n/a - method papers, no deposited library",
        "integrable_today": "NO",
        "decision": "EXCLUDED - no deposited dataset to join; GDPa4 intact-MS "
                    "purity is the measured version of the same quantity",
    },
    {
        "source": "GSE144624 (multiplex CHO secretome knockouts, Rituximab)",
        "format_specificity": "MONOSPECIFIC mAb",
        "attributes_measured": "host-cell protein reduction, productivity, "
                               "growth, purity after protein A and IEX",
        "n_molecules": "2 knockout genotypes with RNA-seq",
        "integrable_today": "NO",
        "decision": "EXCLUDED from the product layer - the product is a "
                    "monospecific mAb, so its purity says nothing about "
                    "bispecific chain pairing. Retained only as an "
                    "independent multi-gene programme benchmark.",
    },
]


def cohort_coverage(quality: pd.DataFrame) -> pd.DataFrame:
    """Which attributes exist in which cohort.

    This is the guard that keeps a bispecific-only attribute out of the
    format comparison: an attribute with no monospecific measurements cannot
    produce a format penalty, and pretending otherwise would invent a
    comparison.
    """
    bis, mono = split_formats(quality)
    rows = []
    for col in [ASSEMBLY] + ALREADY_CARRIED:
        if col not in quality.columns:
            continue
        nb, nm = int(bis[col].notna().sum()), int(mono[col].notna().sum())
        rows.append({
            "attribute": col,
            "n_bispecific_measured": nb,
            "n_monospecific_measured": nm,
            "cohort": ("bispecific_only" if nm == 0 else
                       "both_formats" if nb > 0 else "monospecific_only"),
            "usable_for_format_comparison": nm > 0 and nb > 0,
            "usable_within_bispecific_cohort": nb > 0,
        })
    return pd.DataFrame(rows)


def assembly_burden(bis: pd.DataFrame) -> dict:
    """How much of the expressed material is the intended species."""
    v = bis[ASSEMBLY].dropna()
    return {
        "attribute": ASSEMBLY,
        "meaning": "percent of expressed material that is the intended "
                   "bispecific species, by intact mass spectrometry",
        "n_measured": int(len(v)),
        "n_in_library": int(len(bis)),
        "median_pct_correct": float(v.median()),
        "mean_pct_correct": float(v.mean()),
        "min_pct_correct": float(v.min()),
        "max_pct_correct": float(v.max()),
        "iqr_pct_correct": [float(v.quantile(0.25)), float(v.quantile(0.75))],
        "n_below_50_pct_correct": int((v < 50).sum()),
        "n_below_25_pct_correct": int((v < 25).sum()),
        "median_pct_misassembled": float(100.0 - v.median()),
    }


def redundancy(bis: pd.DataFrame) -> pd.DataFrame:
    """Is measured assembly already captured by what the ranking carries?

    Spearman is used because these assays are on unrelated scales and only
    the monotone relationship matters. A high absolute correlation would mean
    the assembly attribute adds nothing; a low one means the project has been
    ranking on axes that do not see mispairing.
    """
    rows = []
    a = bis[ASSEMBLY]
    for col in ALREADY_CARRIED:
        if col not in bis.columns:
            continue
        ok = a.notna() & bis[col].notna()
        if ok.sum() < 20:
            continue
        rho, p = spearmanr(a[ok], bis.loc[ok, col])
        rows.append({
            "already_carried_attribute": col,
            "n_pairs": int(ok.sum()),
            "spearman_with_measured_assembly": float(rho),
            "p_value": float(p),
            "shared_variance_pct": float(100.0 * rho ** 2),
        })
    return pd.DataFrame(rows).sort_values(
        "spearman_with_measured_assembly",
        key=lambda s: s.abs(), ascending=False)


def main() -> None:
    ensure_dirs()
    quality = pd.read_csv(PROCESSED / "gdpa4_product_quality.csv")
    bis, mono = split_formats(quality)
    print(f"GDPa4: {len(bis)} bispecifics, {len(mono)} monospecific parents")

    cov = cohort_coverage(quality)
    cov.to_csv(VALIDATION / "gdpa4_attribute_cohort_coverage.csv", index=False)
    bis_only = cov[cov["cohort"] == "bispecific_only"]["attribute"].tolist()
    print(f"\nbispecific-only attributes (excluded from the format "
          f"comparison): {bis_only}")

    burden = assembly_burden(bis)
    print(f"\nmeasured assembly across the library "
          f"({burden['n_measured']} of {burden['n_in_library']} measured):")
    print(f"  median correctly assembled : "
          f"{burden['median_pct_correct']:.1f}%")
    print(f"  range                      : "
          f"{burden['min_pct_correct']:.1f}% - {burden['max_pct_correct']:.1f}%")
    print(f"  below 50% correct          : "
          f"{burden['n_below_50_pct_correct']} molecules")
    print(f"  -> median misassembled     : "
          f"{burden['median_pct_misassembled']:.1f}% of expressed material")

    red = redundancy(bis)
    red.to_csv(VALIDATION / "bispecific_assembly_redundancy.csv", index=False)
    print("\nis measured assembly already captured by a carried attribute?")
    for _, r in red.iterrows():
        print(f"  {r['already_carried_attribute']:34s} "
              f"rho={r['spearman_with_measured_assembly']:+.3f} "
              f"p={r['p_value']:.2g}  "
              f"shared variance {r['shared_variance_pct']:.1f}%")
    strongest = float(red["spearman_with_measured_assembly"].abs().max())
    distinct = strongest < 0.5
    print(f"\n  strongest |rho| = {strongest:.3f} -> assembly is "
          f"{'a DISTINCT axis' if distinct else 'largely REDUNDANT'}")

    pd.DataFrame(EXTERNAL_CHECK).to_csv(
        METADATA / "bispecific_product_data_check.csv", index=False)

    (VALIDATION / "bispecific_assembly_check.json").write_text(json.dumps({
        "question": "Is there additional public bispecific-specific "
                    "product-quality data that can be integrated today?",
        "answer": "No new dataset was integrated. The release already in the "
                  "project is the relevant one, and it contains a "
                  "format-specific assembly measurement that was being "
                  "underused.",
        "n_bispecific": int(len(bis)),
        "n_monospecific_parents": int(len(mono)),
        "bispecific_only_attributes": bis_only,
        "format_comparison_guard": "an attribute with zero monospecific "
                                   "measurements cannot produce a format "
                                   "penalty and is excluded from lambda",
        "measured_assembly_burden": burden,
        "assembly_is_distinct_axis": bool(distinct),
        "strongest_abs_spearman_with_carried_attributes": strongest,
        "attributes_NOT_available_anywhere_in_this_project": [
            "glycosylation profile of the bispecific (measured only for the "
            "Myc knockout, on different molecules)",
            "charge-variant distribution by capillary isoelectric focusing",
            "chain-pairing stoichiometry resolved per mispaired species",
            "any of the above measured as a function of a CHO host-gene "
            "perturbation",
        ],
        "limitation": "No dataset anywhere in this project measures a "
                      "bispecific product-quality attribute as a function of "
                      "a CHO host-gene perturbation. The product layer is "
                      "therefore a preference over product properties, not a "
                      "predicted consequence of a genetic change. The single "
                      "exception is the Myc knockout, whose measured quality "
                      "attributes are on different molecules.",
        "external_sources_checked": len(EXTERNAL_CHECK),
    }, indent=2), encoding="utf-8")

    print("\nwrote results/validation/gdpa4_attribute_cohort_coverage.csv")
    print("wrote results/validation/bispecific_assembly_redundancy.csv")
    print("wrote results/validation/bispecific_assembly_check.json")
    print("wrote data/metadata/bispecific_product_data_check.csv")


if __name__ == "__main__":
    main()
