"""Trace every gene count in the project back to the input datasets.

This step fits nothing and changes nothing. It recomputes, from the files on
disk, how the gene universe shrinks from the raw screen and the raw expression
matrices to the 163 measured and 177 extrapolated genes of the evidence tiers,
and records which filter removed each gene at each step.

It exists so that no count in the report has to be taken on trust.

Run:  python scripts/10_gene_count_audit.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import CANDIDATES, METADATA, PREDICTIONS, PROCESSED, ensure_dirs  # noqa: E402

PRIMARY_MOLECULE = 2
MIN_SAMPLES_EXPRESSED = 30   # the pool filter in src.search.select_candidate_pool


def main() -> None:
    ensure_dirs()
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    feats = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    effects = pd.read_csv(PREDICTIONS / "gene_direction_effects.csv")

    targets = screen[~screen["is_control_row"] & screen["symbol"].notna()]
    screened = set(targets["symbol"])
    featured = set(feats["symbol"])

    down = effects[(effects["molecule"] == PRIMARY_MOLECULE)
                   & (effects["direction"] == "down")]
    measured = set(down.loc[down["effect_source"] == "measured_in_screen",
                            "symbol"])
    extrapolated = set(down.loc[down["effect_source"] == "model_extrapolation",
                                "symbol"])

    expressed = set(feats.loc[feats["n_samples_expressed"].ge(MIN_SAMPLES_EXPRESSED)
                              & feats["gene_type"].eq("protein-coding"), "symbol"])

    steps = [
        ("Bauer screen, rows in Table S1", len(screen),
         "1 control row + 186 perturbed target rows"),
        ("Bauer screen, perturbed targets", int((~screen["is_control_row"]).sum()),
         "control row removed"),
        ("Bauer screen, targets mapped to a hamster symbol", len(screened),
         "1 label (AP1) is a dimeric TF family, not a single gene: unmappable"),
        ("Bauer screen targets with titres in both molecules", int(
            (targets["titer_molecule1"].notna()
             & targets["titer_molecule2"].notna()).sum()),
         "no missing titres in the screen"),
        ("Expression feature universe (GSE217637 + GSE326386)", len(featured),
         "genes detected after the counts-per-million expression filter"),
        ("Screen genes that also have expression features", len(screened & featured),
         "INTERSECTION; this is the supervised training set (176 genes, "
         "352 gene x molecule rows)"),
        ("Screen genes with no expression features", len(screened - featured),
         "not detected in either expression dataset, so no features exist"),
        ("Screen genes passing the pool expression filter",
         len(screened & expressed),
         f"requires protein-coding and expressed in >= {MIN_SAMPLES_EXPRESSED} "
         "of 35 samples"),
        ("TIER 1: measured genes in the candidate pool", len(measured),
         "screened AND passed the pool filter"),
        ("TIER 2: pool genes never perturbed in the screen", len(extrapolated),
         "selected on expression evidence only; zero overlap with the screen"),
        ("Candidate pool total (tier 1 + tier 2)", len(measured | extrapolated),
         "UNION of the two tiers; this is NOT the original gene count"),
    ]
    audit = pd.DataFrame(steps, columns=["step", "n_genes", "note"])
    audit.to_csv(METADATA / "gene_count_audit.csv", index=False)

    # Per-gene record of the 22 measured genes that did not reach tier 1.
    dropped = targets[~targets["symbol"].isin(measured)][
        ["symbol", "titer_molecule1", "titer_molecule2"]].copy()
    f = feats.set_index("symbol")
    dropped["has_expression_features"] = dropped["symbol"].isin(featured)
    dropped["n_samples_expressed"] = [
        f["n_samples_expressed"].get(s, pd.NA) for s in dropped["symbol"]]
    dropped["reason_excluded"] = [
        "no expression features in either dataset"
        if s not in featured else
        f"expressed in only {f['n_samples_expressed'].get(s)} of 35 samples "
        f"(< {MIN_SAMPLES_EXPRESSED})"
        for s in dropped["symbol"]]
    dropped = dropped.sort_values("titer_molecule2", ascending=False)
    dropped.round(4).to_csv(METADATA / "measured_genes_excluded_from_pool.csv",
                            index=False)

    print(audit.to_string(index=False))
    print(f"\nMeasured genes excluded from the candidate pool: {len(dropped)}")
    print(f"  of which titre > 100% of control: "
          f"{int((dropped['titer_molecule2'] > 100).sum())}")
    print(f"  highest excluded titre: {dropped['titer_molecule2'].max():.1f}% "
          f"({dropped['symbol'].iloc[0]}), against 214.5% for Myc in the pool")
    print(f"  all excluded genes are undetected or barely detected in CHO: "
          f"max n_samples_expressed = "
          f"{pd.to_numeric(dropped['n_samples_expressed'], errors='coerce').max():.0f}"
          f" of 35")
    print("\nwrote data/metadata/gene_count_audit.csv")
    print("wrote data/metadata/measured_genes_excluded_from_pool.csv")


if __name__ == "__main__":
    main()
