"""Separate the candidates by what kind of evidence each one rests on.

This step adds nothing to the model and refits nothing. It reads the finished
search and ranking from disk and splits the proposals into three tiers that
must not be read as if they were the same claim:

  tier 1  evidence-supported   the perturbation was measured in CHO
  tier 2  model-predicted      the gene was never perturbed; the score is an
                               extrapolation and is reported as unvalidated
  tier 3  combinatorial        gene x gene programmes, with the evidence of
                               each component labelled separately

It also states, from the validation already on disk, whether extrapolation to
untested genes is defensible at all. The distinction the tiers exist to protect
is that validation on known perturbations is not discovery of untested ones.

Run:  python scripts/09_evidence_tiers.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import (CANDIDATES, FIGURES, PREDICTIONS,  # noqa: E402
                       VALIDATION, ensure_dirs)

PRIMARY_MOLECULE = 2
TOP_N = 20
CONTROL = 100.0          # the screen's control titre, in % of control
# A gene is only called a predicted improvement if the bootstrap interval
# clears the control, rather than merely having a point estimate above it.
Z = 1.96

SUPPORT = {
    "measured_knockout_in_cho_screen": "measured_perturbation",
    "model_prediction_from_knockout_screen": "model_extrapolation",
}


def support_label(tier: object) -> str:
    return SUPPORT.get(str(tier), "observational_only")


# ---------------------------------------------------------------------------
# tier 1 and tier 2: single genes
# ---------------------------------------------------------------------------

def single_gene_tiers(effects: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split the knockout candidates into measured and extrapolated genes.

    Only the repression direction is considered here. An activation has no
    measured counterpart anywhere in the screen, so it cannot enter either of
    these two tiers; those programmes stay in their own stratum.
    """
    ko = effects[(effects["molecule"] == PRIMARY_MOLECULE)
                 & (effects["direction"] == "down")].copy()
    ko["evidence_support"] = ko["evidence_tier"].map(support_label)

    measured = ko[ko["evidence_support"] == "measured_perturbation"].copy()
    measured["titer_percent_of_control"] = measured["measured_normalised_titer"]
    measured["validation_status"] = "measured_in_cho_crispr_screen"
    measured = measured.sort_values("titer_percent_of_control", ascending=False)

    predicted = ko[ko["evidence_support"] == "model_extrapolation"].copy()
    predicted["titer_percent_of_control"] = predicted["model_expected_titer"]
    predicted["validation_status"] = "unvalidated_model_extrapolation"
    # Lower bound of the bootstrap interval, so a wide interval cannot pass as
    # a confident improvement.
    predicted["titer_lower_95"] = (predicted["model_expected_titer"]
                                   - Z * predicted["expected_titer_sd"])
    predicted["exceeds_control"] = (
        predicted["model_expected_titer"] > CONTROL).astype(int)
    predicted["exceeds_control_with_95ci"] = (
        predicted["titer_lower_95"] > CONTROL).astype(int)
    predicted = predicted.sort_values("titer_percent_of_control", ascending=False)
    return measured, predicted


# ---------------------------------------------------------------------------
# tier 3: combinatorial programmes
# ---------------------------------------------------------------------------

def label_components(programs: pd.DataFrame) -> pd.DataFrame:
    """Attach a per-component evidence label and a programme-level tier."""
    grade_to_support = {3: "measured_perturbation", 2: "model_extrapolation",
                        1: "observational_only"}
    out = programs.copy()
    for side in ("A", "B"):
        out[f"component_{side}_support"] = (
            out[f"evidence_grade_{side}"].map(grade_to_support))
    best = out[["evidence_grade_A", "evidence_grade_B"]].max(axis=1)
    out["candidate_tier"] = np.select(
        [best == 3, best == 2],
        ["evidence_supported", "model_predicted"],
        default="observational_only")
    # An extrapolated component is never described as validated, whatever the
    # other component rests on.
    out["contains_extrapolated_component"] = (
        (out["component_A_support"] != "measured_perturbation")
        | (out["component_B_support"] != "measured_perturbation")).astype(int)
    out["validation_status"] = np.where(
        out["contains_extrapolated_component"] == 1,
        "partly_or_wholly_unvalidated_extrapolation",
        "both_components_measured_in_cho_screen")
    return out


def combinatorial_tiers(programs: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Top programmes of each kind, ranked only inside their own tier."""
    cols = ["candidate_tier", "validation_status", "molecule", "stratum",
            "gene_A", "direction_A", "component_A_support", "titer_effect_A",
            "gene_B", "direction_B", "component_B_support", "titer_effect_B",
            "contains_extrapolated_component",
            "objective_host_effect", "objective_product_support",
            "objective_viability", "objective_manufacturing_state",
            "composite_score", "pareto_optimal",
            "combined_effect_rank", "coexpression_abs", "product_support",
            "manufacturing_support", "n_components_with_state_evidence",
            "combined_collapse_risk", "effect_uncertainty_sd",
            "evidence_grade_A", "evidence_grade_B"]
    out = {}
    for tier, sub in programs.groupby("candidate_tier"):
        t = sub.nlargest(TOP_N, "composite_score")[cols].copy()
        t.insert(0, "rank_within_tier", range(1, len(t) + 1))
        out[tier] = t
    # Programmes that pair a measured gene with an untested one: the only place
    # in the project where a measured effect and an extrapolation are combined,
    # so they are listed on their own.
    mixed = programs[(programs["component_A_support"] == "measured_perturbation")
                     ^ (programs["component_B_support"] == "measured_perturbation")]
    if len(mixed):
        m = mixed.nlargest(TOP_N, "composite_score")[cols].copy()
        m.insert(0, "rank_within_tier", range(1, len(m) + 1))
        out["measured_plus_extrapolated"] = m
    return out


# ---------------------------------------------------------------------------
# figure
# ---------------------------------------------------------------------------

def figure(measured: pd.DataFrame, predicted: pd.DataFrame,
           comparison: dict, summary: dict) -> None:
    BLUE, ORANGE, GREY = "#2b6cb0", "#c05621", "#8a8f98"
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.4))

    ax = axes[0]
    bins = np.linspace(0, 230, 40)
    ax.hist(measured["titer_percent_of_control"].dropna(), bins=bins,
            color=BLUE, alpha=.8, label=f"measured (n={len(measured)})")
    ax.hist(predicted["titer_percent_of_control"].dropna(), bins=bins,
            color=ORANGE, alpha=.7, label=f"extrapolated (n={len(predicted)})")
    ax.axvline(CONTROL, color="k", ls="--", lw=1, label="control")
    ax.set_xlabel("titre (% of control), molecule 2")
    ax.set_ylabel("genes")
    ax.set_title("A  Measured effects span a range;\nextrapolations do not")
    ax.legend(fontsize=6.5, frameon=False)

    ax = axes[1]
    labels = ["observational\ninputs\n(can score\nuntested genes)",
              "measured\nperturbation\ninputs\n(cannot)"]
    vals = [comparison["observational_inputs"]["spearman_molecule2"],
            comparison["perturbation_inputs"]["spearman"]]
    ax.bar(labels, vals, color=[ORANGE, BLUE], width=.6)
    ax.axhline(0, color="k", lw=.8)
    for x, v in enumerate(vals):
        ax.text(x, v + .015, f"{v:+.3f}", ha="center", fontsize=8,
                fontweight="bold")
    ax.set_ylabel(r"Spearman $\rho$ vs measured effect")
    ax.set_ylim(-.05, .45)
    ax.set_title("B  Only the formulation that needs\na measurement works")

    ax = axes[2]
    ax.axis("off")
    n_pred = summary["tier2_model_predicted"]["n_genes"]
    txt = (
        "Extrapolation to untested genes\n\n"
        f"genes with no measured perturbation: {n_pred}\n"
        f"point estimate above control: "
        f"{summary['tier2_model_predicted']['n_exceeding_control']}\n"
        f"above control with 95% interval: "
        f"{summary['tier2_model_predicted']['n_exceeding_control_with_95ci']}\n\n"
        "The formulation that transfers\n"
        "(B, right) takes a measured effect as\n"
        "its input, so it cannot be applied to\n"
        "a gene nobody has perturbed.\n\n"
        "Validation on known perturbations\n"
        "is not discovery of untested ones.")
    ax.text(0, 1, txt, va="top", ha="left", fontsize=8, family="monospace",
            color="#1a1a1a")
    ax.set_title("C  What the tiers mean", loc="left")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES / f"fig08_evidence_tiers.{ext}", bbox_inches="tight")
    plt.close(fig)
    print("  figures/fig08_evidence_tiers.png / .pdf")


def main() -> None:
    ensure_dirs()
    effects = pd.read_csv(PREDICTIONS / "gene_direction_effects.csv")
    programs = pd.read_csv(CANDIDATES / "all_candidate_programs.csv")
    shortlist = pd.read_csv(CANDIDATES / "top20_candidates.csv")
    comparison = json.loads(
        (VALIDATION / "formulation_comparison.json").read_text(encoding="utf-8"))

    # ---- tiers 1 and 2 ----
    measured, predicted = single_gene_tiers(effects)
    keep = ["symbol", "direction", "evidence_support", "validation_status",
            "titer_percent_of_control", "expected_titer_sd", "p_collapse",
            "product_support", "secretory_support", "proliferation_shift",
            "has_measured_product_quality", "selection_reasons", "description"]
    m1 = measured.copy()
    m1.insert(0, "rank_within_tier", range(1, len(m1) + 1))
    m1[["rank_within_tier"] + keep].round(6).to_csv(
        CANDIDATES / "tier1_evidence_supported_genes.csv", index=False)

    p2 = predicted.copy()
    p2.insert(0, "rank_within_tier", range(1, len(p2) + 1))
    p2[["rank_within_tier"] + keep + ["titer_lower_95", "exceeds_control",
                                      "exceeds_control_with_95ci"]].round(6).to_csv(
        CANDIDATES / "tier2_model_predicted_genes.csv", index=False)

    print(f"tier 1  measured perturbations:      {len(measured):>4} genes, "
          f"{int((measured['titer_percent_of_control'] > CONTROL).sum())} above control")
    print(f"tier 2  model extrapolations:        {len(predicted):>4} genes, "
          f"{int(predicted['exceeds_control'].sum())} above control "
          f"({int(predicted['exceeds_control_with_95ci'].sum())} with a 95% interval "
          f"clear of control)")

    # ---- tier 3 ----
    labelled = label_components(programs)
    tiers = combinatorial_tiers(labelled)
    for name, table in tiers.items():
        table.round(6).to_csv(
            CANDIDATES / f"tier3_combinatorial_{name}.csv", index=False)
        print(f"tier 3  {name:34s} {len(table)} programmes written")

    # The finished shortlist is kept exactly as validated, with its tier made
    # explicit rather than re-ranked.
    key = ["gene_A", "direction_A", "gene_B", "direction_B"]
    short = shortlist.merge(
        labelled[key + ["candidate_tier", "component_A_support",
                        "component_B_support", "validation_status",
                        "contains_extrapolated_component"]],
        on=key, how="left")
    short.round(6).to_csv(
        CANDIDATES / "top20_candidates_tier_labelled.csv", index=False)
    frac_measured = float((short["candidate_tier"] == "evidence_supported").mean())
    print(f"\nfinished shortlist: {frac_measured:.0%} evidence-supported "
          f"(unchanged, relabelled only)")

    # ---- the defensibility statement ----
    n_ci = int(predicted["exceeds_control_with_95ci"].sum())
    defensible = bool(n_ci > 0
                      and comparison["observational_inputs"]["p_value_molecule2"] < 0.05)
    summary = {
        "tier1_evidence_supported": {
            "n_genes": int(len(measured)),
            "n_above_control": int((measured["titer_percent_of_control"]
                                    > CONTROL).sum()),
            "best_gene": str(measured["symbol"].iloc[0]),
            "best_titer_percent_of_control": float(
                measured["titer_percent_of_control"].iloc[0]),
            "evidence": "directly measured arrayed CRISPR knockout in CHO",
        },
        "tier2_model_predicted": {
            "n_genes": int(len(predicted)),
            "n_exceeding_control": int(predicted["exceeds_control"].sum()),
            "n_exceeding_control_with_95ci": n_ci,
            "max_predicted_titer_percent_of_control": float(
                predicted["titer_percent_of_control"].max()),
            "median_predicted_titer_percent_of_control": float(
                predicted["titer_percent_of_control"].median()),
            "validation_status": "unvalidated_model_extrapolation",
        },
        "tier3_combinatorial": {
            name: int(len(t)) for name, t in tiers.items()
        },
        "finished_shortlist": {
            "file": "top20_candidates.csv",
            "fraction_evidence_supported": frac_measured,
            "note": ("retained exactly as validated; the tier-labelled copy "
                     "adds columns only"),
        },
        "extrapolation_to_untested_genes_defensible": defensible,
        "why": (
            "The formulation that transfers across product contexts takes a "
            "measured knockout effect as its input (Spearman +0.348, "
            "p=1.2e-6, precision@10=0.50, Myc recovered at rank 1 of 185). "
            "That input does not exist for a gene nobody has perturbed, so "
            "that model cannot score one. The only formulation that can score "
            "an untested gene uses observational expression features, and it "
            "does not predict measured perturbation effects (Spearman +0.012, "
            "p=0.87, precision@10=0.00). Its extrapolations are also "
            f"compressed towards the mean: {int(predicted['exceeds_control'].sum())} "
            f"of {len(predicted)} untested genes have a point estimate above "
            f"control and {n_ci} have a 95% interval clear of it. Tier 2 is "
            "therefore reported as an unvalidated ranking, not as discovery, "
            "and the shortlist is not padded with it."),
    }
    (CANDIDATES / "candidate_tiers_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nextrapolation to untested genes defensible: {defensible}")

    figure(measured, predicted, comparison, summary)


if __name__ == "__main__":
    main()
