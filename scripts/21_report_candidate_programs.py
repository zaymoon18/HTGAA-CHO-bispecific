"""Write out the actual candidate programmes, with their evidence, one per row.

"230,520 programmes were evaluated" is not a result anybody can act on or
argue with. This script turns the search back into the thing it was meant to
produce: named gene pairs, each with a direction, a rank, its objective
scores, and -- for every component separately -- whether a human being has
ever perturbed that gene in CHO or whether a model guessed.

Six evidence combinations are possible, and all six occur. They are reported
separately rather than mixed, because they are not interchangeable:

  MEAS+MEAS   both genes knocked out in the arrayed screen; both titres observed
  MEAS+PRED   one observed, one extrapolated by the k-NN from its neighbours
  PRED+PRED   neither gene has ever been perturbed; both effects extrapolated
  MEAS+OBS    one observed knockout, one gene to activate on association only
  PRED+OBS    one extrapolated knockout, one activation on association only
  OBS+OBS     neither direction has any perturbation evidence at all

A note on language, applied throughout the output. The screen perturbed one
gene at a time, so it contains no measured interaction. These pairs are
combined additively with a co-expression redundancy prior. Nothing here is
synergy and nothing here is epistasis: no interaction term was fitted and none
could be, so the files say "candidate combinatorial genetic programme" and
carry a column stating that the combination rule is an assumption.

Every number written here is read back from the final ranking and checked
against it, so this table cannot drift from the files the rest of the project
reports.

Run:  python scripts/21_report_candidate_programs.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import CANDIDATES, PREDICTIONS, PROCESSED, ensure_dirs  # noqa: E402

PRIMARY = 2
TOP_PER_COMBINATION = 5
TIER_SHORT = {
    "measured_knockout_in_cho_screen": "MEAS",
    "model_prediction_from_knockout_screen": "PRED",
    "observational_transcriptomic_association": "OBS",
}
STATUS = {
    "MEAS": "experimentally measured",
    "PRED": "model-predicted",
    "OBS": "observational association only",
}
COMBINATION_MEANING = {
    "MEAS+MEAS": "Both knockouts were performed and both titres observed. "
                 "The strongest evidential footing available.",
    "MEAS+PRED": "One knockout observed; the partner's effect extrapolated "
                 "by the k-NN from its measured neighbours.",
    "PRED+PRED": "Neither gene has ever been perturbed in CHO. Both effects "
                 "are extrapolations and the project reports extrapolation "
                 "to untested genes as NOT defensible.",
    "MEAS+OBS": "One observed knockout plus a gene to activate, supported "
                "only by association in unperturbed transcriptomes.",
    "OBS+PRED": "One extrapolated knockout plus an activation supported only "
                "by association.",
    "OBS+OBS": "Neither direction has perturbation evidence. Reported for "
               "completeness; never in the headline shortlist.",
}


def main() -> None:
    ensure_dirs()
    programs = pd.read_csv(CANDIDATES / "all_candidate_programs.csv")
    effects = pd.read_csv(PREDICTIONS / "gene_direction_effects.csv")
    eff = effects[effects["molecule"] == PRIMARY].set_index(
        ["symbol", "direction"])
    desc = (pd.read_csv(PROCESSED / "cho_gene_features.csv")[
        ["symbol", "description"]].drop_duplicates("symbol")
        .set_index("symbol")["description"])

    def look(col):
        a = [eff.at[(g, d), col] for g, d in
             zip(programs["gene_A"], programs["direction_A"])]
        b = [eff.at[(g, d), col] for g, d in
             zip(programs["gene_B"], programs["direction_B"])]
        return np.array(a), np.array(b)

    tA, tB = look("evidence_tier")
    programs["tier_A"] = [TIER_SHORT[t] for t in tA]
    programs["tier_B"] = [TIER_SHORT[t] for t in tB]
    programs["evidence_tier_A"] = tA
    programs["evidence_tier_B"] = tB
    programs["status_A"] = [STATUS[t] for t in programs["tier_A"]]
    programs["status_B"] = [STATUS[t] for t in programs["tier_B"]]
    programs["evidence_combination"] = [
        "+".join(sorted([a, b]))
        for a, b in zip(programs["tier_A"], programs["tier_B"])]
    mA, mB = look("measured_normalised_titer")
    programs["measured_titer_A_pct_of_control"] = mA
    programs["measured_titer_B_pct_of_control"] = mB
    pA, pB = look("expected_normalised_titer")
    programs["expected_titer_A_pct_of_control"] = pA
    programs["expected_titer_B_pct_of_control"] = pB

    # Rank within stratum, because the project never ranks a repression
    # programme against an activation one: the screen could not measure the
    # risk of forcing a gene up, so unknown risk would score as no risk.
    programs["rank_within_stratum"] = (
        programs.groupby("stratum")["composite_score"]
        .rank(ascending=False, method="min").astype(int))

    # Rank within the pool the headline shortlist is drawn from: perturbation
    # grounded, and the grounded component not predicted to lose titre.
    grounded = programs["stratum"] != "activate_activate"
    down_eff = np.where(programs["direction_A"].eq("down"),
                        programs["titer_effect_A"], programs["titer_effect_B"])
    eligible = grounded & (np.nan_to_num(down_eff, nan=-1.0) >= 0)
    programs["in_shortlist_eligible_pool"] = eligible.astype(int)
    programs["rank_in_eligible_pool"] = np.nan
    programs.loc[eligible, "rank_in_eligible_pool"] = (
        programs.loc[eligible, "composite_score"]
        .rank(ascending=False, method="min"))

    # ---- the table ----
    cols = ["evidence_combination", "stratum",
            "gene_A", "direction_A", "tier_A", "status_A",
            "measured_titer_A_pct_of_control",
            "expected_titer_A_pct_of_control", "titer_effect_A",
            "gene_B", "direction_B", "tier_B", "status_B",
            "measured_titer_B_pct_of_control",
            "expected_titer_B_pct_of_control", "titer_effect_B",
            "rank_within_stratum", "rank_in_eligible_pool",
            "in_shortlist_eligible_pool", "composite_score",
            "objective_host_effect", "objective_manufacturing_state",
            "objective_product_support", "objective_viability",
            "combined_collapse_risk", "effect_uncertainty_sd",
            "coexpression_abs", "additive_effect_rank",
            "redundancy_adjustment", "min_evidence_grade",
            "n_components_with_state_evidence",
            "n_components_with_measured_quality"]

    picks = []
    for combo, sub in programs.groupby("evidence_combination"):
        top = sub.nlargest(TOP_PER_COMBINATION, "composite_score")[cols].copy()
        top.insert(0, "example_rank_in_combination",
                   range(1, len(top) + 1))
        picks.append(top)
    table = pd.concat(picks, ignore_index=True)

    table["gene_A_description"] = table["gene_A"].map(desc).fillna("")
    table["gene_B_description"] = table["gene_B"].map(desc).fillna("")
    table["combination_meaning"] = table["evidence_combination"].map(
        COMBINATION_MEANING)
    table["combination_rule"] = (
        "ADDITIVE in rank space, reduced by a co-expression redundancy prior. "
        "No interaction term was fitted; the screen perturbed one gene at a "
        "time and contains no measured epistasis. Not synergy, not epistasis.")
    table.round(6).to_csv(
        CANDIDATES / "candidate_programs_by_evidence_combination.csv",
        index=False)

    # ---- the fully measured pairs, ordered by what was actually observed ----
    #
    # The composite orders programmes by four objectives at once, so the pair
    # with the largest observed titres is not necessarily at the top of it.
    # For a programme meant to go to a bench, "both of these knockouts were
    # performed, and here is what each did" is the claim that needs no model
    # at all, so it is reported on its own terms: both components measured,
    # both titres above control, ordered by the sum of the two measurements.
    #
    # The sum is a presentation ordering, not a prediction of the pair's
    # effect. No one has made this double knockout.
    both = programs[(programs["tier_A"] == "MEAS")
                    & (programs["tier_B"] == "MEAS")].copy()
    both = both[(both["measured_titer_A_pct_of_control"] > 100.0)
                & (both["measured_titer_B_pct_of_control"] > 100.0)]
    both["sum_of_two_measured_titres_pct"] = (
        both["measured_titer_A_pct_of_control"]
        + both["measured_titer_B_pct_of_control"])
    meas_cols = cols + ["sum_of_two_measured_titres_pct"]
    best_measured = both.nlargest(15, "sum_of_two_measured_titres_pct")[
        meas_cols].copy()
    best_measured.insert(0, "rank_by_observed_titre",
                         range(1, len(best_measured) + 1))
    best_measured["caveat"] = (
        "Both single-gene titres are measurements. Their sum is an ordering "
        "for presentation, NOT a predicted double-knockout effect: the pair "
        "has never been made and no interaction was tested.")
    best_measured.round(6).to_csv(
        CANDIDATES / "candidate_programs_fully_measured.csv", index=False)
    print(f"\nfully measured pairs with both titres above control: "
          f"{len(both):,}")
    for _, r in best_measured.head(6).iterrows():
        print(f"    {r['gene_A']:9s} DOWN "
              f"({r['measured_titer_A_pct_of_control']:6.1f}%) + "
              f"{r['gene_B']:9s} DOWN "
              f"({r['measured_titer_B_pct_of_control']:6.1f}%)   "
              f"composite {r['composite_score']:.3f}   "
              f"coexpr {r['coexpression_abs']:.2f}")

    # ---- the Myc benchmark, alongside ----
    myc = programs[(programs["gene_A"] == "Myc") | (programs["gene_B"] == "Myc")]
    myc_rows = myc.nsmallest(5, "rank_within_stratum")[cols].copy()
    myc_rows.round(6).to_csv(
        CANDIDATES / "candidate_programs_myc_benchmark.csv", index=False)

    # ---- verification against the shipped shortlist ----
    #
    # The point of this check is that the presentation table must not be a
    # second, independently drifting account of the results. Every shortlist
    # programme is looked up in the recomputed frame and its composite score
    # compared.
    short = pd.read_csv(CANDIDATES / "top20_candidates.csv")
    key = ["gene_A", "direction_A", "gene_B", "direction_B"]
    merged = short.merge(programs[key + ["composite_score", "tier_A", "tier_B",
                                         "evidence_combination"]],
                         on=key, how="left", suffixes=("_short", "_here"))
    diff = (merged["composite_score_short"]
            - merged["composite_score_here"]).abs()
    tier_ok = (
        merged["evidence_tier_A"].map(TIER_SHORT).eq(merged["tier_A"]).all()
        and merged["evidence_tier_B"].map(TIER_SHORT).eq(merged["tier_B"]).all())
    checks = {
        "shortlist_rows_found_in_search": int(
            merged["composite_score_here"].notna().sum()),
        "shortlist_rows": int(len(short)),
        "max_abs_composite_difference": float(diff.max()),
        "evidence_tiers_agree_with_shortlist": bool(tier_ok),
        "passed": bool(merged["composite_score_here"].notna().all()
                       and diff.max() < 1e-6 and tier_ok),
    }

    summary = {
        "question": "What are the actual candidate combinatorial genetic "
                    "programmes the search produced?",
        "n_programmes_enumerated": int(len(programs)),
        "n_in_shortlist_eligible_pool": int(eligible.sum()),
        "programmes_per_evidence_combination": {
            k: int(v) for k, v in
            programs["evidence_combination"].value_counts().items()},
        "shortlist_composition": {
            k: int(v) for k, v in
            merged["evidence_combination"].value_counts().items()},
        "best_composite_per_combination": {
            k: float(v) for k, v in
            programs.groupby("evidence_combination")["composite_score"]
            .max().items()},
        "myc_best_rank_within_stratum": int(myc["rank_within_stratum"].min()),
        "language": "These are candidate combinatorial genetic programmes. "
                    "No interaction was tested, so none is called synergistic "
                    "or epistatic.",
        "verification_against_final_ranking": checks,
    }
    (CANDIDATES / "candidate_programs_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")

    # ---- console report ----
    print(f"{len(programs):,} programmes; "
          f"{int(eligible.sum()):,} in the shortlist-eligible pool\n")
    print("programmes per evidence combination:")
    for k, v in programs["evidence_combination"].value_counts().items():
        print(f"  {k:12s} {v:>7,}   best composite "
              f"{programs.loc[programs['evidence_combination'] == k, 'composite_score'].max():.3f}")

    print("\nbest example of each combination:")
    for combo, sub in table.groupby("evidence_combination"):
        r = sub.iloc[0]
        rk = ("-" if np.isnan(r["rank_in_eligible_pool"])
              else f"{int(r['rank_in_eligible_pool']):,}")
        print(f"\n  [{combo}]  {r['gene_A']} {r['direction_A'].upper()} + "
              f"{r['gene_B']} {r['direction_B'].upper()}")
        print(f"      composite {r['composite_score']:.3f}   "
              f"stratum rank {int(r['rank_within_stratum'])}   "
              f"eligible-pool rank {rk}")
        print(f"      A: {r['tier_A']:4s} {r['status_A']}"
              + (f", measured {r['measured_titer_A_pct_of_control']:.1f}% "
                 f"of control" if r["tier_A"] == "MEAS" else ""))
        print(f"      B: {r['tier_B']:4s} {r['status_B']}"
              + (f", measured {r['measured_titer_B_pct_of_control']:.1f}% "
                 f"of control" if r["tier_B"] == "MEAS" else ""))

    print(f"\nverification against the shipped shortlist: "
          f"{'PASS' if checks['passed'] else 'FAIL'}")
    for k, v in checks.items():
        if k != "passed":
            print(f"    {k}: {v}")
    print("\nwrote results/candidates/"
          "candidate_programs_by_evidence_combination.csv")
    print("wrote results/candidates/candidate_programs_myc_benchmark.csv")
    print("wrote results/candidates/candidate_programs_summary.json")


if __name__ == "__main__":
    main()
