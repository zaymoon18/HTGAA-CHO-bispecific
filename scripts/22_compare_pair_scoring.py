"""Compare three ways of scoring a gene pair, without changing any of them.

The audit of the pairwise search found that exactly one biological
relationship enters the 230,520-programme score: the absolute co-expression of
the two genes, used as a redundancy penalty. This script asks whether that is
the right choice, by recomputing the whole ranking under alternatives and
reporting what moves.

Nothing is retrained. No model is refitted. Every existing output is left
exactly as it is: this script only writes files whose names begin
`pair_scoring_`. The per-gene effects, the k-NN predictions, the state model
and the product objective are all read from disk and reused unchanged.

The formulations
----------------

A  CURRENT.  penalty proportional to |corr(A, B)|.
   Two genes whose expression moves together are assumed to act on the same
   process, so combining them is assumed to add less. The absolute value means
   a correlation of -0.8 is treated exactly like +0.8.

B  SIGNED.  penalty proportional to the positive part of the relationship
   only; anti-correlated genes attract no penalty.
   This is the literal reading of "preserve the sign". Two variants are
   computed, because the choice of what the sign is *of* turns out to matter
   more than the sign itself:

     B1  raw correlation. penalty on max(corr, 0).
     B2  direction-aware coherence. The programme does not observe
         correlation, it imposes directions: knock A down, force B up. What
         matters is whether the two imposed directions push a co-regulated
         pair the same way or opposite ways. So
             coherence = corr(A, B) * sign(direction A) * sign(direction B)
         with sign(up) = +1 and sign(down) = -1. Penalty on max(coherence, 0),
         which is redundancy proper: both perturbations driving the same
         co-expression programme in the same direction.

C  CURRENT + MODULE PRIOR.  formulation A plus a declared prior on the
   biological-module relationship between the two genes, using the marker
   modules already in the repository.

   This is deliberately NOT a fitted coefficient. Learning a gene-gene
   interaction effect would need measured combinatorial perturbations, and the
   screen perturbed one gene at a time, so there are none. The prior is a
   stated preference with a swept weight, exactly as lambda and mu are.

   Pair classes, from the two marker modules (secretory/UPR and
   proliferation), which are disjoint in this pool:
     same_or_related       both genes in the same module
     complementary         one gene in each module
     no_clear_relationship at least one gene in neither module

Language. These are candidate combinatorial genetic programmes. No
interaction term is fitted in any formulation and none could be, so nothing
here is synergy and nothing here is epistasis.

Run:  python scripts/22_compare_pair_scoring.py
"""
from __future__ import annotations

import importlib.util
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import (CANDIDATES, PREDICTIONS, PROCESSED, RAW,  # noqa: E402
                       VALIDATION, ensure_dirs)
from src.product_objective import format_penalty_table, trade_off_weight  # noqa: E402
from src.propagation import load_log_cpm  # noqa: E402
from src.search import coexpression_matrix, select_candidate_pool  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "ranker", Path(__file__).resolve().parent / "05_rank_candidates.py")
ranker = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ranker)

PRIMARY = 2
FITTED_PENALTY = 0.5
PENALTY_SWEEP = (0.0, 0.25, 0.5, 1.0)
# Weight on the module prior, in the same units as the redundancy penalty.
GAMMA_SWEEP = (0.0, 0.1, 0.25, 0.5)
GAMMA_DEFAULT = 0.25
# The prior itself: what each pair class is worth, before gamma scales it.
# Complementary is preferred over same-module; a pair with no module
# relationship is neither rewarded nor punished, because the modules say
# nothing about it.
MODULE_PRIOR = {
    "complementary": +1.0,
    "no_clear_relationship": 0.0,
    "same_or_related": -1.0,
}
TOP_N = 20


def build() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Programmes, the signed co-expression matrix, and module membership."""
    programs = pd.read_csv(CANDIDATES / "all_candidate_programs.csv")
    features = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    features["gene_id"] = features["gene_id"].astype(str)
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    pool = select_candidate_pool(features, screen)

    log_cpm = load_log_cpm(RAW)
    id_to_symbol = dict(zip(features["gene_id"].astype(str), features["symbol"]))
    corr = coexpression_matrix(log_cpm, sorted(pool["symbol"]), id_to_symbol)

    modules = {
        "secretory_upr": set(pool.loc[pool["reason_secretory_upr_module"] == 1,
                                      "symbol"]),
        "proliferation": set(pool.loc[pool["reason_proliferation_module"] == 1,
                                      "symbol"]),
    }
    return programs, corr, modules


def pair_class(a: str, b: str, modules: dict) -> str:
    sec, pro = modules["secretory_upr"], modules["proliferation"]
    a_s, a_p, b_s, b_p = a in sec, a in pro, b in sec, b in pro
    if (a_s and b_s) or (a_p and b_p):
        return "same_or_related"
    if (a_s and b_p) or (a_p and b_s):
        return "complementary"
    return "no_clear_relationship"


def main() -> None:
    ensure_dirs()
    programs, corr, modules = build()
    effects = pd.read_csv(PREDICTIONS / "gene_direction_effects.csv")
    eff = effects[effects["molecule"] == PRIMARY].set_index(
        ["symbol", "direction"])
    pct = eff["effect_percentile"]
    tier = eff["evidence_tier"]
    lam = trade_off_weight(format_penalty_table(
        pd.read_csv(PROCESSED / "gdpa4_product_quality.csv")))

    # Per-pair quantities the formulations need. min() of the two effect
    # percentiles is what the penalty scales, exactly as in src/search.py.
    gA, dA = programs["gene_A"].to_numpy(), programs["direction_A"].to_numpy()
    gB, dB = programs["gene_B"].to_numpy(), programs["direction_B"].to_numpy()
    pA = np.array([pct.at[(g, d)] for g, d in zip(gA, dA)])
    pB = np.array([pct.at[(g, d)] for g, d in zip(gB, dB)])
    floor = np.minimum(pA, pB)
    signed = np.array([corr.at[a, b] for a, b in zip(gA, gB)])
    sA = np.where(dA == "up", 1.0, -1.0)
    sB = np.where(dB == "up", 1.0, -1.0)
    coherence = signed * sA * sB
    klass = np.array([pair_class(a, b, modules) for a, b in zip(gA, gB)])
    prior = np.array([MODULE_PRIOR[k] for k in klass])

    programs["coexpression_signed"] = signed
    programs["direction_aware_coherence"] = coherence
    programs["module_pair_class"] = klass

    # Sanity check: formulation A must reproduce the shipped ranking exactly,
    # or the recomputation is wrong and nothing below means anything.
    adj_a = -FITTED_PENALTY * np.abs(signed) * floor
    assert np.max(np.abs(adj_a - programs["redundancy_adjustment"])) < 1e-6, \
        "formulation A does not reproduce the shipped redundancy adjustment"

    def adjust(name: str, pen: float, gamma: float = 0.0) -> np.ndarray:
        if name == "A":
            red = np.abs(signed)
        elif name == "B1":
            red = np.maximum(signed, 0.0)
        elif name == "B2":
            red = np.maximum(coherence, 0.0)
        elif name == "C":
            red = np.abs(signed)
        else:
            raise ValueError(name)
        out = -pen * red * floor
        if name == "C":
            # The prior acts on the same scale as the redundancy term and in
            # the same place, so a preferred pair is discounted less.
            out = out + gamma * prior * floor
        return out

    def rank_under(name: str, pen: float, gamma: float = 0.0) -> pd.DataFrame:
        df = programs.copy()
        df["redundancy_adjustment"] = adjust(name, pen, gamma)
        df["combined_effect_rank"] = (df["additive_effect_rank"]
                                      + df["redundancy_adjustment"])
        df["composite_score"] = ranker.composite(
            df, lam, df["combined_effect_rank"], ranker.MU_DEFAULT)
        return df

    def shortlist(df: pd.DataFrame) -> pd.DataFrame:
        """The same eligibility and diversification rules the project ships."""
        g = df[df["stratum"] != "activate_activate"]
        down = np.where(g["direction_A"].eq("down"),
                        g["titer_effect_A"], g["titer_effect_B"])
        g = g[np.nan_to_num(down, nan=-1.0) >= 0]
        top = ranker.diversified_top(g, TOP_N, ranker.MAX_PER_GENE)
        top.insert(0, "rank", range(1, len(top) + 1))
        return top

    def keyset(top: pd.DataFrame) -> set:
        return set(top.apply(lambda r: frozenset(
            [(r["gene_A"], r["direction_A"]),
             (r["gene_B"], r["direction_B"])]), axis=1))

    def myc_rank(df: pd.DataFrame) -> dict:
        g = df[df["stratum"] != "activate_activate"].copy()
        down = np.where(g["direction_A"].eq("down"),
                        g["titer_effect_A"], g["titer_effect_B"])
        g = g[np.nan_to_num(down, nan=-1.0) >= 0].copy()
        g["r"] = g["composite_score"].rank(ascending=False, method="min")
        m = g[(g["gene_A"] == "Myc") | (g["gene_B"] == "Myc")]
        md = m[((m["gene_A"] == "Myc") & (m["direction_A"] == "down"))
               | ((m["gene_B"] == "Myc") & (m["direction_B"] == "down"))]
        return {
            "best_rank_any_myc": int(m["r"].min()) if len(m) else None,
            "best_rank_myc_knockout": int(md["r"].min()) if len(md) else None,
            "eligible_pool_size": int(len(g)),
        }

    def composition(top: pd.DataFrame) -> dict:
        t = {"MEAS": "measured_knockout_in_cho_screen",
             "PRED": "model_prediction_from_knockout_screen",
             "OBS": "observational_transcriptomic_association"}
        inv = {v: k for k, v in t.items()}
        comp = {}
        for _, r in top.iterrows():
            a = inv[tier.at[(r["gene_A"], r["direction_A"])]]
            b = inv[tier.at[(r["gene_B"], r["direction_B"])]]
            k = "+".join(sorted([a, b]))
            comp[k] = comp.get(k, 0) + 1
        return dict(sorted(comp.items()))

    # ---- the comparison ----
    base = rank_under("A", FITTED_PENALTY)
    base_top = shortlist(base)
    base_keys = keyset(base_top)
    base_tops = {}
    for stratum, sub in base.groupby("stratum"):
        base_tops[stratum] = sub["composite_score"].max()

    results, rows = {}, []
    variants = [("A", FITTED_PENALTY, 0.0), ("B1", FITTED_PENALTY, 0.0),
                ("B2", FITTED_PENALTY, 0.0),
                ("C", FITTED_PENALTY, GAMMA_DEFAULT)]
    tops = {}
    for name, pen, gamma in variants:
        df = rank_under(name, pen, gamma)
        top = shortlist(df)
        tops[name] = top
        rho, _ = spearmanr(base["composite_score"], df["composite_score"])
        results[name] = {
            "shortlist_overlap_with_current": len(keyset(top) & base_keys),
            "spearman_of_composite_vs_current": float(rho),
            "myc": myc_rank(df),
            "shortlist_composition": composition(top),
            "mean_coexpression_abs_in_shortlist": float(
                top["coexpression_abs"].mean()),
            "mean_signed_coexpression_in_shortlist": float(
                top["coexpression_signed"].mean()),
            "module_classes_in_shortlist": {
                k: int(v) for k, v in
                top["module_pair_class"].value_counts().items()},
            "best_composite_per_stratum": {
                s: float(v) for s, v in
                df.groupby("stratum")["composite_score"].max().items()},
        }
        top.round(6).to_csv(
            CANDIDATES / f"pair_scoring_shortlist_{name}.csv", index=False)

        # stability of each formulation under its own free parameter
        for p in PENALTY_SWEEP:
            t2 = shortlist(rank_under(name, p, gamma))
            rows.append({"formulation": name, "penalty": p, "gamma": gamma,
                         "overlap_with_own_default": len(
                             keyset(t2) & keyset(top)),
                         "overlap_with_current_A": len(keyset(t2) & base_keys)})
    for g in GAMMA_SWEEP:
        t2 = shortlist(rank_under("C", FITTED_PENALTY, g))
        rows.append({"formulation": "C_gamma", "penalty": FITTED_PENALTY,
                     "gamma": g,
                     "overlap_with_own_default": len(
                         keyset(t2) & keyset(tops["C"])),
                     "overlap_with_current_A": len(keyset(t2) & base_keys)})
    pd.DataFrame(rows).to_csv(
        VALIDATION / "pair_scoring_stability.csv", index=False)

    # ---- how the relationship terms are distributed ----
    dist = {
        "n_programmes": int(len(programs)),
        "signed_coexpression": {
            "mean": float(signed.mean()), "min": float(signed.min()),
            "max": float(signed.max()),
            "fraction_negative": float((signed < 0).mean())},
        "direction_aware_coherence": {
            "mean": float(coherence.mean()),
            "fraction_negative": float((coherence < 0).mean())},
        "module_pair_classes": {
            k: int(v) for k, v in pd.Series(klass).value_counts().items()},
        "module_pair_classes_pct": {
            k: round(100 * v / len(klass), 2) for k, v in
            pd.Series(klass).value_counts().items()},
    }

    programs[["gene_A", "direction_A", "gene_B", "direction_B",
              "coexpression_abs", "coexpression_signed",
              "direction_aware_coherence", "module_pair_class",
              "stratum"]].round(6).to_csv(
        CANDIDATES / "pair_scoring_relationship_terms.csv", index=False)

    out = {
        "question": "Should the pairwise programme score keep absolute "
                    "co-expression as its only biological relationship term?",
        "nothing_retrained": True,
        "existing_outputs_untouched": True,
        "lambda": float(lam), "mu": ranker.MU_DEFAULT,
        "redundancy_penalty": FITTED_PENALTY,
        "module_prior": MODULE_PRIOR,
        "gamma_default": GAMMA_DEFAULT,
        "formulations": {
            "A": "penalty on |corr| (current)",
            "B1": "penalty on max(corr, 0) - raw signed correlation",
            "B2": "penalty on max(corr * sign(dirA) * sign(dirB), 0) - "
                  "direction-aware coherence",
            "C": "A plus a declared module-complementarity prior, weight gamma",
        },
        "distribution_of_relationship_terms": dist,
        "results": results,
        "language": "candidate combinatorial genetic programmes; no "
                    "interaction term is fitted in any formulation, so none "
                    "is synergistic or epistatic",
    }
    (VALIDATION / "pair_scoring_formulation_comparison.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8")

    # ---- console ----
    print(f"signed co-expression: {dist['signed_coexpression']['fraction_negative']*100:.1f}% "
          f"of pairs are anti-correlated")
    print(f"direction-aware coherence: "
          f"{dist['direction_aware_coherence']['fraction_negative']*100:.1f}% negative")
    print("module pair classes: " + ", ".join(
        f"{k} {v} ({dist['module_pair_classes_pct'][k]}%)"
        for k, v in dist["module_pair_classes"].items()))

    for name in ("A", "B1", "B2", "C"):
        r = results[name]
        print(f"\n[{name}] {out['formulations'][name]}")
        print(f"   shortlist overlap with current: "
              f"{r['shortlist_overlap_with_current']}/{TOP_N}   "
              f"composite rho vs current {r['spearman_of_composite_vs_current']:+.4f}")
        print(f"   Myc: best knockout programme rank "
              f"{r['myc']['best_rank_myc_knockout']} of "
              f"{r['myc']['eligible_pool_size']:,}  "
              f"(any Myc: {r['myc']['best_rank_any_myc']})")
        print(f"   shortlist composition: {r['shortlist_composition']}")
        print(f"   mean |coexpr| {r['mean_coexpression_abs_in_shortlist']:.3f}   "
              f"mean signed {r['mean_signed_coexpression_in_shortlist']:+.3f}")
        print(f"   module classes in shortlist: {r['module_classes_in_shortlist']}")
        print(f"   top 3: " + "; ".join(
            f"{x['gene_A']}{'v' if x['direction_A']=='down' else '^'}+"
            f"{x['gene_B']}{'v' if x['direction_B']=='down' else '^'}"
            for _, x in tops[name].head(3).iterrows()))

    print("\nwrote results/validation/pair_scoring_formulation_comparison.json")
    print("wrote results/validation/pair_scoring_stability.csv")
    print("wrote results/candidates/pair_scoring_shortlist_{A,B1,B2,C}.csv")
    print("wrote results/candidates/pair_scoring_relationship_terms.csv")
    print("\nNo existing output was modified.")


if __name__ == "__main__":
    main()
