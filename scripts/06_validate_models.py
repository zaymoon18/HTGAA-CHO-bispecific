"""Validate the model and the prioritisation against baselines.

Four questions are asked, each with a different kind of answer:

  1. Does the model generalise to genes it never saw?         held-out genes
  2. Does it transfer between products?                       cross-molecule
  3. Would it have recovered the published top hit?           leave-Myc-out
  4. Does prioritisation beat simpler strategies?             baselines

Question 3 is the strongest retrospective test available here. Myc is the hit
Bauer et al. took forward to bioreactors, so removing it from training and
asking where the model ranks it is a genuine out-of-sample check of whether
the cell-state features carry the relevant signal.

Run:  python scripts/06_validate_models.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.modeling import (FEATURES, build_design, classifiers, cv_predict,  # noqa: E402
                          regression_scores, regressors)
from src.paths import (CANDIDATES, COLLAPSE_THRESHOLD, MODELS,  # noqa: E402
                       PROCESSED, SEED, VALIDATION, ensure_dirs)

N_SPLITS = 10
RETROSPECTIVE_GENES = ["Myc", "Pabpc1", "Atf7ip", "Setdb1", "Xbp1"]


def cross_molecule(design: pd.DataFrame, best_reg: str) -> pd.DataFrame:
    """Train on one antibody molecule, test on the other.

    This is the closest thing to an external test set the screen allows: the
    two molecules are different complex formats produced in different CHO
    clones, so transfer between them measures whether the learned relationship
    is a property of the host rather than of one product.
    """
    rows = []
    for train_m, test_m in ((1, 2), (2, 1)):
        tr = design[(design["molecule"] == train_m) & (design["collapsed"] == 0)]
        te = design[(design["molecule"] == test_m) & (design["collapsed"] == 0)]
        est = regressors(SEED)[best_reg]
        est.fit(tr[FEATURES], tr["normalised_titer"].to_numpy())
        pred = est.predict(te[FEATURES])
        sc = regression_scores(te["normalised_titer"].to_numpy(), pred)
        sc.update({"train_molecule": train_m, "test_molecule": test_m,
                   "n_train": len(tr), "n_test": len(te)})
        rows.append(sc)
    return pd.DataFrame(rows)


def leave_gene_out_rank(design: pd.DataFrame, gene: str,
                        best_reg: str, best_cls: str) -> dict | None:
    """Hold one gene out entirely, then ask where the model ranks it.

    Both parts of the model are refitted without any row belonging to the gene,
    so neither the titre regression nor the collapse classifier has seen it.
    """
    if gene not in set(design["symbol"]):
        return None
    out = {}
    for molecule in (1, 2):
        sub = design[design["molecule"] == molecule]
        train = sub[sub["symbol"] != gene]
        tr_ok = train[train["collapsed"] == 0]
        reg = regressors(SEED)[best_reg].fit(
            tr_ok[FEATURES], tr_ok["normalised_titer"].to_numpy())
        clf = classifiers(SEED)[best_cls].fit(
            train[FEATURES], train["collapsed"].to_numpy())
        pred = ((1 - clf.predict_proba(sub[FEATURES])[:, 1])
                * reg.predict(sub[FEATURES]))
        order = pd.Series(pred, index=sub["symbol"].to_numpy())
        rank = int(order.rank(ascending=False)[gene])
        observed_rank = int(sub.set_index("symbol")["normalised_titer"]
                            .rank(ascending=False)[gene])
        out[f"molecule{molecule}"] = {
            "n_genes": int(len(sub)),
            "predicted_rank_when_held_out": rank,
            "observed_rank": observed_rank,
            "observed_normalised_titer": float(
                sub.set_index("symbol")["normalised_titer"][gene]),
            "predicted_percentile": float(1 - (rank - 1) / len(sub)),
        }
    return out


def baselines(programs: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Compare the ranking with simpler prioritisation strategies.

    The question is whether searching combinations under the multi-objective
    score adds anything over picking pairs at random, or over simply taking the
    best single genes and pairing them.
    """
    # Same eligibility rule the shortlist uses, so the baseline compares the
    # programmes that were actually selected rather than a different set.
    grounded = programs[programs["stratum"] != "activate_activate"]
    down_effect = np.where(grounded["direction_A"].eq("down"),
                           grounded["titer_effect_A"],
                           grounded["titer_effect_B"])
    grounded = grounded[np.nan_to_num(down_effect, nan=-1.0) >= 0]
    top = pd.read_csv(CANDIDATES / "top20_candidates.csv")

    rand_idx = rng.choice(len(grounded), size=20_000, replace=False)
    random_pairs = grounded.iloc[rand_idx]

    # Single-gene strategy: take the strongest individual components and keep
    # the programmes built only from them.
    comp = pd.concat([
        grounded[["gene_A", "direction_A", "additive_effect_rank"]]
        .rename(columns={"gene_A": "gene", "direction_A": "direction"}),
        grounded[["gene_B", "direction_B", "additive_effect_rank"]]
        .rename(columns={"gene_B": "gene", "direction_B": "direction"})])
    best_single = set(
        comp.groupby(["gene", "direction"])["additive_effect_rank"].max()
        .nlargest(12).index)
    mask = [
        (a, da) in best_single and (b, db) in best_single
        for a, da, b, db in zip(grounded["gene_A"], grounded["direction_A"],
                                grounded["gene_B"], grounded["direction_B"])]
    single_gene = grounded[mask]

    rows = []
    for name, sub in (("selected_top20", top),
                      ("single_gene_pairing", single_gene),
                      ("random_pairs", random_pairs),
                      ("all_grounded_programs", grounded)):
        if not len(sub):
            continue
        rows.append({
            "strategy": name,
            "n": int(len(sub)),
            "mean_host_effect": float(sub["objective_host_effect"].mean()),
            "mean_product_support": float(sub["objective_product_support"].mean()),
            "mean_viability": float(sub["objective_viability"].mean()),
            "mean_composite": float(sub["composite_score"].mean()),
            "frac_pareto_optimal": float(sub["pareto_optimal"].mean()),
            "frac_with_measured_component": float(
                (sub["evidence_grade_A"].eq(3) | sub["evidence_grade_B"].eq(3)
                 ).mean()),
        })
    table = pd.DataFrame(rows)

    u, p = mannwhitneyu(top["composite_score"], random_pairs["composite_score"],
                        alternative="greater")
    table.attrs["top20_vs_random_p"] = float(p)
    return table


def main() -> None:
    ensure_dirs()
    rng = np.random.default_rng(SEED)

    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    features = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    design = build_design(screen, features, COLLAPSE_THRESHOLD)
    selection = json.loads((MODELS / "model_selection.json").read_text())
    best_reg = selection["selected_regressor"]
    best_cls = selection["selected_classifier"]

    print("1. Held-out gene performance (gene-grouped cross-validation)")
    ok = design["collapsed"] == 0
    oof = cv_predict(regressors(SEED)[best_reg], design.loc[ok, FEATURES],
                     design.loc[ok, "normalised_titer"].to_numpy(),
                     design.loc[ok, "symbol"].to_numpy(), N_SPLITS)
    held = regression_scores(design.loc[ok, "normalised_titer"].to_numpy(), oof)
    print(f"   Spearman {held['spearman']:+.3f} (p={held['spearman_p']:.2g}), "
          f"R2 {held['r2']:+.3f}, MAE {held['mae']:.2f}")

    print("\n2. Cross-molecule transfer")
    cm = cross_molecule(design, best_reg)
    cm.to_csv(VALIDATION / "cross_molecule_validation.csv", index=False)
    for _, r in cm.iterrows():
        print(f"   train M{int(r['train_molecule'])} -> test "
              f"M{int(r['test_molecule'])}: Spearman {r['spearman']:+.3f} "
              f"(p={r['spearman_p']:.2g}), MAE {r['mae']:.2f}")

    print("\n3. Retrospective leave-one-gene-out")
    retro = {}
    for gene in RETROSPECTIVE_GENES:
        res = leave_gene_out_rank(design, gene, best_reg, best_cls)
        if res is None:
            print(f"   {gene}: not in the screen, cannot be tested this way")
            continue
        retro[gene] = res
        for mol, v in res.items():
            print(f"   {gene} ({mol}): observed rank "
                  f"{v['observed_rank']}/{v['n_genes']} "
                  f"(titre {v['observed_normalised_titer']:.1f}%), "
                  f"model rank when held out "
                  f"{v['predicted_rank_when_held_out']}/{v['n_genes']}")
    (VALIDATION / "retrospective_leave_gene_out.json").write_text(
        json.dumps(retro, indent=2))

    print("\n4. Baseline comparison")
    programs = pd.read_csv(CANDIDATES / "all_candidate_programs.csv")
    base = baselines(programs, rng)
    base.to_csv(VALIDATION / "baseline_comparison.csv", index=False)
    print(base.round(3).to_string(index=False))
    print(f"   top-20 vs random pairs, composite score, "
          f"Mann-Whitney one-sided p = {base.attrs['top20_vs_random_p']:.3g}")

    summary = {
        "held_out_gene_regression": held,
        "cross_molecule": cm.to_dict("records"),
        "retrospective_leave_gene_out": retro,
        "top20_vs_random_p": base.attrs["top20_vs_random_p"],
        "note": ("Every number here is a computational validation. No new "
                 "laboratory experiment was performed in this project."),
    }
    (VALIDATION / "validation_summary.json").write_text(json.dumps(summary, indent=2))
    print("\nWrote validation outputs to results/validation/")


if __name__ == "__main__":
    main()
