"""Validate the perturbation-aware model that the search will use.

The model is a k-nearest-neighbour regression in co-expression space over
*measured* knockout outcomes. For a gene g it predicts the knockout titre of g
as the correlation-weighted mean of the measured titres of the k genes most
co-expressed with g, and the collapse risk as the weighted fraction of those
neighbours whose knockout abolished production.

Why this and not a richer learner: scripts/14_specification_diagnosis.py scored
the same genes on the same folds at four points along the chain. The propagated
quantity on its own reached Spearman +0.186 (p=0.014, precision@10 = 0.20),
while ridge, elastic net, random forest and the hurdle composite built on the
same inputs plus the twelve observational features all fell to between -0.01
and +0.07. With 176 labelled genes a flexible model cannot identify one
informative input among twelve uninformative ones, so the parsimonious
estimator is the defensible choice. The selection rule was out-of-fold
Spearman; Myc was not consulted.

This script re-validates that estimator end to end under gene-grouped
cross-validation, writes its out-of-fold predictions, and records the
comparison. Nothing here is fitted to Myc, and Myc's rank is reported only
afterwards, as an independent positive control.

Run:  python scripts/12_train_perturbation_model.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.modeling import build_design  # noqa: E402
from src.paths import (COLLAPSE_THRESHOLD, MODELS, PREDICTIONS,  # noqa: E402
                       PROCESSED, RAW, SEED, VALIDATION, ensure_dirs)
from src.propagation import (COLLAPSE_PCT, K_NEIGHBOURS,  # noqa: E402
                             correlation_to_measured, load_log_cpm,
                             propagate_full)

N_SPLITS = 10
PRIMARY = 2


def main() -> None:
    ensure_dirs()
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    feats = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    design = build_design(screen, feats, COLLAPSE_THRESHOLD)

    sym_to_id: dict[str, str] = {}
    for _, r in feats.iterrows():
        sym_to_id.setdefault(str(r["symbol"]), str(r["gene_id"]))
    log_cpm = load_log_cpm(RAW)

    t = screen[~screen["is_control_row"] & screen["symbol"].notna()
               ].drop_duplicates("symbol")
    measured = [s for s in t["symbol"] if s in set(design["symbol"])]
    eff_by_mol = {m: pd.Series(t[f"titer_molecule{m}"].to_numpy(dtype=float),
                               index=t["symbol"]).dropna() for m in (1, 2)}
    corr = correlation_to_measured(log_cpm, measured, measured, sym_to_id)
    print(f"co-expression neighbourhood: {corr.shape[0]} genes, k={K_NEIGHBOURS}")

    groups = design["symbol"].to_numpy()
    y = design["normalised_titer"].to_numpy(dtype=float)
    y_cls = design["collapsed"].to_numpy()

    cols = ["pred_titer", "p_collapse", "pred_sd", "n_neighbours",
            "mean_abs_corr"]
    oof = pd.DataFrame(np.nan, index=design.index, columns=cols)

    # Every fold rebuilds the neighbourhood estimate from its training genes
    # only, so a held-out gene contributes to no estimate, including its own.
    for tr, te in GroupKFold(n_splits=N_SPLITS).split(design, y_cls, groups):
        allowed = set(groups[tr])
        for mol, eff in eff_by_mol.items():
            rows = design.index[(design["molecule"] == mol)
                                & design["symbol"].isin(set(groups[te]))]
            targets = [g for g in design.loc[rows, "symbol"].unique()
                       if g in corr.index]
            if not targets:
                continue
            p = propagate_full(corr, eff, targets, allowed & set(eff.index),
                               K_NEIGHBOURS, seed=SEED)
            for c in cols:
                oof.loc[rows, c] = design.loc[rows, "symbol"].map(
                    p[c]).to_numpy()

    expected = (1 - oof["p_collapse"]) * oof["pred_titer"]
    design = design.join(oof)
    design["oof_expected_titer"] = expected

    d2 = design[design["molecule"] == PRIMARY].dropna(
        subset=["oof_expected_titer"]).copy()
    rho, p = spearmanr(d2["oof_expected_titer"], d2["normalised_titer"])
    rho_raw, p_raw = spearmanr(d2["pred_titer"], d2["normalised_titer"])
    mae = float(np.mean(np.abs(d2["oof_expected_titer"]
                               - d2["normalised_titer"])))
    top = set(d2.nlargest(10, "oof_expected_titer")["symbol"])
    true = set(d2.nlargest(10, "normalised_titer")["symbol"])
    myc_rank = int(d2["oof_expected_titer"].rank(ascending=False)[
        d2["symbol"] == "Myc"].iloc[0]) if (d2["symbol"] == "Myc").any() else -1

    print(f"\nout-of-fold, molecule {PRIMARY} ({len(d2)} genes):")
    print(f"  expected titre      rho={rho:+.3f} (p={p:.3g})  MAE={mae:.1f}")
    print(f"  predicted titre     rho={rho_raw:+.3f} (p={p_raw:.3g})")
    print(f"  precision@10        {len(top & true) / 10:.2f} "
          f"(random {10 / len(d2):.3f})")
    print(f"  Myc rank            {myc_rank} of {len(d2)} "
          f"(positive control, not fitted)")

    design.to_csv(PROCESSED / "perturbation_design_matrix.csv", index=False)
    d2[["symbol", "molecule", "normalised_titer", "pred_titer", "p_collapse",
        "pred_sd", "n_neighbours", "mean_abs_corr", "oof_expected_titer"]
       ].round(4).to_csv(PREDICTIONS / "perturbation_oof_predictions.csv",
                         index=False)

    spec = json.loads((VALIDATION / "specification_diagnosis.json")
                      .read_text(encoding="utf-8"))
    selection = {
        "model": "k-nearest-neighbour regression over measured knockout outcomes",
        "k": K_NEIGHBOURS,
        "similarity": ("Pearson correlation of log-CPM across the 35 fed-batch "
                       "samples of GSE217637"),
        "prediction": ("titre = correlation-weighted mean of the k neighbours' "
                       "measured titres, on the % of control scale"),
        "collapse_risk": (f"weighted fraction of the k neighbours whose measured "
                          f"titre fell below {COLLAPSE_PCT}% of control"),
        "uncertainty": "bootstrap over the neighbours of each gene",
        "trained_on": ("measured arrayed CRISPR knockout outcomes, Bauer et al. "
                       "2022, molecules 1 and 2"),
        "applies_to_untested_genes": (
            "yes: the inputs are the gene's expression correlations, which "
            "exist for any expressed gene, and the measured outcomes of other "
            "genes"),
        "cv": (f"GroupKFold(n_splits={N_SPLITS}) grouped by gene; the "
               "neighbourhood is rebuilt per fold from training genes only"),
        "out_of_fold": {
            "molecule": PRIMARY,
            "n_genes": int(len(d2)),
            "spearman_expected_titer": float(rho),
            "p_value": float(p),
            "spearman_predicted_titer": float(rho_raw),
            "mae": mae,
            "precision_at_10": len(top & true) / 10,
            "random_at_10": 10 / len(d2),
            "myc_rank": myc_rank,
        },
        "why_not_a_richer_learner": spec["specifications"],
        "selection_rule": spec["selection_rule"],
        "myc_handling": ("never used to choose k, the similarity measure, the "
                         "model or any threshold; reported as an independent "
                         "positive control"),
        "seed": SEED,
    }
    (MODELS / "perturbation_model_selection.json").write_text(
        json.dumps(selection, indent=2), encoding="utf-8")
    print("\nwrote perturbation model report and out-of-fold predictions")


if __name__ == "__main__":
    main()
