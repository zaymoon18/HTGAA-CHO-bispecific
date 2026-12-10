"""Compare candidate models for the CHO knockout -> titre relationship and fit
the selected ones on all available labelled data.

The modelled quantity is deliberately split in two, because the screen labels
are bimodal: most knockouts leave titre near the control while a small group
abolishes production entirely.

  Part A  P(production collapse)  - classification
  Part B  normalised titre given no collapse - regression

Model families are compared on identical gene-grouped folds and the selection
is made on out-of-fold performance, not on the fit to the training data.

Run:  python scripts/03_train_models.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.modeling import (FEATURES, build_design, classification_scores,  # noqa: E402
                          classifiers, cv_predict, regression_scores,
                          regressors)
from src.paths import (COLLAPSE_THRESHOLD, MODELS, PREDICTIONS, PROCESSED,  # noqa: E402
                       SEED, ensure_dirs)

N_SPLITS = 10


def main() -> None:
    ensure_dirs()
    rng = np.random.default_rng(SEED)

    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    features = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    design = build_design(screen, features, COLLAPSE_THRESHOLD)

    n_genes = design["symbol"].nunique()
    print(f"Design matrix: {len(design)} rows "
          f"({n_genes} genes x {design['molecule'].nunique()} molecules), "
          f"{len(FEATURES)} features")
    print(f"Production-collapsing rows (<{COLLAPSE_THRESHOLD}%): "
          f"{int(design['collapsed'].sum())}")

    X = design[FEATURES]
    groups = design["symbol"].to_numpy()

    # ---------------- Part A: collapse classifier ----------------
    y_cls = design["collapsed"].to_numpy()
    cls_rows, cls_oof = [], {}
    for name, est in classifiers(SEED).items():
        prob = cv_predict(est, X, y_cls, groups, N_SPLITS, proba=True)
        sc = classification_scores(y_cls, prob)
        sc["model"] = name
        cls_rows.append(sc)
        cls_oof[name] = prob
        print(f"  [collapse] {name:16s} AUC={sc['roc_auc']:.3f} "
              f"AP={sc['average_precision']:.3f}")
    cls_scores = pd.DataFrame(cls_rows)[
        ["model", "roc_auc", "average_precision", "positive_rate"]]

    real_cls = cls_scores[cls_scores["model"] != "baseline_prior"]
    best_cls = real_cls.sort_values("average_precision").iloc[-1]["model"]
    print(f"  -> selected collapse classifier: {best_cls}")

    # ---------------- Part B: titre regressor ----------------
    # Fitted only on knockouts that did not abolish production, so the
    # regression is not dominated by the zeros already handled by Part A.
    keep = design["collapsed"] == 0
    Xr, yr = X[keep], design.loc[keep, "normalised_titer"].to_numpy()
    gr = groups[keep.to_numpy()]
    print(f"\nRegression subset: {len(yr)} non-collapsed rows")

    reg_rows, reg_oof = [], {}
    for name, est in regressors(SEED).items():
        pred = cv_predict(est, Xr, yr, gr, N_SPLITS)
        sc = regression_scores(yr, pred)
        sc["model"] = name
        reg_rows.append(sc)
        reg_oof[name] = pred
        print(f"  [titre] {name:18s} rho={sc['spearman']:+.3f} "
              f"(p={sc['spearman_p']:.3g})  MAE={sc['mae']:.2f}  "
              f"R2={sc['r2']:+.3f}")
    reg_scores = pd.DataFrame(reg_rows)[
        ["model", "spearman", "spearman_p", "mae", "r2"]]

    real_reg = reg_scores[reg_scores["model"] != "baseline_mean"]
    best_reg = real_reg.sort_values("spearman").iloc[-1]["model"]
    baseline_mae = float(
        reg_scores.loc[reg_scores["model"] == "baseline_mean", "mae"].iloc[0])
    best_row = reg_scores[reg_scores["model"] == best_reg].iloc[0]
    print(f"  -> selected titre regressor: {best_reg} "
          f"(MAE {best_row['mae']:.2f} vs baseline {baseline_mae:.2f})")

    # Whether the regressor is actually informative decides how it may be used
    # downstream. This flag is read by the ranking step and reported as-is.
    regressor_beats_baseline = bool(
        best_row["spearman"] > 0 and best_row["spearman_p"] < 0.05
        and best_row["mae"] < baseline_mae)
    print(f"  -> regressor informative on held-out genes: "
          f"{regressor_beats_baseline}")

    # ---------------- Fit selected models on all labelled data -------------
    final_cls = classifiers(SEED)[best_cls].fit(X, y_cls)
    final_reg = regressors(SEED)[best_reg].fit(Xr, yr)
    joblib.dump(final_cls, MODELS / "collapse_classifier.joblib")
    joblib.dump(final_reg, MODELS / "titer_regressor.joblib")

    # Bootstrap ensemble over genes: refitting on resampled genes gives a
    # spread of predictions that reflects how sensitive the fit is to the
    # small label set. This is the uncertainty carried to the candidates.
    boot_models = []
    unique_genes = design["symbol"].unique()
    for _ in range(200):
        sample = rng.choice(unique_genes, size=len(unique_genes), replace=True)
        idx = design.index[design["symbol"].isin(set(sample))]
        sub = design.loc[idx]
        sub_keep = sub["collapsed"] == 0
        if sub_keep.sum() < 30 or sub["collapsed"].sum() < 3:
            continue
        m_r = regressors(SEED)[best_reg].fit(
            sub.loc[sub_keep, FEATURES],
            sub.loc[sub_keep, "normalised_titer"].to_numpy())
        m_c = classifiers(SEED)[best_cls].fit(sub[FEATURES],
                                              sub["collapsed"].to_numpy())
        boot_models.append((m_c, m_r))
    joblib.dump(boot_models, MODELS / "bootstrap_ensemble.joblib")
    print(f"\nBootstrap ensemble: {len(boot_models)} resampled model pairs")

    # ---------------- Persist scores and out-of-fold predictions -----------
    cls_scores.to_csv(MODELS / "model_selection_classification.csv", index=False)
    reg_scores.to_csv(MODELS / "model_selection_regression.csv", index=False)

    oof = design[["symbol", "screen_label", "molecule", "normalised_titer",
                  "collapsed"]].copy()
    oof["oof_p_collapse"] = cls_oof[best_cls]
    oof["oof_pred_titer"] = np.nan
    oof.loc[keep, "oof_pred_titer"] = reg_oof[best_reg]
    oof.to_csv(PREDICTIONS / "out_of_fold_predictions.csv", index=False)

    selection = {
        "collapse_threshold_pct": COLLAPSE_THRESHOLD,
        "n_rows": int(len(design)),
        "n_genes": int(n_genes),
        "n_features": len(FEATURES),
        "features": FEATURES,
        "cv": f"GroupKFold(n_splits={N_SPLITS}) grouped by gene",
        "selected_classifier": best_cls,
        "selected_regressor": best_reg,
        "regressor_beats_baseline": regressor_beats_baseline,
        "baseline_regression_mae": baseline_mae,
        "seed": SEED,
    }
    (MODELS / "model_selection.json").write_text(json.dumps(selection, indent=2))
    design.to_csv(PROCESSED / "supervised_design_matrix.csv", index=False)
    print("Wrote model selection, fitted models and out-of-fold predictions.")


if __name__ == "__main__":
    main()
