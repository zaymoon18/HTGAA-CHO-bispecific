"""Model definitions and the cross-validation protocol.

The supervised problem is small (one row per knocked-out gene per antibody
molecule), so the protocol is chosen to avoid optimistic bias rather than to
maximise apparent performance:

  * splitting is grouped by gene, because the same gene contributes a row for
    each molecule and an ungrouped split would place the two rows of one gene
    on both sides of the split;
  * every model sits behind the same imputation and scaling pipeline, fitted
    inside each training fold only;
  * several model families of different flexibility are compared on identical
    folds, and the winner is chosen on out-of-fold performance.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.base import clone
from sklearn.dummy import DummyClassifier, DummyRegressor
from sklearn.ensemble import (GradientBoostingRegressor, RandomForestClassifier,
                              RandomForestRegressor)
from sklearn.impute import SimpleImputer
from sklearn.linear_model import ElasticNet, LogisticRegression, Ridge
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

# Gene-level cell-state features. Every one is derived from an observed CHO
# transcriptome; none encodes the screen labels.
FEATURES = [
    "expr_mean_logcpm",
    "expr_sd_logcpm",
    "lfc_producer_vs_host",
    "lfc_late_vs_early",
    "corr_secretory_upr",
    "corr_proliferation",
    "lfc_high_vs_low_m1",
    "lfc_high_vs_low_m2",
    "lfc_high_vs_low_m3",
    "lfc_high_vs_low_mean",
    "high_vs_low_sign_consistency",
    "is_molecule2",
]


def _pipe(estimator, scale: bool = True) -> Pipeline:
    steps = [("impute", SimpleImputer(strategy="median"))]
    if scale:
        steps.append(("scale", StandardScaler()))
    steps.append(("model", estimator))
    return Pipeline(steps)


def regressors(seed: int) -> dict[str, Pipeline]:
    """Candidate regressors, from a constant baseline to flexible ensembles."""
    return {
        "baseline_mean": _pipe(DummyRegressor(strategy="mean")),
        "ridge": _pipe(Ridge(alpha=10.0, random_state=None)),
        "elasticnet": _pipe(ElasticNet(alpha=0.5, l1_ratio=0.5,
                                       random_state=seed, max_iter=10000)),
        "random_forest": _pipe(RandomForestRegressor(
            n_estimators=500, min_samples_leaf=5, max_features="sqrt",
            random_state=seed, n_jobs=-1), scale=False),
        "gradient_boosting": _pipe(GradientBoostingRegressor(
            n_estimators=200, learning_rate=0.05, max_depth=2,
            subsample=0.8, random_state=seed), scale=False),
    }


def classifiers(seed: int) -> dict[str, Pipeline]:
    """Candidate classifiers for production-collapsing knockouts."""
    return {
        "baseline_prior": _pipe(DummyClassifier(strategy="prior")),
        "logistic": _pipe(LogisticRegression(
            C=0.5, class_weight="balanced", max_iter=5000, random_state=seed)),
        "random_forest": _pipe(RandomForestClassifier(
            n_estimators=500, min_samples_leaf=3, class_weight="balanced",
            random_state=seed, n_jobs=-1), scale=False),
    }


def cv_predict(estimator, X: pd.DataFrame, y: np.ndarray, groups: np.ndarray,
               n_splits: int, proba: bool = False) -> np.ndarray:
    """Out-of-fold predictions under gene-grouped cross-validation."""
    oof = np.full(len(y), np.nan)
    cv = GroupKFold(n_splits=n_splits)
    for train, test in cv.split(X, y, groups):
        est = clone(estimator)
        est.fit(X.iloc[train], y[train])
        if proba:
            oof[test] = est.predict_proba(X.iloc[test])[:, 1]
        else:
            oof[test] = est.predict(X.iloc[test])
    return oof


def regression_scores(y: np.ndarray, pred: np.ndarray) -> dict[str, float]:
    """Rank correlation is the headline metric because the model is used to
    prioritise genes, not to forecast an absolute titre."""
    rho, p = spearmanr(y, pred)
    ss_res = float(((y - pred) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    return {
        "spearman": float(rho),
        "spearman_p": float(p),
        "mae": float(np.abs(y - pred).mean()),
        "r2": 1.0 - ss_res / ss_tot if ss_tot else float("nan"),
    }


def classification_scores(y: np.ndarray, prob: np.ndarray) -> dict[str, float]:
    return {
        "roc_auc": float(roc_auc_score(y, prob)),
        "average_precision": float(average_precision_score(y, prob)),
        "positive_rate": float(np.mean(y)),
    }


def build_design(screen: pd.DataFrame, features: pd.DataFrame,
                 collapse_threshold: float) -> pd.DataFrame:
    """Long table with one row per (knocked-out gene, antibody molecule).

    Stacking the two molecules keeps the product context as an explicit
    variable instead of averaging it away, which matters because the screen
    shows genes that collapse production of one molecule but not the other.
    """
    targets = screen[~screen["is_control_row"] & screen["symbol"].notna()]
    rows = []
    for molecule, col in ((1, "titer_molecule1"), (2, "titer_molecule2")):
        part = targets[["symbol", "screen_label", col]].rename(
            columns={col: "normalised_titer"})
        part = part.assign(molecule=molecule)
        rows.append(part)
    long = pd.concat(rows, ignore_index=True).dropna(subset=["normalised_titer"])
    long["is_molecule2"] = (long["molecule"] == 2).astype(int)
    long["collapsed"] = (long["normalised_titer"] < collapse_threshold).astype(int)
    merged = long.merge(features, on="symbol", how="inner")
    return merged
