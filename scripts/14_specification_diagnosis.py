"""Locate where the validated propagation signal is lost in the model.

Script 11 showed that neighbour-propagated measured effects predict a held-out
gene's measured effect (Spearman +0.203, p=0.0069). Script 12 then fed those
features into the existing hurdle architecture and the full-task score did not
move. Both results cannot be dismissed: the signal is real and the pipeline is
not using it.

This script isolates the step that loses it, by scoring the same genes under
the same folds at four points along the chain:

  A  the propagated feature on its own, no model
  B  a regressor on the augmented features, predicting titre directly
  C  the hurdle composite, (1 - P(collapse)) x predicted titre
  D  the hurdle composite on observational features only

Selection is on out-of-fold Spearman for the full task. Myc is not consulted;
its rank is printed afterwards for reporting only.

Run:  python scripts/14_specification_diagnosis.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.modeling import FEATURES, build_design, classifiers, regressors  # noqa: E402
from src.paths import (COLLAPSE_THRESHOLD, PROCESSED, RAW, SEED,  # noqa: E402
                       VALIDATION, ensure_dirs)
from src.propagation import (FEATURE_NAMES, K_NEIGHBOURS,  # noqa: E402
                             correlation_to_measured, load_log_cpm, propagate)

N_SPLITS = 10
AUGMENTED = FEATURES + FEATURE_NAMES
PRIMARY = 2


def fold_features(design, corr, eff_by_mol, allowed):
    out = design.copy()
    for c in FEATURE_NAMES:
        out[c] = np.nan
    for mol, eff in eff_by_mol.items():
        targets = [g for g in design["symbol"].unique() if g in corr.index]
        prop = propagate(corr, eff, targets, allowed & set(eff.index),
                         K_NEIGHBOURS)
        rows = out.index[out["molecule"] == mol]
        for c in FEATURE_NAMES:
            out.loc[rows, c] = out.loc[rows, "symbol"].map(prop[c]).to_numpy()
    return out


def score(design, pred, label, note=""):
    """Spearman, precision@10 and Myc rank on the primary molecule."""
    m = (design["molecule"] == PRIMARY).to_numpy()
    d = design[m].copy()
    d["pred"] = pred[m]
    d = d.dropna(subset=["pred"])
    rho, p = spearmanr(d["pred"], d["normalised_titer"])
    top = set(d.nlargest(10, "pred")["symbol"])
    true = set(d.nlargest(10, "normalised_titer")["symbol"])
    myc = (int(d["pred"].rank(ascending=False)[d["symbol"] == "Myc"].iloc[0])
           if (d["symbol"] == "Myc").any() else -1)
    print(f"  {label:48s} rho={rho:+.3f} (p={p:.3g})  "
          f"prec@10={len(top & true)/10:.2f}  Myc {myc}/{len(d)}")
    return {"specification": label, "note": note, "spearman": float(rho),
            "p_value": float(p), "precision_at_10": len(top & true) / 10,
            "myc_rank": myc, "n_genes": int(len(d))}


def main() -> None:
    ensure_dirs()
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    feats = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    design = build_design(screen, feats, COLLAPSE_THRESHOLD)

    sym_to_id = {}
    for _, r in feats.iterrows():
        sym_to_id.setdefault(str(r["symbol"]), str(r["gene_id"]))
    log_cpm = load_log_cpm(RAW)
    t = screen[~screen["is_control_row"] & screen["symbol"].notna()
               ].drop_duplicates("symbol")
    measured = [s for s in t["symbol"] if s in set(design["symbol"])]
    eff_by_mol = {m: pd.Series(t[f"titer_molecule{m}"].to_numpy(dtype=float),
                               index=t["symbol"]).dropna() for m in (1, 2)}
    corr = correlation_to_measured(log_cpm, measured, measured, sym_to_id)

    groups = design["symbol"].to_numpy()
    y = design["normalised_titer"].to_numpy(dtype=float)
    y_cls = design["collapsed"].to_numpy()
    keep = (design["collapsed"] == 0).to_numpy()
    splits = list(GroupKFold(n_splits=N_SPLITS).split(design, y_cls, groups))

    raw_feat = np.full(len(design), np.nan)
    pred_direct = {n: np.full(len(design), np.nan)
                   for n in ("ridge", "elasticnet", "random_forest")}
    pred_nocollapse = np.full(len(design), np.nan)
    prob = np.full(len(design), np.nan)

    for tr, te in splits:
        d = fold_features(design, corr, eff_by_mol, set(groups[tr]))
        med = d.iloc[tr][AUGMENTED].median()
        X = d[AUGMENTED].fillna(med)
        raw_feat[te] = X.iloc[te][f"nb{K_NEIGHBOURS}_wmean"].to_numpy()

        # B: regressor on ALL training rows, predicting titre directly
        for n in pred_direct:
            r = regressors(SEED)[n].fit(X.iloc[tr], y[tr])
            pred_direct[n][te] = r.predict(X.iloc[te])

        # C: hurdle parts
        c = classifiers(SEED)["random_forest"].fit(X.iloc[tr], y_cls[tr])
        prob[te] = c.predict_proba(X.iloc[te])[:, 1]
        tr_ok = tr[keep[tr]]
        r = regressors(SEED)["elasticnet"].fit(X.iloc[tr_ok], y[tr_ok])
        pred_nocollapse[te] = r.predict(X.iloc[te])

    print("\nWhere the signal survives (out-of-fold, molecule 2):")
    rows = [
        score(design, raw_feat, "A  propagated feature alone, no model",
              "validated in script 11"),
    ]
    for n, p in pred_direct.items():
        rows.append(score(design, p, f"B  {n} on augmented, direct titre",
                          "regressor fitted on all rows"))
    rows.append(score(design, (1 - prob) * pred_nocollapse,
                      "C  hurdle composite, augmented",
                      "non-collapsed regressor x (1-P(collapse))"))
    rows.append(score(design, pred_nocollapse,
                      "C' non-collapsed regressor only, augmented",
                      "no collapse multiplier"))

    # D: the observational hurdle, for reference on identical folds
    prob_o = np.full(len(design), np.nan)
    pred_o = np.full(len(design), np.nan)
    for tr, te in splits:
        X = design[FEATURES].fillna(design.iloc[tr][FEATURES].median())
        c = classifiers(SEED)["random_forest"].fit(X.iloc[tr], y_cls[tr])
        prob_o[te] = c.predict_proba(X.iloc[te])[:, 1]
        tr_ok = tr[keep[tr]]
        r = regressors(SEED)["elasticnet"].fit(X.iloc[tr_ok], y[tr_ok])
        pred_o[te] = r.predict(X.iloc[te])
    rows.append(score(design, (1 - prob_o) * pred_o,
                      "D  hurdle composite, observational only",
                      "the pipeline as it stood"))

    best = max(rows, key=lambda r: r["spearman"])
    out = {
        "question": "At which step is the validated propagation signal lost?",
        "specifications": rows,
        "best_specification": best["specification"],
        "best_spearman": best["spearman"],
        "selection_rule": ("highest out-of-fold Spearman on the full task; "
                           "Myc rank was not used to select anything"),
    }
    (VALIDATION / "specification_diagnosis.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nbest specification: {best['specification']} "
          f"(rho={best['spearman']:+.3f}, p={best['p_value']:.3g})")


if __name__ == "__main__":
    main()
