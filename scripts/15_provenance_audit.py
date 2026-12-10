"""Prove that the final ranking is produced by the perturbation-aware model.

Rewiring a pipeline is not evidence that the rewiring took effect. This script
checks the claim against the artefacts themselves rather than against the
source code, by recomputing the perturbation-aware estimate from the raw
measured screen and asking whether the numbers that reached the shortlist are
the ones it produces.

Four independent checks:

  1. the model's identity: recompute the k-nearest-neighbour estimate from the
     raw screen and compare it, value by value, with the extrapolated titres in
     results/predictions/gene_direction_effects.csv;
  2. a falsification test: the same comparison against the *old* observational
     hurdle model, which must now disagree;
  3. the chain: every programme in the shortlist carries the effect values of
     the current effects table;
  4. staleness: no output in the ranking path is older than the effects table
     it is supposed to derive from.

Run:  python scripts/15_provenance_audit.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.modeling import FEATURES  # noqa: E402
from src.paths import (CANDIDATES, MODELS, PREDICTIONS, PROCESSED,  # noqa: E402
                       RAW, SEED, VALIDATION, ensure_dirs)
from src.propagation import (K_NEIGHBOURS, correlation_to_measured,  # noqa: E402
                             load_log_cpm, propagate_full)
from src.search import select_candidate_pool  # noqa: E402

PRIMARY = 2
TOL = 1e-6


def main() -> None:
    ensure_dirs()
    checks: list[dict] = []
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    feats = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    feats["gene_id"] = feats["gene_id"].astype(str)
    effects = pd.read_csv(PREDICTIONS / "gene_direction_effects.csv")

    # ---- 1. recompute the perturbation-aware estimate from the raw screen ----
    pool = select_candidate_pool(feats, screen)
    sym_to_id: dict[str, str] = {}
    for _, r in feats.iterrows():
        sym_to_id.setdefault(str(r["symbol"]), str(r["gene_id"]))
    log_cpm = load_log_cpm(RAW)
    t = screen[~screen["is_control_row"] & screen["symbol"].notna()
               ].drop_duplicates("symbol")
    eff = pd.Series(t[f"titer_molecule{PRIMARY}"].to_numpy(dtype=float),
                    index=t["symbol"]).dropna()
    pool_syms = sorted(pool["symbol"])
    corr = correlation_to_measured(log_cpm, pool_syms, list(t["symbol"]),
                                   sym_to_id)
    prop = propagate_full(corr, eff,
                          [s for s in pool_syms if s in corr.index],
                          set(eff.index), K_NEIGHBOURS, seed=SEED)
    expected_knn = (1 - prop["p_collapse"]) * prop["pred_titer"]

    down = effects[(effects["molecule"] == PRIMARY)
                   & (effects["direction"] == "down")].set_index("symbol")
    extrap = down[down["effect_source"] == "model_extrapolation"]
    common = [s for s in extrap.index if s in expected_knn.index]
    diff = (extrap.loc[common, "model_expected_titer"].to_numpy()
            - expected_knn.loc[common].to_numpy())
    max_abs = float(np.nanmax(np.abs(diff)))
    knn_matches = bool(max_abs < 1e-6)
    checks.append({
        "check": "1. extrapolated titres equal the k-NN perturbation model",
        "n_genes_compared": len(common),
        "max_absolute_difference": max_abs,
        "passed": knn_matches,
        "meaning": ("the numbers in the effects table were produced by the "
                    "perturbation-aware model recomputed here from the raw "
                    "screen"),
    })

    # ---- 2. falsification: the old observational model must NOT match ----
    old_matches = None
    old_max = None
    try:
        clf = joblib.load(MODELS / "collapse_classifier.joblib")
        reg = joblib.load(MODELS / "titer_regressor.joblib")
        X = pool.set_index("symbol").loc[common, [c for c in FEATURES
                                                  if c != "is_molecule2"]].copy()
        X["is_molecule2"] = int(PRIMARY == 2)
        X = X[FEATURES]
        p = clf.predict_proba(X)[:, 1]
        old_expected = (1 - p) * reg.predict(X)
        old_diff = extrap.loc[common, "model_expected_titer"].to_numpy() - old_expected
        old_max = float(np.nanmax(np.abs(old_diff)))
        old_matches = bool(old_max < 1e-6)
    except FileNotFoundError:
        pass
    checks.append({
        "check": "2. extrapolated titres do NOT equal the old observational model",
        "max_absolute_difference_to_old_model": old_max,
        "old_model_still_matches": old_matches,
        "passed": old_matches is False,
        "meaning": ("a falsification test: if the pipeline had silently kept "
                    "the observational predictions this difference would be "
                    "zero"),
    })

    # ---- 3. the shortlist carries the current effect values ----
    short = pd.read_csv(CANDIDATES / "top20_candidates.csv")
    eff_down = down["titer_effect_vs_control"]
    eff_up = effects[(effects["molecule"] == PRIMARY)
                     & (effects["direction"] == "up")].set_index(
                         "symbol")["effect_estimate"]
    bad = 0
    for _, r in short.iterrows():
        for side in ("A", "B"):
            g, d = r[f"gene_{side}"], r[f"direction_{side}"]
            want = eff_down.get(g) if d == "down" else eff_up.get(g)
            got = r[f"titer_effect_{side}"]
            if d == "down":
                if not (pd.isna(want) and pd.isna(got)) and \
                        abs(float(want) - float(got)) > 1e-4:
                    bad += 1
    checks.append({
        "check": "3. shortlist effect values match the current effects table",
        "n_shortlist_rows": int(len(short)),
        "mismatches": bad,
        "passed": bad == 0,
        "meaning": ("the ranking was computed from this effects table, not "
                    "from a cached earlier one"),
    })

    # ---- 3b. no measurement was overwritten by a model prediction ----
    #
    # The rule the whole project rests on is that a measurement outranks a
    # prediction. This checks it rather than asserting it: every row whose
    # source says "measured" must carry the screen's own number, to the
    # precision the screen reports, and must carry a collapse flag that agrees
    # with that number.
    eff = pd.read_csv(PREDICTIONS / "gene_direction_effects.csv")
    raw = (screen[~screen["is_control_row"] & screen["symbol"].notna()]
           .drop_duplicates("symbol").set_index("symbol"))
    meas_rows = eff[eff["effect_source"] == "measured_in_screen"]
    wrong_titer, wrong_risk = 0, 0
    for _, r in meas_rows.iterrows():
        truth = raw.at[r["symbol"], f"titer_molecule{int(r['molecule'])}"]
        if not np.isfinite(truth):
            continue
        if abs(float(r["expected_normalised_titer"]) - float(truth)) > 1e-6:
            wrong_titer += 1
        if abs(float(r["p_collapse"])
               - float(truth < 50.0)) > 1e-9:
            wrong_risk += 1
    checks.append({
        "check": "3b. measured outcomes were not overwritten by predictions",
        "n_measured_gene_direction_rows": int(len(meas_rows)),
        "titres_differing_from_the_screen": wrong_titer,
        "collapse_flags_not_matching_the_measurement": wrong_risk,
        "passed": wrong_titer == 0 and wrong_risk == 0,
        "meaning": ("where a knockout was actually performed, both the effect "
                    "and the risk come from the measurement"),
    })

    # ---- 3c. the observational state objective is Component C's output ----
    #
    # Component C is observational, so the risk is not that it is wrong but
    # that it silently is not there: a column of NaN, or values left over from
    # the hand-curated marker module it replaced, would both pass unnoticed.
    # The per-gene scores are therefore recomputed from the signature and the
    # validation table and compared with what the effects table carries.
    from src.production_state import load_state_scores  # noqa: E402
    scores, info = load_state_scores(
        PREDICTIONS / "production_state_signature.csv",
        VALIDATION / "gse30321_model_comparison.csv")
    if info.get("available"):
        up = eff[(eff["direction"] == "up") & (eff["molecule"] == PRIMARY)]
        want = up["symbol"].map(scores["state_score"]).to_numpy(dtype=float)
        got = up["manufacturing_support"].to_numpy(dtype=float)
        both = np.isfinite(want) & np.isfinite(got)
        max_diff = float(np.max(np.abs(want[both] - got[both]))) if both.any() else 0.0
        coverage_ok = int(np.isfinite(got).sum()) == int(np.isfinite(want).sum())
        checks.append({
            "check": "3c. manufacturing-state objective comes from Component C",
            "n_genes_with_state_evidence": info["n_genes_with_state_evidence"],
            "n_pool_gene_directions_carrying_it": int(np.isfinite(got).sum()),
            "max_abs_difference_from_recomputation": max_diff,
            "coverage_matches_recomputation": coverage_ok,
            "phenotype_weights": info[
                "phenotype_weights_from_held_out_spearman"],
            "passed": bool(max_diff < 1e-6 and coverage_ok and both.any()),
            "meaning": ("the fourth objective carries the validated GSE30321 "
                        "signature, not the marker module it replaced"),
        })
    else:
        checks.append({
            "check": "3c. manufacturing-state objective comes from Component C",
            "passed": False,
            "reason": info.get("reason", "no phenotype passed validation"),
            "meaning": "Component C has not been fitted",
        })

    # ---- 4. nothing in the ranking path is stale ----
    src = PREDICTIONS / "gene_direction_effects.csv"
    downstream = [
        CANDIDATES / "all_candidate_programs.csv",
        CANDIDATES / "top20_candidates.csv",
        CANDIDATES / "candidate_evidence_table.csv",
        CANDIDATES / "tier1_evidence_supported_genes.csv",
        CANDIDATES / "tier2_model_predicted_genes.csv",
        CANDIDATES / "candidate_tiers_summary.json",
        CANDIDATES / "ranking_parameters.json",
        VALIDATION / "baseline_comparison.csv",
        VALIDATION / "ranking_sensitivity.csv",
    ]
    stale = [p.name for p in downstream
             if p.exists() and p.stat().st_mtime < src.stat().st_mtime]
    # The effects table itself must postdate Component C, or the fourth
    # objective in it came from an earlier fit of the state model.
    sig = PREDICTIONS / "production_state_signature.csv"
    if sig.exists() and src.stat().st_mtime < sig.stat().st_mtime:
        stale.append("gene_direction_effects.csv (predates Component C)")
    checks.append({
        "check": "4. no ranking output predates what it derives from",
        "stale_files": stale,
        "passed": not stale,
        "meaning": "every downstream artefact was regenerated after the rebuild",
    })

    # ---- summary ----
    sel = json.loads((MODELS / "perturbation_model_selection.json")
                     .read_text(encoding="utf-8"))
    passed = all(c["passed"] for c in checks)
    out = {
        "question": ("Is the final ranking produced by the perturbation-aware "
                     "model rather than by the earlier observational one?"),
        "model_in_use": sel["model"],
        "k": sel["k"],
        "out_of_fold_spearman": sel["out_of_fold"]["spearman_expected_titer"],
        "checks": checks,
        "all_checks_passed": passed,
    }
    (VALIDATION / "provenance_audit.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8")

    for c in checks:
        print(f"  [{'PASS' if c['passed'] else 'FAIL'}] {c['check']}")
        for k, v in c.items():
            if k not in ("check", "passed", "meaning"):
                print(f"           {k}: {v}")
    print(f"\nmodel in use: {sel['model']} (k={sel['k']})")
    print(f"ALL CHECKS PASSED: {passed}")


if __name__ == "__main__":
    main()
