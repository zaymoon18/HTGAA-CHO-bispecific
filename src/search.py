"""Candidate selection and the two-gene combinatorial search.

Evidence tiers are kept explicit throughout, because the two perturbation
directions do not rest on the same kind of data:

  repression / knockout (down)
      The screen that supplies the labels is a knockout screen, so a model
      trained on it estimates the effect of losing a gene. These predictions
      are model outputs grounded in measured perturbations.

  activation / overexpression (up)
      No public CHO dataset measured here perturbs these genes upwards and
      reads out bispecific titre. The evidence for an up direction is
      therefore observational: the gene is higher in high-producing clones and
      in the production phase of fed-batch. That is an association in a
      transcriptome, not a measured effect of forcing the gene up.

The two are never averaged on one numeric scale. Each is converted to a rank
within its own tier, and the tier is carried into every output table.
"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd

from src.paths import COLLAPSE_THRESHOLD as COLLAPSE_PCT

DIRECTIONS = ("up", "down")

# Evidence tier labels, written into every results table, strongest first.
TIER_MEASURED = "measured_knockout_in_cho_screen"
TIER_PERTURBATION = "model_prediction_from_knockout_screen"
TIER_OBSERVATIONAL = "observational_transcriptomic_association"

# Ordinal evidence grade used to keep weak evidence from outranking strong
# evidence simply because less is known about it.
TIER_GRADE = {TIER_MEASURED: 3, TIER_PERTURBATION: 2, TIER_OBSERVATIONAL: 1}

# Shift in a measured product-quality attribute, in units of the spread of
# that attribute across control molecules, at which quality is treated as
# fully degraded. A shift of one control-molecule standard deviation is the
# point at which a perturbation moves the product as much as switching
# molecule does. Used only for genes that actually have such measurements.
QUALITY_TOLERANCE = 1.0


def select_candidate_pool(features: pd.DataFrame, screen: pd.DataFrame,
                          min_samples_expressed: int = 30,
                          lfc_quantile: float = 0.995,
                          corr_quantile: float = 0.995) -> pd.DataFrame:
    """Choose the genes the search is allowed to propose.

    A gene qualifies if it is reliably expressed in CHO and carries at least
    one piece of supporting evidence:
      * it was perturbed in the arrayed screen, or
      * it separates high- from low-producing clones consistently across all
        three independent molecules, or
      * it moves strongly across the fed-batch growth-to-production shift, or
      * it is strongly tied to the secretory/UPR or proliferation module.

    Restricting the pool this way keeps the search interpretable and keeps
    every proposal traceable to a reason for being considered.
    """
    f = features[features["gene_type"].eq("protein-coding")].copy()
    f = f[f["n_samples_expressed"].ge(min_samples_expressed)]

    screened = set(screen.loc[screen["symbol"].notna(), "symbol"])

    hv_thr = f["lfc_high_vs_low_mean"].abs().quantile(lfc_quantile)
    fb_thr = f["lfc_late_vs_early"].abs().quantile(lfc_quantile)
    sec_thr = f["corr_secretory_upr"].abs().quantile(corr_quantile)
    pro_thr = f["corr_proliferation"].abs().quantile(corr_quantile)

    reasons = {
        "in_crispr_screen": f["symbol"].isin(screened),
        "consistent_high_vs_low_producer": (
            f["lfc_high_vs_low_mean"].abs().ge(hv_thr)
            & f["high_vs_low_sign_consistency"].eq(3)),
        "fedbatch_state_shift": f["lfc_late_vs_early"].abs().ge(fb_thr),
        "secretory_upr_module": f["corr_secretory_upr"].abs().ge(sec_thr),
        "proliferation_module": f["corr_proliferation"].abs().ge(pro_thr),
    }
    for name, mask in reasons.items():
        f[f"reason_{name}"] = mask.fillna(False).astype(int)
    reason_cols = [f"reason_{n}" for n in reasons]
    f["n_reasons"] = f[reason_cols].sum(axis=1)
    pool = f[f["n_reasons"] > 0].copy()
    pool["selection_reasons"] = pool[reason_cols].apply(
        lambda r: "|".join(c.replace("reason_", "")
                           for c in reason_cols if r[c] == 1), axis=1)
    return pool


def gene_direction_effects(pool: pd.DataFrame, feature_cols: list[str],
                           clf, reg, boot_models, molecule: int,
                           measured: pd.DataFrame | None = None,
                           measured_quality: dict[str, float] | None = None,
                           collapse_value: float = 0.0,
                           sd_column: str | None = None,
                           state_scores: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per gene and per direction, the effect estimate and its evidence tier.

    For the down direction the model gives an expected normalised titre that
    folds in the probability the knockout abolishes production entirely:

        E[titre] = (1 - P(collapse)) * titre_if_no_collapse

    For the up direction there is no perturbation model, so the estimate is a
    standardised observational score and the titre columns are left empty
    rather than filled with a number the data cannot support.
    """
    X = pool[[c for c in feature_cols if c != "is_molecule2"]].copy()
    X["is_molecule2"] = int(molecule == 2)
    X = X[feature_cols]   # same column order the models were fitted with

    p_collapse = clf.predict_proba(X)[:, 1]
    titer_if_ok = reg.predict(X)
    expected = (1 - p_collapse) * titer_if_ok + p_collapse * collapse_value

    # Uncertainty. A neighbourhood estimator carries its own spread, computed
    # by resampling the neighbours that produced the estimate, so that is used
    # directly when the caller supplies it. Otherwise the spread comes from
    # refitting the model over resampled genes.
    if sd_column is not None:
        expected_sd = np.asarray(pool[sd_column], dtype=float)
    else:
        boot = np.vstack([
            (1 - mc.predict_proba(X)[:, 1]) * mr.predict(X)
            + mc.predict_proba(X)[:, 1] * collapse_value
            for mc, mr in boot_models])
        expected_sd = boot.std(axis=0)

    # Observational producer-state score: positive means the gene is higher in
    # high producers and rises into the production phase. Sign consistency
    # across the three molecules scales the clone-based term.
    hv = pool["lfc_high_vs_low_mean"].fillna(0.0).to_numpy()
    cons = pool["high_vs_low_sign_consistency"].fillna(0.0).to_numpy() / 3.0
    fb = pool["lfc_late_vs_early"].fillna(0.0).to_numpy()
    producer_state = _z(hv * cons) + _z(fb)

    rows = []
    for direction in DIRECTIONS:
        d = pd.DataFrame({
            "symbol": pool["symbol"].to_numpy(),
            "direction": direction,
            "molecule": molecule,
        })
        if direction == "down":
            d["p_collapse"] = p_collapse
            d["pred_titer_if_no_collapse"] = titer_if_ok
            d["model_expected_titer"] = expected
            d["expected_titer_sd"] = expected_sd

            # Where the gene was actually knocked out in the screen, the
            # measured titre replaces the model prediction. The model exists
            # to extend the search to genes nobody has perturbed, not to
            # overwrite a real measurement with a weaker estimate.
            meas = (pool["symbol"].map(measured).to_numpy(dtype=float)
                    if measured is not None
                    else np.full(len(pool), np.nan))
            has_meas = ~np.isnan(meas)
            titer = np.where(has_meas, meas, expected)
            d["measured_normalised_titer"] = meas
            d["expected_normalised_titer"] = titer
            d["titer_effect_vs_control"] = titer - 100.0
            d["effect_estimate"] = titer - 100.0
            d["effect_source"] = np.where(
                has_meas, "measured_in_screen", "model_extrapolation")
            d["evidence_tier"] = np.where(
                has_meas, TIER_MEASURED, TIER_PERTURBATION)
            # A measured knockout needs no collapse model, and its observed
            # titre already reflects whether production survived.
            d["expected_titer_sd"] = np.where(has_meas, 0.0, expected_sd)

            # The same rule has to govern risk, not only the effect. Where the
            # knockout was actually performed, whether production survived is
            # an observation, so the measurement replaces the model's estimate.
            # Leaving the model estimate here contradicted decision 3 and was
            # not harmless: across the 163 measured genes the model's risk
            # correlated with the observed collapse at only 0.14, it assigned
            # above-0.1 risk to 59 knockouts that demonstrably did not
            # collapse, and it gave every one of the 17 knockouts that did
            # collapse a risk below 0.3. Measured genes were therefore being
            # penalised, or excused, against the evidence.
            d["p_collapse"] = np.where(
                has_meas, (meas < COLLAPSE_PCT).astype(float), p_collapse)
            d["risk_estimable"] = 1
        else:
            d["evidence_tier"] = TIER_OBSERVATIONAL
            d["effect_source"] = "observational_only"
            d["p_collapse"] = np.nan
            d["pred_titer_if_no_collapse"] = np.nan
            d["model_expected_titer"] = np.nan
            d["measured_normalised_titer"] = np.nan
            d["expected_normalised_titer"] = np.nan
            d["expected_titer_sd"] = np.nan
            d["titer_effect_vs_control"] = np.nan
            d["effect_estimate"] = producer_state
            # A knockout screen says nothing about the cost of forcing a gene
            # up, so this risk is unknown rather than zero.
            d["risk_estimable"] = 0

        # Measured product quality, where a published control-vs-perturbation
        # comparison exists for this gene in this direction. Nothing is
        # imputed: genes without such a measurement are left empty and fall
        # back to the transcriptional proxy in the ranking step.
        if direction == "down" and measured_quality:
            d["measured_quality_abs_change"] = (
                pool["symbol"].map(measured_quality).to_numpy(dtype=float))
        else:
            d["measured_quality_abs_change"] = np.nan
        d["has_measured_product_quality"] = (
            d["measured_quality_abs_change"].notna().astype(int))

        sign = 1.0 if direction == "up" else -1.0
        d["secretory_support"] = sign * pool["corr_secretory_upr"].fillna(0).to_numpy()
        d["proliferation_shift"] = sign * pool["corr_proliferation"].fillna(0).to_numpy()
        d["producer_state_score"] = sign * producer_state

        # Component C: the validated state -> manufacturing-phenotype model.
        #
        # The score says that cultures in which this gene sits high are
        # cultures that produce more, grow better, stay viable and waste less.
        # Forcing the gene up therefore points the same way as the score;
        # knocking it out points the opposite way, which is what the sign
        # flip encodes. That is an extrapolation from an association, and it
        # is why this quantity is carried as its own objective with its own
        # evidence tier instead of being folded into the titre estimate.
        #
        # Genes absent from GPL13791 get no score. They are not given the
        # cohort average, because an average would read as neutral evidence
        # where there is in fact none, and most of the candidate pool is in
        # that position.
        if state_scores is not None and len(state_scores):
            for col in state_scores.columns:
                name = ("manufacturing_support" if col == "state_score"
                        else f"manufacturing_{col[len('state_'):]}")
                d[name] = sign * pool["symbol"].map(
                    state_scores[col]).to_numpy(dtype=float)
        else:
            d["manufacturing_support"] = np.nan
        d["manufacturing_state_estimable"] = (
            d["manufacturing_support"].notna().astype(int))
        rows.append(d)

    out = pd.concat(rows, ignore_index=True)
    # Rank within evidence tier so the two tiers are comparable in rank space
    # without ever being averaged on one physical scale.
    out["effect_percentile"] = (
        out.groupby("evidence_tier")["effect_estimate"]
        .rank(pct=True, method="average"))

    # Product-support objective on a common 0-1 scale, but never from a
    # common source. Where product quality was actually measured for this
    # perturbation, the measurement is used; otherwise the transcriptional
    # proxy stands in, and the source is recorded either way.
    proxy = out["secretory_support"].rank(pct=True, method="average")
    measured_support = 1.0 - np.minimum(
        1.0, out["measured_quality_abs_change"] / QUALITY_TOLERANCE)
    out["product_support"] = measured_support.fillna(proxy)
    out["product_support_source"] = np.where(
        out["has_measured_product_quality"].eq(1),
        "measured_product_quality", "transcriptional_proxy")
    return out


def _z(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    sd = np.nanstd(x)
    return (x - np.nanmean(x)) / sd if sd > 0 else np.zeros_like(x)


def coexpression_matrix(log_cpm: pd.DataFrame, symbols: list[str],
                        id_to_symbol: dict[str, str]) -> pd.DataFrame:
    """Gene-gene correlation across the fed-batch samples, for the pool only.

    Used as a redundancy signal: two genes that move together across the whole
    time course are more likely to act on the same process, so combining them
    is less likely to add independent benefit.
    """
    sym_to_id = {}
    for gid, sym in id_to_symbol.items():
        sym_to_id.setdefault(sym, gid)
    ids = [sym_to_id[s] for s in symbols if s in sym_to_id and sym_to_id[s] in log_cpm.index]
    kept = [s for s in symbols if s in sym_to_id and sym_to_id[s] in log_cpm.index]
    sub = log_cpm.loc[ids]
    corr = np.corrcoef(sub.to_numpy())
    return pd.DataFrame(corr, index=kept, columns=kept)


def enumerate_programs(effects: pd.DataFrame, coexpr: pd.DataFrame,
                       redundancy_penalty: float) -> pd.DataFrame:
    """Every unordered gene pair in all four direction combinations.

    Combination rule and its assumptions, stated plainly:

      * The screen perturbed one gene at a time, so it contains no measured
        epistasis. Single-gene effects are therefore combined additively; this
        is an assumption, not a fitted interaction.
      * The additive sum is reduced by a redundancy term proportional to how
        strongly the two genes are co-expressed. This encodes the expectation
        that two genes in the same programme overlap in effect. It is a prior,
        and the ranking is reported with it varied.
      * Collapse risks are combined as independent events. Independence is
        also an assumption and is flagged per candidate.

    Nothing here is called synergy: the data cannot establish synergy.
    """
    eff = effects.set_index(["symbol", "direction"])
    symbols = sorted(set(effects["symbol"]) & set(coexpr.index))
    idx = {s: i for i, s in enumerate(symbols)}
    C = coexpr.loc[symbols, symbols].to_numpy()

    eff = eff.assign(evidence_grade=eff["evidence_tier"].map(TIER_GRADE))
    cols = ["effect_percentile", "product_support", "proliferation_shift",
            "p_collapse", "expected_titer_sd", "titer_effect_vs_control",
            "producer_state_score", "risk_estimable", "evidence_grade",
            "secretory_support", "has_measured_product_quality",
            "manufacturing_support", "manufacturing_state_estimable"]
    for c in ("manufacturing_support", "manufacturing_state_estimable"):
        if c not in eff.columns:
            eff[c] = np.nan if c == "manufacturing_support" else 0
    lut = {(s, d): eff.loc[(s, d), cols].to_numpy(dtype=float)
           for s in symbols for d in DIRECTIONS}

    records = []
    for a, b in itertools.combinations(symbols, 2):
        red = abs(C[idx[a], idx[b]])
        for da, db in itertools.product(DIRECTIONS, DIRECTIONS):
            va, vb = lut[(a, da)], lut[(b, db)]
            additive = va[0] + vb[0]
            interaction = -redundancy_penalty * red * min(va[0], vb[0])
            pa = 0.0 if np.isnan(va[3]) else va[3]
            pb = 0.0 if np.isnan(vb[3]) else vb[3]
            sd_a = 0.0 if np.isnan(va[4]) else va[4]
            sd_b = 0.0 if np.isnan(vb[4]) else vb[4]
            # The manufacturing-state axis is a mean over the components that
            # have the evidence, not a sum over both. Summing would reward a
            # pair for having two scored genes and quietly punish a pair whose
            # second gene is simply not on the array.
            ms = [v[11] for v in (va, vb) if np.isfinite(v[11])]
            records.append((
                a, da, b, db,
                additive, interaction, additive + interaction,
                va[1] + vb[1], va[2] + vb[2],
                1.0 - (1.0 - pa) * (1.0 - pb),
                float(np.hypot(sd_a, sd_b)),
                va[5], vb[5], va[6] + vb[6], red,
                int(va[7] + vb[7]), int(va[8]), int(vb[8]),
                va[9] + vb[9], int(va[10] + vb[10]),
                float(np.mean(ms)) if ms else np.nan, len(ms),
            ))

    out = pd.DataFrame.from_records(records, columns=[
        "gene_A", "direction_A", "gene_B", "direction_B",
        "additive_effect_rank", "redundancy_adjustment", "combined_effect_rank",
        "product_support", "proliferation_shift",
        "combined_collapse_risk", "effect_uncertainty_sd",
        "titer_effect_A", "titer_effect_B", "producer_state_score",
        "coexpression_abs", "n_directions_with_estimable_risk",
        "evidence_grade_A", "evidence_grade_B",
        "secretory_support", "n_components_with_measured_quality",
        "manufacturing_support", "n_components_with_state_evidence",
    ])
    # The weakest component determines how much the programme can be trusted.
    out["min_evidence_grade"] = out[["evidence_grade_A",
                                     "evidence_grade_B"]].min(axis=1)
    out["stratum"] = np.where(
        (out["direction_A"] == "down") & (out["direction_B"] == "down"),
        "repress_repress",
        np.where((out["direction_A"] == "up") & (out["direction_B"] == "up"),
                 "activate_activate", "mixed"))
    return out
