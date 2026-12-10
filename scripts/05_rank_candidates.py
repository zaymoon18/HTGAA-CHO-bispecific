"""Rank the candidate programmes under explicit, separately reported objectives.

The individual objectives are kept and written out before any of them is
combined. Three are carried:

  host effect        how far the programme is predicted or associated to move
                     production, in rank space within its evidence tier
  product support    how much the programme supports the folding and secretory
                     capacity that GDPa4 shows is the limiting axis for
                     bispecifics
  viability          one minus the combined probability that the programme
                     abolishes production

The composite is reported alongside them, with the trade-off weight taken from
the measured GDPa4 format penalty and then varied, so no candidate depends on
one arbitrary weighting.

Run:  python scripts/05_rank_candidates.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import (CANDIDATES, PREDICTIONS, PROCESSED, SEED,  # noqa: E402
                       VALIDATION, ensure_dirs)
from src.product_objective import (format_penalty_table, folding_pressure,  # noqa: E402
                                   trade_off_weight, yield_quality_coupling)

TOP_N = 20
# A shortlist meant for bench work should not be one strong gene paired with
# nineteen partners, so each gene may appear a limited number of times. This
# changes which programmes are listed, never their scores.
MAX_PER_GENE = 3
LAMBDA_SWEEP = (0.0, 0.25, 0.5, 0.75, 1.0)
REDUNDANCY_SWEEP = (0.0, 0.25, 0.5, 1.0)
FITTED_REDUNDANCY = 0.5   # value used when the search was enumerated

# How much of the host axis the observational manufacturing-state model is
# allowed to decide, against the perturbation-grounded titre estimate.
#
# There is no scale on which the two can be calibrated against each other. The
# perturbation model predicts a gene's knockout outcome and is scored per gene;
# Component C predicts a culture's phenotype and is scored per culture. Setting
# this weight from the ratio of their held-out correlations would assert an
# equivalence between two different quantities, so it is not done.
#
# The default is instead a declared cap, and it follows the rule the whole
# project runs on: observational evidence may refine the order of candidates
# that perturbation data already support, and may not outvote it. It is swept
# from 0 to 1 below, alongside lambda and the redundancy penalty, and the
# shortlist's stability across that sweep is reported.
MU_DEFAULT = 0.25
MU_SWEEP = (0.0, 0.25, 0.5, 0.75, 1.0)


def pct(series: pd.Series) -> pd.Series:
    """Percentile within the whole search, so objectives share a 0-1 scale."""
    return series.rank(pct=True, method="average")


def composite(df: pd.DataFrame, lam: float, effect_rank: pd.Series,
              mu: float = MU_DEFAULT) -> pd.Series:
    """Weighted blend of host effect and product support, scaled by viability.

    Viability enters multiplicatively rather than as another weighted term: a
    programme that stops the cell producing cannot be traded off against
    product quality, it simply fails.

    Objectives are ranked *within* each direction stratum. Ranking across
    strata would let activation programmes win purely because a knockout
    screen cannot measure the risk of forcing a gene up: unknown risk would
    score as zero risk, so the least-evidenced programmes would come top. That
    is a property of what was measured, not of the biology, so the strata are
    compared only within themselves and reported separately.
    """
    host = effect_rank.groupby(df["stratum"]).rank(pct=True, method="average")
    support = df["product_support"].groupby(df["stratum"]).rank(
        pct=True, method="average")

    # The observational manufacturing-state axis shares the host side of the
    # trade-off with the perturbation estimate, because both speak about the
    # host cell rather than about the product.
    #
    # Only part of the candidate pool is on the GSE30321 array, so most
    # programmes have no score on this axis. Those are scored on the
    # perturbation estimate alone: mu is set to zero for them rather than
    # giving them a mid-range placeholder, which would read as neutral
    # evidence where there is none and would move them relative to
    # programmes that really were measured as mid-range.
    #
    # It is ranked within evidence grade as well as within stratum, for the
    # same reason the host effect is ranked within tier: an observational axis
    # should order candidates against others of the same evidential standing.
    #
    # Stated honestly, this is a safeguard and not a correction. In the
    # shipped configuration it moves composite scores by less than 0.001 and
    # changes no member of the shortlist. It was added after programmes
    # containing Myc *up* were found to outrank programmes containing Myc
    # *down* on this axis, and it did NOT reverse that -- see the note in
    # DECISIONS.md section 17, which reports the outcome rather than tuning
    # it away. It is kept because the normalisation is right, not because it
    # fixed anything.
    state = df["manufacturing_support"].groupby(
        [df["stratum"], df["min_evidence_grade"]]).rank(
            pct=True, method="average")
    mu_eff = np.where(state.notna(), mu, 0.0)
    host_axis = (1 - mu_eff) * host + mu_eff * state.fillna(0.0)

    return ((1 - lam) * host_axis + lam * support) * (
        1 - df["combined_collapse_risk"])


def pareto_front(objectives: np.ndarray, sample_cap: int = 60000,
                 seed: int = 0) -> np.ndarray:
    """Indices of non-dominated rows (all objectives oriented higher-is-better).

    The full search is too large for an exact O(n^2) sweep, so the front is
    computed on the strongest subset by summed percentile rank; any row that
    could be on the front is well inside that subset.
    """
    n = len(objectives)
    if n > sample_cap:
        strength = objectives.argsort(axis=0).argsort(axis=0).sum(axis=1)
        subset = np.argsort(strength)[-sample_cap:]
    else:
        subset = np.arange(n)
    pts = objectives[subset]
    order = np.argsort(-pts[:, 0])
    pts, subset = pts[order], subset[order]
    keep, best = [], np.full(pts.shape[1], -np.inf)
    for i in range(len(pts)):
        if not np.any(np.all(pts[:i] >= pts[i], axis=1)
                      & np.any(pts[:i] > pts[i], axis=1)):
            keep.append(i)
        best = np.maximum(best, pts[i])
    return subset[np.array(keep, dtype=int)] if keep else np.array([], dtype=int)


def diversified_top(df: pd.DataFrame, n: int, max_per_gene: int) -> pd.DataFrame:
    """Highest-scoring programmes under a cap on how often a gene may recur."""
    counts: dict[str, int] = {}
    picked = []
    for idx, row in df.sort_values("composite_score", ascending=False).iterrows():
        a, b = row["gene_A"], row["gene_B"]
        if counts.get(a, 0) >= max_per_gene or counts.get(b, 0) >= max_per_gene:
            continue
        counts[a] = counts.get(a, 0) + 1
        counts[b] = counts.get(b, 0) + 1
        picked.append(idx)
        if len(picked) == n:
            break
    return df.loc[picked].copy()


def build_evidence_table(top: pd.DataFrame) -> None:
    """One row per gene per shortlisted candidate, with its supporting evidence.

    Every row records which dataset supports the gene, what kind of evidence it
    is, and where it came from, so each proposal can be traced back to a
    primary source rather than to the ranking alone.
    """
    effects = pd.read_csv(PREDICTIONS / "gene_direction_effects.csv")
    annot = pd.read_csv(PROCESSED / "cho_gene_features.csv")[
        ["symbol", "description"]].drop_duplicates("symbol").set_index("symbol")
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv").set_index("symbol")
    eff = effects[effects["molecule"] == top["molecule"].iloc[0]].set_index(
        ["symbol", "direction"])

    rows = []
    for _, cand in top.iterrows():
        label = (f"{cand['gene_A']}{'UP' if cand['direction_A'] == 'up' else 'DOWN'}"
                 f"+{cand['gene_B']}{'UP' if cand['direction_B'] == 'up' else 'DOWN'}")
        for side in ("A", "B"):
            gene, direction = cand[f"gene_{side}"], cand[f"direction_{side}"]
            e = eff.loc[(gene, direction)]
            measured = (float(screen.loc[gene, "titer_molecule2"])
                        if gene in screen.index else np.nan)
            if e["evidence_tier"] == "measured_knockout_in_cho_screen":
                dataset, accession = "Bauer et al. 2022 arrayed CRISPR screen", "PMC9700384"
                pub = "Synth Biol 7:ysac026"
                doi = "10.1093/synbio/ysac026"
                url = "https://doi.org/10.1093/synbio/ysac026"
                etype = "experimental_perturbation_in_cho"
            elif e["evidence_tier"] == "model_prediction_from_knockout_screen":
                dataset, accession = "Model extrapolation from CHO cell-state features", "n/a"
                pub = "This project (computational)"
                doi = ""
                url = ""
                etype = "computational_prediction"
            else:
                dataset = "GSE217637 fed-batch time course; GSE326386 high/low producers"
                accession = "GSE217637; GSE326386"
                pub = "NCBI GEO"
                doi = ""
                url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217637"
                etype = "observational_transcriptomic"
            rows.append({
                "candidate": label,
                "candidate_rank": int(cand["rank"]),
                "gene": gene,
                "direction": direction,
                "biological_role": annot["description"].get(gene, ""),
                "phenotype_or_process": e.get("selection_reasons", ""),
                "reported_direction_or_effect": (
                    f"knockout -> {measured:.1f}% of control titre (molecule 2)"
                    if etype == "experimental_perturbation_in_cho" and not np.isnan(measured)
                    else f"effect estimate {e['effect_estimate']:+.3f} "
                         f"({e['effect_source']})"),
                "evidence_type": etype,
                "evidence_tier": e["evidence_tier"],
                "product_quality_evidence": e["product_support_source"],
                "dataset": dataset,
                "accession": accession,
                "publication": pub,
                "doi": doi,
                "url": url,
            })
    pd.DataFrame(rows).to_csv(
        CANDIDATES / "candidate_evidence_table.csv", index=False)
    print(f"Evidence table: {len(rows)} gene-level rows for the shortlist")


def main() -> None:
    ensure_dirs()
    programs = pd.read_csv(CANDIDATES / "all_candidate_programs.csv")
    quality = pd.read_csv(PROCESSED / "gdpa4_product_quality.csv")
    effects = pd.read_csv(PREDICTIONS / "gene_direction_effects.csv")

    # ---- product evidence: which axis is limiting for bispecifics ----
    penalties = format_penalty_table(quality)
    lam = trade_off_weight(penalties)
    penalties.to_csv(VALIDATION / "gdpa4_format_penalties.csv", index=False)
    yield_quality_coupling(quality).to_csv(
        VALIDATION / "gdpa4_yield_quality_coupling.csv", index=False)
    print(f"GDPa4 folding pressure: {folding_pressure(penalties):.3f} pooled SD")
    print(f"  -> trade-off weight lambda = {lam:.3f}")

    # ---- individual objectives, kept separate ----
    programs["objective_host_effect"] = pct(programs["combined_effect_rank"])
    programs["objective_product_support"] = pct(programs["product_support"])
    programs["objective_viability"] = 1 - programs["combined_collapse_risk"]
    # Fourth objective: the validated observational state model (Component C).
    # Reported on the same 0-1 scale as the others and left empty where the
    # candidate's genes are not on the GSE30321 array.
    programs["objective_manufacturing_state"] = pct(
        programs["manufacturing_support"])
    n_state = int(programs["objective_manufacturing_state"].notna().sum())
    print(f"Manufacturing-state objective available for {n_state:,} of "
          f"{len(programs):,} programmes "
          f"({100 * n_state / len(programs):.1f}%)")
    programs["composite_score"] = composite(
        programs, lam, programs["combined_effect_rank"], MU_DEFAULT)

    # ---- Pareto analysis ----
    # Two fronts are computed rather than one. The three-objective front runs
    # over every programme and is the one comparable to earlier versions of
    # this analysis. The four-objective front adds the manufacturing-state
    # axis and is computed only among programmes that actually have a score on
    # it: filling the missing ones with zero would make every programme off
    # the GSE30321 array easier to dominate, which is an artefact of a 1990s
    # array's probe set and not a property of the biology.
    obj = programs[["objective_host_effect", "objective_product_support",
                    "objective_viability"]].to_numpy()
    # The front is computed inside each stratum. Across strata the activation
    # programmes would dominate on viability alone, purely because the risk of
    # forcing a gene up was never measured.
    programs["pareto_optimal"] = 0
    for stratum, sub in programs.groupby("stratum"):
        idx = sub.index.to_numpy()
        front = pareto_front(obj[programs.index.get_indexer(idx)])
        programs.loc[idx[front], "pareto_optimal"] = 1
        print(f"Pareto front ({stratum}): {len(front):,} non-dominated "
              f"of {len(sub):,}")

    # Four-objective front, within the programmes that carry state evidence.
    programs["pareto_optimal_with_state"] = 0
    has_state = programs["objective_manufacturing_state"].notna()
    obj4 = programs.loc[has_state,
                        ["objective_host_effect", "objective_product_support",
                         "objective_viability",
                         "objective_manufacturing_state"]].to_numpy()
    for stratum, sub in programs[has_state].groupby("stratum"):
        rows = programs.index[has_state].get_indexer(sub.index)
        front = pareto_front(obj4[rows])
        programs.loc[sub.index[front], "pareto_optimal_with_state"] = 1
        print(f"Pareto front with state axis ({stratum}): {len(front):,} "
              f"non-dominated of {len(sub):,}")

    # ---- sensitivity of the shortlist to both free parameters ----
    # The redundancy adjustment is linear in its penalty, so alternative
    # penalties are obtained by rescaling rather than re-enumerating.
    base_adj = programs["redundancy_adjustment"]
    sens = []
    # The sweep re-ranks the whole search for every parameter pair, so it runs
    # on a large random sample; the question it answers (does the shortlist
    # move when the weights move) does not need the full enumeration.
    sweep = programs.sample(min(60000, len(programs)), random_state=SEED)
    sweep_adj = base_adj.loc[sweep.index]

    # The reference is the parameterisation the project actually ships: the
    # redundancy penalty the search was enumerated with, lambda as the
    # measured GDPa4 format penalty sets it, and the default mu. Earlier this
    # was whichever corner the loops happened to visit first (penalty 0,
    # lambda 0, mu 0) -- an extreme that ships nothing, so the overlaps were
    # measured against a shortlist no one would quote.
    def shortlist(pen: float, lam_: float, mu: float) -> set:
        eff = sweep["additive_effect_rank"] + sweep_adj * (pen / FITTED_REDUNDANCY)
        sc = composite(sweep, lam_, eff, mu)
        sc = sc[sweep["stratum"] != "activate_activate"]
        return set(sweep.loc[sc.nlargest(TOP_N).index]
                   .apply(lambda r: frozenset(
                       [(r["gene_A"], r["direction_A"]),
                        (r["gene_B"], r["direction_B"])]), axis=1))

    reference = shortlist(FITTED_REDUNDANCY, lam, MU_DEFAULT)
    # lambda as GDPa4 sets it is not a round number, so it is added to the
    # grid explicitly: a sweep that never evaluates the shipped setting cannot
    # say whether the shipped setting is stable.
    lambdas = sorted(set(LAMBDA_SWEEP) | {lam})
    for pen in sorted(set(REDUNDANCY_SWEEP) | {FITTED_REDUNDANCY}):
        eff = sweep["additive_effect_rank"] + sweep_adj * (pen / FITTED_REDUNDANCY)
        for l in lambdas:
            for mu in MU_SWEEP:
                top = shortlist(pen, l, mu)
                sens.append({
                    "redundancy_penalty": pen, "lambda": l, "mu": mu,
                    "is_shipped_parameterisation": bool(
                        pen == FITTED_REDUNDANCY and l == lam
                        and mu == MU_DEFAULT),
                    "overlap_with_reference_top20": len(top & reference)})
    sensitivity = pd.DataFrame(sens)
    sensitivity.to_csv(VALIDATION / "ranking_sensitivity.csv", index=False)
    ov = "overlap_with_reference_top20"
    print(f"Shortlist stability vs the shipped setting (penalty "
          f"{FITTED_REDUNDANCY}, lambda {lam:.3f}, mu {MU_DEFAULT}): overlap "
          f"ranges {sensitivity[ov].min()}-{sensitivity[ov].max()} of {TOP_N}")
    for col in ("mu", "lambda", "redundancy_penalty"):
        g = sensitivity.groupby(col)[ov].agg(["min", "median", "max"])
        print(f"  by {col}: " + "; ".join(
            f"{k}={int(r['min'])}/{int(r['median'])}/{int(r['max'])}"
            for k, r in g.iterrows()) + "   (min/median/max)")

    programs.round(6).to_csv(CANDIDATES / "all_candidate_programs.csv",
                             index=False)

    # ---- shortlists ----
    # Each stratum is ranked and reported on its own, because they do not rest
    # on the same kind of evidence and are not interchangeable.
    for stratum, sub in programs.groupby("stratum"):
        s = sub.nlargest(TOP_N, "composite_score").copy()
        s.insert(0, "rank", range(1, len(s) + 1))
        s.round(6).to_csv(CANDIDATES / f"top20_{stratum}.csv", index=False)
        print(f"  stratum {stratum:18s} n={len(sub):>7,}  "
              f"best composite {sub['composite_score'].max():.3f}")

    # The headline shortlist requires at least one component whose direction
    # was actually perturbed in CHO, so every proposal is anchored to a
    # measured or model-estimated knockout rather than to association alone.
    # Ranking happens within evidence tier, which makes tiers comparable but
    # discards the sign of the effect: a programme whose only grounded
    # component is predicted to *reduce* titre could otherwise reach the top
    # simply by being the least bad member of its tier. The shortlist
    # therefore requires the grounded component to be non-negative.
    grounded = programs[programs["stratum"] != "activate_activate"]
    down_effect = np.where(grounded["direction_A"].eq("down"),
                           grounded["titer_effect_A"],
                           grounded["titer_effect_B"])
    grounded = grounded[np.nan_to_num(down_effect, nan=-1.0) >= 0]
    print(f"Shortlist pool after requiring a non-negative grounded effect: "
          f"{len(grounded):,} programmes")
    top = diversified_top(grounded, TOP_N, MAX_PER_GENE)
    top.insert(0, "rank", range(1, len(top) + 1))

    tier = effects.set_index(["symbol", "direction", "molecule"])["evidence_tier"]
    mol = programs["molecule"].iloc[0]
    top["evidence_tier_A"] = [tier.get((a, d, mol)) for a, d in
                              zip(top["gene_A"], top["direction_A"])]
    top["evidence_tier_B"] = [tier.get((b, d, mol)) for b, d in
                              zip(top["gene_B"], top["direction_B"])]
    top["lambda_used"] = lam
    top["mu_used"] = MU_DEFAULT

    cols = ["rank", "molecule", "stratum", "gene_A", "direction_A",
            "gene_B", "direction_B",
            "objective_host_effect", "objective_product_support",
            "objective_viability", "objective_manufacturing_state",
            "composite_score", "pareto_optimal", "pareto_optimal_with_state",
            "additive_effect_rank", "redundancy_adjustment",
            "combined_effect_rank", "coexpression_abs",
            "product_support", "secretory_support",
            "n_components_with_measured_quality", "proliferation_shift",
            "combined_collapse_risk", "effect_uncertainty_sd",
            "manufacturing_support", "n_components_with_state_evidence",
            "titer_effect_A", "titer_effect_B", "producer_state_score",
            "evidence_tier_A", "evidence_tier_B",
            "n_directions_with_estimable_risk", "min_evidence_grade",
            "evidence_grade_A", "evidence_grade_B", "lambda_used", "mu_used"]
    top[cols].round(6).to_csv(CANDIDATES / "top20_candidates.csv", index=False)
    print(f"\nTop {TOP_N} written; "
          f"{int(top['pareto_optimal'].sum())} of them are Pareto-optimal")

    (CANDIDATES / "ranking_parameters.json").write_text(json.dumps({
        "lambda_from_gdpa4": lam,
        "folding_pressure_pooled_sd": folding_pressure(penalties),
        "lambda_sweep": list(LAMBDA_SWEEP),
        "redundancy_sweep": list(REDUNDANCY_SWEEP),
        "mu_default": MU_DEFAULT,
        "mu_sweep": list(MU_SWEEP),
        "mu_meaning": ("share of the host axis given to the observational "
                       "manufacturing-state model (Component C) against the "
                       "perturbation-grounded titre estimate; set to zero for "
                       "programmes with no state evidence rather than filled "
                       "with a placeholder"),
        "n_programs": int(len(programs)),
        "n_programs_with_state_evidence": n_state,
        "n_pareto_optimal": int(programs["pareto_optimal"].sum()),
        "n_pareto_optimal_with_state_axis": int(
            programs["pareto_optimal_with_state"].sum()),
        "objectives": {
            "host_effect": "PERTURBATIONAL: measured knockout titre where it "
                           "exists, otherwise the k-NN estimate from measured "
                           "neighbours (Component A)",
            "manufacturing_state": "OBSERVATIONAL: validated GSE30321 state "
                                   "-> phenotype model over productivity, "
                                   "growth, viability and metabolic waste "
                                   "(Component C)",
            "product_support": "PRODUCT LAYER: measured product quality under "
                               "the Myc knockout where it exists, otherwise "
                               "the transcriptional proxy, weighted by the "
                               "measured GDPa4 bispecific format penalty "
                               "(Component D)",
            "viability": "one minus the combined probability that the "
                         "programme abolishes production; measured for genes "
                         "the screen perturbed",
        },
        "composite_definition": (
            "((1-lambda)*((1-mu)*pct(host_effect) + mu*pct(state)) + "
            "lambda*pct(product_support)) * (1 - combined_collapse_risk)"),
    }, indent=2))

    build_evidence_table(top)

    print(top[["rank", "gene_A", "direction_A", "gene_B", "direction_B",
               "composite_score", "objective_viability"]].to_string(index=False))


if __name__ == "__main__":
    main()
