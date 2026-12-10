"""EXPLORATORY three-gene programme search / DESIGN HYPOTHESIS.

This is not a result. It is a design-space exploration layered on top of the
validated two-gene pipeline, and it is held to a different standard:

  * No model is trained here. No experimental three-way perturbation data
    exists anywhere in this project, so there is nothing a triple-outcome
    model could be fitted to or validated against.
  * Component A (perturbation-aware k-NN estimator) and Component C
    (production-state model) are REUSED through their written per-gene
    outputs. Neither is rebuilt, refitted or modified.
  * The two-gene combination rule (formulation A) is extended to three
    components. The extension is declared below and its one free choice is
    reported under both settings.
  * Nothing in the validated pipeline is read-modify-written. Every file this
    script writes is new and carries the `triple_` prefix.

WHY A TRIPLE SCORE IS NOT COMPARABLE TO A PAIR SCORE
----------------------------------------------------
The composite in `scripts/05_rank_candidates.py` ranks each objective as a
percentile *within the search population*. The triple search is a different
and much smaller population (39 genes, 8 direction combinations), so a triple
composite of 0.99 and a pair composite of 0.99 do not mean the same thing.
Triple composites order triples against other triples and nothing else. They
are never merged with, compared to, or substituted for the validated two-gene
ranking, and the two-gene files are not touched.

No triple is described as synergistic, epistatic or validated. "Complementary
modules" is an engineering rationale for what a circuit is *intended* to
construct, not a claim about what it would do.

Outputs (all new):
  results/candidates/triple_gene_set.csv
  results/candidates/triple_programs_scored.csv          (all scored triples)
  results/candidates/triple_presentation_circuits.csv    (the selected few)
  results/candidates/triple_exploration_summary.json
"""

from __future__ import annotations

import importlib.util
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.paths import CANDIDATES, PREDICTIONS, PROCESSED, RAW  # noqa: E402
from src.propagation import load_log_cpm  # noqa: E402
from src.search import TIER_GRADE, coexpression_matrix  # noqa: E402

# Settings copied from the validated two-gene run so the extension starts from
# the same parameterisation. They are read, never rewritten.
PRIMARY_MOLECULE = 2
REDUNDANCY_PENALTY = 0.5
LAMBDA = 0.519
MU = 0.25
DIRECTIONS = ("up", "down")

# The one free choice in extending formulation A to three components.
#   mean  - the within-set redundancy is the MEAN of the three pairwise
#           redundancies. At two components this reduces to the validated
#           pair formula exactly, and the penalty does not grow with set size.
#           This is the primary setting.
#   sum   - the three pairwise redundancies are summed, as a sensitivity. This
#           makes the penalty grow quadratically with the number of
#           components, so part of what it measures is set size rather than
#           redundancy. Reported, not shipped.
NORMALISATIONS = ("mean", "sum")
PRIMARY_NORMALISATION = "mean"


def load_interpretation_layer():
    """Reuse script 23's declared annotation tables. Nothing is recomputed."""
    spec = importlib.util.spec_from_file_location(
        "interp", ROOT / "scripts" / "23_biological_circuit_interpretation.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_gene_set(interp) -> pd.DataFrame:
    """The focused gene set, by a declared rule rather than by hand-picking.

    Rule: every gene that appears in the two-gene candidate reports AND
    carries a biological module annotation. Unannotated LOC loci are excluded,
    because a triple is being assessed on the modules its components cover and
    an unannotated locus contributes no module. The exclusion is recorded.

    This deliberately avoids choosing genes by their own scores. Selecting the
    highest-scoring genes and then reporting that the resulting triples score
    highly would be circular.
    """
    ann = pd.read_csv(CANDIDATES / "circuit_gene_annotation.csv")
    pres = pd.read_csv(CANDIDATES / "circuit_presentation_programs.csv")

    appearances = {}
    for _, r in pres.iterrows():
        for side in ("A", "B"):
            appearances.setdefault(r[f"gene_{side}"], set()).add(
                r["presentation_category"])

    ann["in_presentation_selection"] = ann["gene"].map(
        lambda g: g in appearances)
    ann["presentation_categories"] = ann["gene"].map(
        lambda g: "; ".join(sorted(appearances.get(g, ()))) or "")
    ann["selection_rule"] = np.where(
        ann["bio_annotated"],
        "appears in the two-gene candidate reports and carries a module annotation",
        "EXCLUDED: unannotated locus, contributes no module")
    ann["in_triple_gene_set"] = ann["bio_annotated"]
    return ann


def effect_lookup(genes: list[str]) -> dict:
    """Per gene+direction quantities, read from the validated Component A and
    Component C outputs. Nothing here is refitted."""
    eff = pd.read_csv(PREDICTIONS / "gene_direction_effects.csv")
    eff = eff[eff["molecule"] == PRIMARY_MOLECULE]
    eff = eff[eff["symbol"].isin(genes)].copy()
    eff["evidence_grade"] = eff["evidence_tier"].map(TIER_GRADE)
    cols = ["effect_percentile", "product_support", "p_collapse",
            "expected_titer_sd", "titer_effect_vs_control", "evidence_grade",
            "risk_estimable",
            "manufacturing_support", "measured_normalised_titer",
            "expected_normalised_titer", "effect_source", "evidence_tier",
            "manufacturing_productivity", "manufacturing_growth",
            "manufacturing_viability", "manufacturing_metabolism"]
    lut = {}
    for (s, d), grp in eff.groupby(["symbol", "direction"]):
        lut[(s, d)] = grp.iloc[0][cols].to_dict()
    return lut


def enumerate_triples(genes: list[str], coexpr: pd.DataFrame,
                      lut: dict, normalisation: str) -> pd.DataFrame:
    """Every unordered gene triple in all eight direction combinations.

    Combination rule, extended from the validated two-gene rule and carrying
    exactly the same assumptions:

      * The screen perturbed one gene at a time. Single-gene effects are
        therefore combined ADDITIVELY. This is an assumption, not a fitted
        interaction, and it is the same assumption the two-gene search makes.
      * The additive sum is reduced by a redundancy term built from pairwise
        co-expression over the three constituent pairs. Prior, not a
        measurement.
      * Collapse risks combine as independent events: 1 - prod(1 - p_i).
        Independence is an assumption and is flagged per candidate.
      * The manufacturing-state axis is the MEAN over components that carry
        Component C evidence, never a sum, so a triple is not rewarded for
        having more of its genes on the GSE30321 array.
    """
    sym = [g for g in genes if g in coexpr.index]
    C = coexpr.loc[sym, sym].to_numpy()
    idx = {s: i for i, s in enumerate(sym)}
    records = []

    for trio in itertools.combinations(sym, 3):
        pairs = list(itertools.combinations(range(3), 2))
        corrs = [abs(C[idx[trio[i]], idx[trio[j]]]) for i, j in pairs]
        for dirs in itertools.product(DIRECTIONS, repeat=3):
            v = [lut[(trio[k], dirs[k])] for k in range(3)]
            ranks = [x["effect_percentile"] for x in v]
            additive = float(np.sum(ranks))

            terms = [corrs[n] * min(ranks[i], ranks[j])
                     for n, (i, j) in enumerate(pairs)]
            raw = float(np.mean(terms)) if normalisation == "mean" \
                else float(np.sum(terms))
            interaction = -REDUNDANCY_PENALTY * raw

            p = [0.0 if pd.isna(x["p_collapse"]) else float(x["p_collapse"])
                 for x in v]
            risk = 1.0 - float(np.prod([1.0 - q for q in p]))
            sds = [0.0 if pd.isna(x["expected_titer_sd"]) else
                   float(x["expected_titer_sd"]) for x in v]

            ms = [x["manufacturing_support"] for x in v
                  if np.isfinite(x["manufacturing_support"])]
            grades = [x["evidence_grade"] for x in v]

            n_down = sum(1 for d in dirs if d == "down")
            stratum = ("repress_repress_repress" if n_down == 3
                       else "activate_activate_activate" if n_down == 0
                       else "mixed")

            records.append(dict(
                gene_1=trio[0], direction_1=dirs[0],
                gene_2=trio[1], direction_2=dirs[1],
                gene_3=trio[2], direction_3=dirs[2],
                stratum=stratum, n_down=n_down,
                additive_effect_rank=additive,
                redundancy_adjustment=interaction,
                combined_effect_rank=additive + interaction,
                product_support=float(np.sum([x["product_support"] for x in v])),
                combined_collapse_risk=risk,
                effect_uncertainty_sd=float(np.sqrt(np.sum(np.square(sds)))),
                manufacturing_support=float(np.mean(ms)) if ms else np.nan,
                n_components_with_state_evidence=len(ms),
                min_evidence_grade=int(min(grades)),
                # A collapse risk of 0 on an `up` component means the knockout
                # screen could not measure that direction, NOT that the
                # perturbation is safe. This count says how much of the risk
                # figure rests on anything measurable.
                n_components_with_estimable_risk=int(sum(
                    1 for x in v if float(x["risk_estimable"]) > 0)),
                coexpression_abs_mean=float(np.mean(corrs)),
                coexpression_abs_max=float(np.max(corrs)),
                titer_effect_1=v[0]["titer_effect_vs_control"],
                titer_effect_2=v[1]["titer_effect_vs_control"],
                titer_effect_3=v[2]["titer_effect_vs_control"],
                tier_1=v[0]["evidence_tier"], tier_2=v[1]["evidence_tier"],
                tier_3=v[2]["evidence_tier"],
                source_1=v[0]["effect_source"], source_2=v[1]["effect_source"],
                source_3=v[2]["effect_source"],
                measured_titre_1=v[0]["measured_normalised_titer"],
                measured_titre_2=v[1]["measured_normalised_titer"],
                measured_titre_3=v[2]["measured_normalised_titer"],
                expected_titre_1=v[0]["expected_normalised_titer"],
                expected_titre_2=v[1]["expected_normalised_titer"],
                expected_titre_3=v[2]["expected_normalised_titer"],
                state_productivity_mean=_mean_state(v, "manufacturing_productivity"),
                state_growth_mean=_mean_state(v, "manufacturing_growth"),
                state_viability_mean=_mean_state(v, "manufacturing_viability"),
                state_metabolism_mean=_mean_state(v, "manufacturing_metabolism"),
            ))
    return pd.DataFrame.from_records(records)


def _mean_state(v: list[dict], key: str) -> float:
    vals = [x[key] for x in v if np.isfinite(x.get(key, np.nan))]
    return float(np.mean(vals)) if vals else np.nan


def composite(df: pd.DataFrame) -> pd.Series:
    """The validated composite, applied unchanged to the triple population.

    Identical in form to `scripts/05_rank_candidates.py::composite`: host
    effect blended with product support at lambda, the observational state
    axis capped at mu inside the host side, the whole scaled by survival.
    Percentiles are within stratum, and the state axis within stratum and
    evidence grade, exactly as in the two-gene version.

    The population it ranks over is the triple search, which is why a triple
    composite is not on the same scale as a pair composite.
    """
    host = df["combined_effect_rank"].groupby(df["stratum"]).rank(
        pct=True, method="average")
    support = df["product_support"].groupby(df["stratum"]).rank(
        pct=True, method="average")
    state = df["manufacturing_support"].groupby(
        [df["stratum"], df["min_evidence_grade"]]).rank(
            pct=True, method="average")
    mu_eff = np.where(state.notna(), MU, 0.0)
    host_axis = (1 - mu_eff) * host + mu_eff * state.fillna(0.0)
    return ((1 - LAMBDA) * host_axis + LAMBDA * support) * (
        1 - df["combined_collapse_risk"])


def apply_eligibility(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """The two-gene eligibility rule, extended and deliberately tightened.

    The two-gene shortlist required a non-activation stratum and a
    non-negative titre effect for the grounded down component, so a programme
    could not reach the top merely by being the least bad member of its tier.

    With up to three down components the two-gene code's "first down
    component" shortcut is no longer well defined, so the rule here is
    stricter: EVERY down component that has a finite effect estimate must be
    non-negative. This is a deliberate difference from the two-gene code, not
    a reimplementation of it, and both counts are reported.
    """
    before = len(df)
    non_activation = df[df["stratum"] != "activate_activate_activate"].copy()
    after_stratum = len(non_activation)

    eff = non_activation[["titer_effect_1", "titer_effect_2", "titer_effect_3"]].to_numpy()
    dirs = non_activation[["direction_1", "direction_2", "direction_3"]].to_numpy()
    is_down = dirs == "down"
    finite = np.isfinite(eff.astype(float))
    bad = (is_down & finite & (eff.astype(float) < 0)).any(axis=1)
    has_grounded_down = (is_down & finite).any(axis=1)
    keep = (~bad) & has_grounded_down
    out = non_activation[keep].copy()

    return out, {
        "all_direction_combinations": before,
        "after_excluding_all_activation": after_stratum,
        "after_requiring_every_grounded_down_component_non_negative": int(len(out)),
        "rule": ("non-activation stratum; at least one down component with a finite "
                 "effect estimate; every such component non-negative"),
        "difference_from_two_gene_code": (
            "stricter: the two-gene code tested only the first down component"),
    }


# --------------------------------------------------------------------------
# Biological interpretation of a triple, from the declared tables in
# script 23. Level 3 throughout: not measured, not modelled.
# --------------------------------------------------------------------------
# The lever each component provides, named as the PROCESS it acts on. These
# are deliberately not written as outcomes ("raise X", "expand Y"): the
# project measures a gene's effect on titre, never the module-level
# consequence of perturbing it, so stating an outcome would assert something
# no dataset here supports.
MODULE_INTENT = {
    "growth_proliferation": "the biosynthetic-drive and growth lever",
    "metabolism_energy": "the nutrient, energy and redox lever",
    "viability_stress": "the survival and stress-tolerance lever",
    "er_secretory": "the ER folding and secretory-capacity lever",
    "proteostasis_degradation": "the misfolded-protein clearance lever",
    "trafficking_membrane": "the vesicular-trafficking and membrane lever",
    "transcription_chromatin": "the upstream transcriptional lever",
    "signalling_hub": "a broad signalling hub",
    "cytoskeleton_adhesion": "the cytoskeletal and adhesion lever",
    "dna_repair_replication": "the replication and repair lever",
}

# Module sets that correspond to the stated design goal of engineering several
# aspects of the manufacturing state at once. Declared, with the caveat that a
# declared rationale is not evidence.
DESIGN_AXES = {
    "host_fitness": {"growth_proliferation", "metabolism_energy"},
    "secretory_capacity": {"er_secretory"},
    "quality_control": {"proteostasis_degradation"},
    "stress_tolerance": {"viability_stress"},
}


def classify_triple(g: tuple[str, str, str], interp) -> dict:
    """Relationship class for a triple, composed from its three pairwise
    classes using script 23's declared rules. No new rule is introduced."""
    pairs = list(itertools.combinations(g, 2))
    cls = [interp.classify_pair(a, b) for a, b in pairs]
    classes = [c["bio_relationship_class"] for c in cls]
    mods = [interp.annotate_gene(x)["bio_module"] for x in g]
    distinct = sorted(set(mods))

    n_same = classes.count("same_or_related_pathway_module")
    n_conn = classes.count("functionally_connected_different_nodes")
    n_comp = classes.count("complementary_modules")
    n_none = classes.count("no_clear_relationship")

    if n_same == 3:
        triple_class = "same_or_closely_related_pathway"
        basis = "all three pairs sit in the same declared pathway or module"
    elif (n_conn + n_same) >= 2 and n_none <= 1:
        triple_class = "functionally_connected_nodes"
        basis = (f"{n_conn + n_same} of 3 pairs carry a declared pathway or molecular "
                 "link, so the three genes form a connected set of nodes")
    elif len(distinct) >= 3 and n_comp >= 2:
        triple_class = "complementary_modules"
        basis = (f"the three genes span {len(distinct)} distinct modules and "
                 f"{n_comp} of 3 pairs are declared complementary pairings")
    elif len(distinct) == 3 and n_comp >= 1:
        triple_class = "complementary_modules"
        basis = ("the three genes span three distinct modules with at least one "
                 "declared complementary pairing")
    elif n_none == 3:
        triple_class = "no_clear_relationship"
        basis = "no declared link, shared axis or complementary pairing among any pair"
    else:
        triple_class = "no_clear_relationship"
        basis = (f"a partial pattern only ({n_same} same, {n_conn} connected, "
                 f"{n_comp} complementary, {n_none} none); not enough to class the "
                 "triple as a whole")

    axes = {name: bool(set(mods) & axis_mods)
            for name, axis_mods in DESIGN_AXES.items()}
    return {
        "bio_module_1": mods[0], "bio_module_2": mods[1], "bio_module_3": mods[2],
        "n_distinct_modules": len(distinct),
        "bio_modules_covered": "; ".join(distinct),
        "bio_triple_relationship_class": triple_class,
        "bio_triple_relationship_basis": basis,
        "n_pairs_same_pathway": n_same,
        "n_pairs_functionally_connected": n_conn,
        "n_pairs_complementary": n_comp,
        "n_pairs_no_relationship": n_none,
        "pairwise_classes": " | ".join(
            f"{a}-{b}: {c}" for (a, b), c in zip(pairs, classes)),
        "covers_host_fitness": axes["host_fitness"],
        "covers_secretory_capacity": axes["secretory_capacity"],
        "covers_quality_control": axes["quality_control"],
        "covers_stress_tolerance": axes["stress_tolerance"],
        "n_design_axes_covered": int(sum(axes.values())),
    }


def circuit_intent(row: pd.Series) -> str:
    """What cellular state the circuit is INTENDED to construct.

    Each component is named with the process it acts on and the direction
    asked of it. The text does not claim that the perturbation moves that
    process in a favourable direction: the project measures a gene's effect on
    titre, not the module-level consequence of perturbing it.
    """
    parts = []
    for k in (1, 2, 3):
        mod = row[f"bio_module_{k}"]
        clause = MODULE_INTENT.get(mod, "an unassigned module")
        verb = "knock out" if row[f"direction_{k}"] == "down" else "raise"
        parts.append(f"{verb} {row[f'gene_{k}']}, acting on {clause}")
    goal = "; ".join(parts)
    axes = [n.replace("_", " ") for n in DESIGN_AXES if row[f"covers_{n}"]]
    return (
        f"Design intent: {goal}. The circuit therefore reaches "
        f"{row['n_distinct_modules']} distinct modules and "
        f"{', '.join(axes) if axes else 'none'} of the four declared design axes, "
        "which is the reason to consider it. Whether each perturbation moves its "
        "module in the intended direction is NOT established here: only the "
        "single-gene effect on titre was measured or estimated, never the "
        "module-level consequence, and no three-way perturbation has been measured.")


def main() -> None:
    interp = load_interpretation_layer()

    gene_tab = build_gene_set(interp)
    gene_tab.to_csv(CANDIDATES / "triple_gene_set.csv", index=False)
    genes = sorted(gene_tab.loc[gene_tab["in_triple_gene_set"], "gene"])
    excluded = sorted(gene_tab.loc[~gene_tab["in_triple_gene_set"], "gene"])
    print(f"Focused gene set: {len(genes)} genes "
          f"({len(excluded)} excluded as unannotated: {', '.join(excluded)})")

    features = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    features["gene_id"] = features["gene_id"].astype(str)
    log_cpm = load_log_cpm(RAW)
    coexpr = coexpression_matrix(
        log_cpm, genes, dict(zip(features["gene_id"], features["symbol"])))
    print(f"Co-expression submatrix: {coexpr.shape[0]} genes "
          f"(reused prior, not refitted)")

    lut = effect_lookup(genes)
    n_trip = len(list(itertools.combinations(coexpr.index, 3)))
    print(f"Triples: {n_trip:,} x 8 direction combinations = "
          f"{n_trip * 8:,} programmes")

    scored = {}
    elig_info = {}
    for norm in NORMALISATIONS:
        df = enumerate_triples(genes, coexpr, lut, norm)
        df, info = apply_eligibility(df)
        df["composite_score"] = composite(df)
        df["redundancy_normalisation"] = norm
        df = df.sort_values("composite_score", ascending=False).reset_index(drop=True)
        df.insert(0, "rank_in_triple_search", range(1, len(df) + 1))
        scored[norm] = df
        elig_info[norm] = info
        print(f"  [{norm}] eligible {len(df):,}; "
              f"best composite {df['composite_score'].max():.4f}")

    primary = scored[PRIMARY_NORMALISATION]

    # Sensitivity: does the free choice in the extension change the top?
    def key(d, n):
        return set(map(tuple, d.head(n)[
            ["gene_1", "direction_1", "gene_2", "direction_2",
             "gene_3", "direction_3"]].to_numpy()))
    overlap = {n: len(key(scored["mean"], n) & key(scored["sum"], n))
               for n in (20, 50, 100)}
    print(f"  top-N overlap between the two normalisations: {overlap}")

    # Evidence composition, on the whole eligible set. The screen is a
    # KNOCKOUT screen, so only the `down` direction of a screened gene is ever
    # measured: a fully measured triple is necessarily down-down-down.
    for df in scored.values():
        src = df[["source_1", "source_2", "source_3"]]
        df["n_measured_components"] = src.eq("measured_in_screen").sum(axis=1)
        df["n_predicted_components"] = src.eq("model_extrapolation").sum(axis=1)
        df["n_observational_components"] = src.eq("observational_only").sum(axis=1)

    def interpret(df: pd.DataFrame) -> pd.DataFrame:
        if df.empty:
            return df
        cls = df.apply(
            lambda r: classify_triple(
                (r["gene_1"], r["gene_2"], r["gene_3"]), interp),
            axis=1, result_type="expand")
        out = pd.concat([df.reset_index(drop=True),
                         cls.reset_index(drop=True)], axis=1)
        out["bio_circuit_intent"] = out.apply(circuit_intent, axis=1)
        out["analysis_status"] = "EXPLORATORY / DESIGN HYPOTHESIS"
        out["comparable_to_two_gene_composite"] = False
        return out

    # Relationship-class statistics are reported over a top band, because
    # interpreting all 23,863 eligible triples is unnecessary for the class
    # counts. SELECTION, however, draws from the whole eligible set, so the
    # evidence-based categories are not restricted to whatever happens to
    # score highly on the proxy-driven product axis.
    BAND = 4000
    band = interpret(primary.head(BAND).copy())
    band.to_csv(CANDIDATES / "triple_programs_scored.csv", index=False)

    # ---- select a small number of interpretable circuits ----
    picks = []

    def take(sub, category, n=2):
        if sub.empty:
            print(f"  (no triple satisfies {category})")
            return
        picks.append((category, sub.head(n)))

    # 1. predominantly experimentally supported: ALL THREE components measured.
    take(primary[primary["n_measured_components"] == 3],
         "fully_measured_components", 2)
    # 2. mixed measured + predicted, with no observational component.
    take(primary[(primary["n_measured_components"] >= 1)
                 & (primary["n_predicted_components"] >= 1)
                 & (primary["n_observational_components"] == 0)],
         "measured_plus_predicted", 2)
    # 3/4/5 need the class, so interpret the band and filter it.
    take(band[(band["bio_triple_relationship_class"] == "complementary_modules")
              & (band["n_distinct_modules"] == 3)], "complementary_modules", 2)
    take(band[band["bio_triple_relationship_class"]
              == "functionally_connected_nodes"], "functionally_connected", 2)
    take(band.sort_values(["n_design_axes_covered", "composite_score"],
                          ascending=[False, False]), "widest_design_coverage", 2)
    # 6. most compelling overall: the best-scoring triple that is BOTH
    #    interpretable and anchored in at least two measurements, so the
    #    headline circuit is not carried by a single observational component.
    take(band[(band["bio_triple_relationship_class"] != "no_clear_relationship")
              & (band["n_measured_components"] >= 2)],
         "most_compelling_overall", 1)

    rows = []
    for category, sub in picks:
        sub = sub if "bio_triple_relationship_class" in sub.columns \
            else interpret(sub.copy())
        for _, r in sub.iterrows():
            rows.append(dict(r, circuit_category=category))
    pres = pd.DataFrame(rows)

    # Stability of each selected circuit under the other normalisation.
    alt = scored["sum"].set_index(
        ["gene_1", "direction_1", "gene_2", "direction_2", "gene_3", "direction_3"])
    pres["rank_under_sum_normalisation"] = [
        int(alt.loc[k, "rank_in_triple_search"]) if k in alt.index else np.nan
        for k in zip(pres["gene_1"], pres["direction_1"], pres["gene_2"],
                     pres["direction_2"], pres["gene_3"], pres["direction_3"])]
    pres = (pres.drop_duplicates(
        subset=["circuit_category", "gene_1", "direction_1", "gene_2",
                "direction_2", "gene_3", "direction_3"])
        .reset_index(drop=True))
    pres["analysis_status"] = "EXPLORATORY / DESIGN HYPOTHESIS"
    pres["selection_note"] = (
        "Chosen by filtering and sorting the exploratory triple search. Not a "
        "validated result and not comparable to the two-gene ranking.")
    pres.to_csv(CANDIDATES / "triple_presentation_circuits.csv", index=False)

    summary = {
        "analysis_status": "EXPLORATORY / DESIGN HYPOTHESIS",
        "is_a_validated_result": False,
        "model_trained_here": False,
        "model_trained_reason": (
            "no experimental three-way perturbation labels exist in this project, "
            "so a triple-outcome model could be neither fitted nor validated"),
        "components_reused_not_rebuilt": [
            "Component A perturbation-aware k-NN estimator (via "
            "results/predictions/gene_direction_effects.csv)",
            "Component C production-state model (via the same file's "
            "manufacturing_* columns)",
            "co-expression redundancy prior (src.search.coexpression_matrix)",
            "biological annotation tables (scripts/23, imported)",
        ],
        "comparable_to_two_gene_composite": False,
        "comparability_reason": (
            "objectives are percentile-ranked within the search population, and the "
            "triple population differs from the two-gene population"),
        "interaction_tested": False,
        "focused_gene_set": {
            "n_genes": len(genes),
            "genes": genes,
            "rule": ("every gene appearing in the two-gene candidate reports that "
                     "carries a module annotation; genes were NOT chosen by their "
                     "own scores, which would be circular"),
            "n_excluded": len(excluded),
            "excluded_genes": excluded,
            "exclusion_reason": "unannotated locus, contributes no module",
        },
        "search_size": {
            "n_triples": n_trip,
            "n_direction_combinations_per_triple": 8,
            "n_programmes_enumerated": n_trip * 8,
            "full_space_not_enumerated": (
                "the full 340-gene triple space was deliberately not enumerated"),
        },
        "combination_rule": {
            "single_gene_effects": "additive, as in the two-gene search; an assumption",
            "redundancy": ("pairwise co-expression over the three constituent pairs, "
                           f"penalty {REDUNDANCY_PENALTY}"),
            "primary_normalisation": PRIMARY_NORMALISATION,
            "normalisation_note": (
                "mean over the three pairs reduces exactly to the validated pair "
                "formula at two components; sum makes the penalty grow with set size "
                "and is reported as a sensitivity only"),
            "collapse_risk": "independent events, 1 - prod(1 - p)",
            "manufacturing_state": "mean over components carrying Component C evidence",
            "lambda": LAMBDA, "mu": MU,
        },
        "eligibility": elig_info,
        "normalisation_sensitivity_top_n_overlap": overlap,
        "n_eligible_primary": int(len(primary)),
        "interpretation_band": BAND,
        "relationship_class_counts_in_band": {
            k: int(v) for k, v in
            band["bio_triple_relationship_class"].value_counts().items()},
        "design_axis_coverage_in_band": {
            str(k): int(v) for k, v in
            band["n_design_axes_covered"].value_counts().sort_index().items()},
        "n_presentation_circuits": int(len(pres)),
        "evidence_composition_eligible": {
            "n_measured_components": {
                str(k): int(v) for k, v in
                primary["n_measured_components"].value_counts().sort_index().items()},
            "note": ("the screen is a knockout screen, so only the down direction of a "
                     "screened gene is ever measured; a fully measured triple is "
                     "necessarily down-down-down"),
            "n_genes_with_a_measured_knockout": int(sum(
                1 for g in genes if (g, "down") in lut
                and lut[(g, "down")]["effect_source"] == "measured_in_screen")),
        },
        "limitations": [
            "No three-way perturbation measurement exists. Every triple score is a "
            "composition of single-gene estimates under an additive assumption.",
            "Triple composites order triples against other triples only. They are "
            "not on the same scale as the two-gene composites and must never be "
            "presented alongside them as if they were.",
            "The additive assumption is least safe exactly where it matters most: "
            "three perturbations in one cell are more likely to interact than two.",
            "Module and relationship classes come from the hand-entered tables in "
            "script 23 and carry that layer's declared selection bias.",
            "The redundancy prior is pairwise. It cannot represent a three-way "
            "overlap that is not visible in any pair.",
            "Collapse risks are combined as independent events, which is likely to "
            "understate the risk of three simultaneous perturbations.",
            "The free choice in extending the redundancy term matters: only 11 of the "
            "top 20 triples are shared between the mean and sum normalisations. Each "
            "selected circuit therefore carries its rank under both.",
            "At lambda = 0.519 over half the weight sits on product support, which for "
            "most genes is a transcriptional proxy rather than a measurement. Triples "
            "containing a high-proxy observational component can therefore reach the "
            "top of this search on weak evidence; the fully measured and "
            "measured-plus-predicted categories exist to show what the ranking looks "
            "like when that is excluded.",
        ],
    }
    (CANDIDATES / "triple_exploration_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")

    print(f"\nInterpretation band: {len(band):,} triples")
    for k, v in band["bio_triple_relationship_class"].value_counts().items():
        print(f"  {k}: {v}")
    print(f"\nPresentation circuits: {len(pres)}")
    for cat, grp in pres.groupby("circuit_category"):
        print(f"  {cat}: {len(grp)}")


if __name__ == "__main__":
    main()
