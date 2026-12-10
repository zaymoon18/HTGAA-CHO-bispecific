"""Generate and evaluate every two-gene genetic programme in the candidate pool.

The complete search is written to disk, not only the shortlist, so the
ranking can be re-derived and audited.

Run:  python scripts/04_combinatorial_search.py
"""
from __future__ import annotations

import gzip
import json
import re
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.modeling import FEATURES  # noqa: E402
from src.paths import (CANDIDATES, MODELS, PREDICTIONS, PROCESSED, RAW,  # noqa: E402
                       SEED, VALIDATION, ensure_dirs)
from src.production_state import load_state_scores  # noqa: E402
from src.propagation import (K_NEIGHBOURS, NeighbourCollapseClassifier,  # noqa: E402
                             NeighbourTiterRegressor,
                             correlation_to_measured, propagate_full)
from src.search import (coexpression_matrix, enumerate_programs,  # noqa: E402
                        gene_direction_effects, select_candidate_pool)

# The perturbation-aware estimator reads two per-gene quantities, both derived
# from the measured outcomes of co-expression neighbours. See script 12 for the
# validation and script 14 for why a richer learner was rejected.
PERT_FEATURES = ["pred_titer", "p_collapse", "is_molecule2"]

# Strength of the co-expression redundancy prior. Varied in the sensitivity
# analysis of the ranking step, so no result depends on this exact value.
REDUNDANCY_PENALTY = 0.5

# The molecule the search is run for. Molecule 2 is the harder of the two
# complex formats in the screen, so it is the primary setting; molecule 1 is
# evaluated as well and both are reported.
PRIMARY_MOLECULE = 2

SAMPLE_RE = re.compile(r"GSM\d+_(?P<line>[A-Z0-9]+)_D(?P<day>\d+)_(?P<rep>\d+)")


def load_log_cpm() -> pd.DataFrame:
    """Rebuild the fed-batch log-CPM matrix used for the redundancy prior."""
    frames = {}
    for path in sorted((RAW / "GSE217637").glob("*.txt.gz")):
        m = SAMPLE_RE.match(path.name)
        if not m:
            continue
        with gzip.open(path, "rt") as fh:
            df = pd.read_csv(fh, sep="\t")
        df.columns = ["gene_id", f"{m['line']}_D{m['day']}_{m['rep']}"]
        frames[df.columns[1]] = df.set_index("gene_id").iloc[:, 0]
    counts = pd.DataFrame(frames)
    counts.index = counts.index.astype(str)
    counts = counts[(counts > 0).sum(axis=1).ge(3)]
    return np.log2(counts / counts.sum(axis=0) * 1e6 + 1.0)


def main() -> None:
    ensure_dirs()
    features = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    features["gene_id"] = features["gene_id"].astype(str)
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")

    pool = select_candidate_pool(features, screen)
    print(f"Candidate pool: {len(pool)} genes "
          f"(from {len(features)} CHO genes with cell-state features)")
    for col in [c for c in pool.columns if c.startswith("reason_")]:
        print(f"    {col.replace('reason_', ''):34s} {int(pool[col].sum())}")

    clf = NeighbourCollapseClassifier()
    reg = NeighbourTiterRegressor()

    # Measured knockout titres take precedence over model predictions for the
    # genes the screen actually perturbed.
    measured = {
        m: (screen[~screen["is_control_row"] & screen["symbol"].notna()]
            .set_index("symbol")[f"titer_molecule{m}"])
        for m in (1, 2)}

    # ---- the perturbation representation for every pool gene ----
    # An untested gene receives the measured effects of its co-expression
    # neighbours. A tested gene receives the same, minus its own measurement,
    # which propagate() excludes. The features therefore mean the same thing
    # for both, which is what makes a prediction for an untested gene
    # comparable to the fit.
    log_cpm = load_log_cpm()
    sym_to_id: dict[str, str] = {}
    for _, r in features.iterrows():
        sym_to_id.setdefault(str(r["symbol"]), str(r["gene_id"]))
    t = screen[~screen["is_control_row"] & screen["symbol"].notna()
               ].drop_duplicates("symbol")
    pool_syms = sorted(pool["symbol"])
    corr_prop = correlation_to_measured(
        log_cpm, pool_syms, [s for s in t["symbol"]], sym_to_id)
    allowed = set(t["symbol"])

    pool_by_molecule = {}
    for m in (1, 2):
        eff = pd.Series(t[f"titer_molecule{m}"].to_numpy(dtype=float),
                        index=t["symbol"]).dropna()
        prop = propagate_full(corr_prop, eff,
                              [s for s in pool_syms if s in corr_prop.index],
                              allowed & set(eff.index), K_NEIGHBOURS, seed=SEED)
        p = pool.copy()
        for col in prop.columns:
            p[col] = p["symbol"].map(prop[col]).to_numpy()
        # A gene with too few measured neighbours gets no prediction rather
        # than an imputed one; it then carries no down-direction estimate.
        p["pred_titer"] = p["pred_titer"].fillna(100.0)
        p["p_collapse"] = p["p_collapse"].fillna(0.0)
        p["pred_sd"] = p["pred_sd"].fillna(p["pred_sd"].max())
        pool_by_molecule[m] = p
    n_ok = int(pool_by_molecule[2]["n_neighbours"].notna().sum())
    print(f"  perturbation-aware estimates for {n_ok} of {len(pool_syms)} "
          f"pool genes (k={K_NEIGHBOURS} measured neighbours each)")

    # Measured product quality for perturbations where it exists, summarised
    # as the median shift in control-molecule standard deviations.
    mpq_path = PROCESSED / "measured_product_quality_myc_ko.csv"
    measured_quality = {}
    if mpq_path.exists():
        mpq = pd.read_csv(mpq_path)
        measured_quality = (mpq.groupby("gene")["shift_in_control_sd"]
                            .median().to_dict())
        print(f"  measured product quality available for: "
              f"{sorted(measured_quality)}")

    # Component C: the state -> manufacturing-phenotype model validated in
    # script 18. Observational, carried as its own objective. If it has not
    # been fitted the search still runs and that objective simply has no
    # evidence behind it.
    state_scores, state_info = load_state_scores(
        PREDICTIONS / "production_state_signature.csv",
        VALIDATION / "gse30321_model_comparison.csv")
    if state_info.get("available"):
        print(f"  manufacturing-state evidence for "
              f"{state_info['n_genes_with_state_evidence']} genes "
              f"(phenotype weights "
              f"{ {k: round(v, 3) for k, v in state_info['phenotype_weights_from_held_out_spearman'].items()} })")
    else:
        print(f"  manufacturing-state objective carries no evidence: "
              f"{state_info.get('reason', 'no phenotype passed validation')}")
    (MODELS / "production_state_objective.json").write_text(
        json.dumps(state_info, indent=2), encoding="utf-8")

    effects = pd.concat(
        [gene_direction_effects(pool_by_molecule[m], PERT_FEATURES, clf, reg,
                                boot_models=None, molecule=m,
                                measured=measured[m],
                                measured_quality=measured_quality,
                                sd_column="pred_sd",
                                state_scores=state_scores)
         for m in (1, 2)], ignore_index=True)
    n_meas = int((effects["effect_source"] == "measured_in_screen").sum())
    print(f"  {n_meas} gene-direction rows use a measured screen titre; "
          f"the rest are model extrapolations")
    effects = effects.merge(
        pool[["symbol", "description", "selection_reasons", "n_reasons"]],
        on="symbol", how="left")
    effects.to_csv(PREDICTIONS / "gene_direction_effects.csv", index=False)
    print(f"\nGene-direction effect estimates: {len(effects)} rows "
          f"({pool['symbol'].nunique()} genes x 2 directions x 2 molecules)")

    # log_cpm already built above for the propagated features
    id_to_symbol = dict(zip(features["gene_id"], features["symbol"]))
    coexpr = coexpression_matrix(log_cpm, sorted(pool["symbol"]), id_to_symbol)
    print(f"Co-expression matrix: {coexpr.shape[0]} genes")

    primary = effects[effects["molecule"] == PRIMARY_MOLECULE]
    programs = enumerate_programs(primary, coexpr, REDUNDANCY_PENALTY)
    programs.insert(0, "molecule", PRIMARY_MOLECULE)
    print(f"\nEnumerated {len(programs):,} two-gene programmes "
          f"({coexpr.shape[0]} genes, 4 direction combinations per pair)")

    out = CANDIDATES / "all_candidate_programs.csv"
    programs.round(6).to_csv(out, index=False)
    print(f"Wrote complete search to {out.name} "
          f"({out.stat().st_size / 1e6:.1f} MB)")

    (CANDIDATES / "search_parameters.json").write_text(json.dumps({
        "redundancy_penalty": REDUNDANCY_PENALTY,
        "primary_molecule": PRIMARY_MOLECULE,
        "n_candidate_genes": int(coexpr.shape[0]),
        "n_programs": int(len(programs)),
        "directions": ["up", "down"],
        "seed": SEED,
        "note": ("Up-direction estimates are observational; down-direction "
                 "estimates are model predictions trained on a knockout "
                 "screen. The two are combined in rank space only."),
    }, indent=2))


if __name__ == "__main__":
    main()
