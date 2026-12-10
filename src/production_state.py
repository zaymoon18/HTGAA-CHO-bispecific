"""Turn the validated GSE30321 state model into a per-gene objective.

Component C (scripts/18) learns, from 295 arrays of CHO production cultures,
which transcriptomic states accompany which measured manufacturing outcomes.
Its output is a signed coefficient per gene per phenotype. This module turns
that into one score per gene that the combinatorial search can rank on, under
three rules that keep the score from claiming more than the data support.

1. A phenotype only contributes if its model actually predicted held-out
   cultures better than both baselines -- the mean, and culture temperature
   alone. A phenotype the model could not predict contributes nothing, rather
   than contributing noise with a confident sign.

2. Contributing phenotypes are weighted by how well they were predicted. A
   phenotype recovered at rho = 0.5 carries more than one recovered at 0.2,
   and the weights are the measured scores, not a preference.

3. The sign of each phenotype is fixed by what "better manufacturing" means,
   declared once below and never fitted: more product, faster growth, higher
   viability, and less ammonia and lactate waste.

What this score is not: it is not a prediction that changing the gene produces
the phenotype. No gene is perturbed in GSE30321. The score says that cultures
in which this gene sits high are cultures that manufacture well. The project
carries it as observational evidence, in its own objective, and a measured
perturbation always outranks it.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

# Direction that counts as better manufacturing, per phenotype. Declared, not
# learned: ammonia and lactate are waste products, so a cell state that makes
# less of them per cell is the desirable one.
PHENOTYPE_SIGN = {
    "qproductivity": +1.0,
    "titre": +1.0,
    "growth_rate": +1.0,
    "cell_viability": +1.0,
    "qammonia": -1.0,
    "qlactate": -1.0,
}

# Reported groupings, so the objectives the project promised can be read off
# separately rather than only as one blended number.
GROUPS = {
    "productivity": ["qproductivity", "titre"],
    "growth": ["growth_rate"],
    "viability": ["cell_viability"],
    "metabolism": ["qammonia", "qlactate"],
}


def _z(x: pd.Series) -> pd.Series:
    sd = x.std(ddof=0)
    return (x - x.mean()) / sd if sd > 0 else x * 0.0


def usable_phenotypes(comparison: pd.DataFrame) -> dict[str, float]:
    """Phenotypes whose chosen model beat both baselines, and by how much.

    The weight returned is the held-out Spearman of the linear model whose
    coefficients become the signature, because that is the model whose signs
    are actually used. Quoting the best non-linear score here would weight the
    signature by a performance the signature does not have.
    """
    weights: dict[str, float] = {}
    for phen, sub in comparison.groupby("phenotype"):
        base = sub[sub["is_baseline"]]["oof_spearman_grouped"].max()
        base = 0.0 if not np.isfinite(base) else max(0.0, float(base))
        lin = sub[sub["model"].isin(["ridge", "elasticnet"])]
        if lin.empty:
            continue
        rho = float(lin["oof_spearman_grouped"].max())
        if np.isfinite(rho) and rho > base and rho > 0:
            weights[phen] = rho
    return weights


def gene_state_scores(signature: pd.DataFrame,
                      comparison: pd.DataFrame) -> pd.DataFrame:
    """One signed manufacturing-state score per project gene, plus subscores.

    Returned indexed by the project's own gene symbol. Genes absent from the
    array -- most of them, since GPL13791 carries a few thousand probes -- are
    simply not in the result, and the search treats them as having no evidence
    on this axis rather than an average one.
    """
    sig = signature[signature["project_symbol"].notna()].copy()
    # One array gene can map to one project gene only; where probe collapse
    # produced duplicates, the mean coefficient is taken.
    num = [c for c in sig.columns if c.startswith("coef_")]
    sig = sig.groupby("project_symbol")[num].mean()

    weights = usable_phenotypes(comparison)
    contrib, used = {}, {}
    for phen, w in weights.items():
        col = f"coef_{phen.replace(' ', '_')}"
        if col not in sig.columns:
            continue
        key = phen.replace(" ", "_")
        contrib[key] = PHENOTYPE_SIGN[key] * _z(sig[col]) * w
        used[key] = w

    out = pd.DataFrame(index=sig.index)
    if not contrib:
        out["state_score"] = np.nan
        return out

    total = sum(used.values())
    out["state_score"] = sum(contrib.values()) / total
    for group, members in GROUPS.items():
        present = [m for m in members if m in contrib]
        if present:
            w = sum(used[m] for m in present)
            out[f"state_{group}"] = sum(contrib[m] for m in present) / w
    out.attrs["phenotype_weights"] = used
    return out


def load_state_scores(signature_path: Path, comparison_path: Path
                      ) -> tuple[pd.DataFrame, dict]:
    """Read Component C's outputs and build the per-gene scores.

    Missing files are not an error. The pipeline must still run end to end if
    Component C has not been fitted, and it then reports that this objective
    carries no evidence rather than silently substituting something else.
    """
    if not signature_path.exists() or not comparison_path.exists():
        return pd.DataFrame(columns=["state_score"]), {
            "available": False,
            "reason": "Component C has not been fitted; run "
                      "scripts/18_production_state_model.py",
        }
    sig = pd.read_csv(signature_path)
    cmp_ = pd.read_csv(comparison_path)
    scores = gene_state_scores(sig, cmp_)
    return scores, {
        "available": bool(scores["state_score"].notna().any()),
        "n_genes_with_state_evidence": int(scores["state_score"].notna().sum()),
        "phenotype_weights_from_held_out_spearman":
            scores.attrs.get("phenotype_weights", {}),
        "phenotypes_excluded_for_failing_baselines": sorted(
            set(cmp_["phenotype"]) - set(
                p.replace("_", " ") if p.replace("_", " ")
                in set(cmp_["phenotype"]) else p
                for p in scores.attrs.get("phenotype_weights", {}))),
        "evidence_type": "OBSERVATIONAL (GSE30321; no gene is perturbed)",
    }


def summary_json(info: dict, path: Path) -> None:
    path.write_text(json.dumps(info, indent=2), encoding="utf-8")
