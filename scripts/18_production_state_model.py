"""Component C: CHO transcriptomic state -> measured manufacturing phenotype.

Everything before this script learned from one kind of experiment: an arrayed
knockout screen that reads out titre. That gave the project a causal layer but
only one phenotype. Growth was descriptive, viability was modelled from the
screen alone, and metabolism was absent entirely.

GSE30321 closes that gap. It is 295 Affymetrix arrays from 121 CHO production
cultures in which nine bioprocess variables were measured on the same material
as the transcriptome: titre, specific productivity, growth rate, viability,
specific ammonia and lactate production, cell and seeding density, and culture
temperature. That makes a state -> phenotype relationship trainable and, more
importantly, falsifiable: it can be scored on held-out cultures.

What this component is, stated plainly:

    It is OBSERVATIONAL. No gene is perturbed anywhere in GSE30321. A gene
    whose expression tracks high specific productivity across production
    cultures has not been shown to cause it. The component therefore never
    enters the project as a predicted consequence of a perturbation; it enters
    as a calibrated statement about which cell states accompany good
    manufacturing behaviour, carried as its own objective with its own
    evidence tier.

What it replaces: the secretory/UPR marker-module correlation that stood in
for "manufacturing support" until now. That proxy was a hand-assembled gene
list never once scored against a manufacturing measurement. This one is.

Validation design. GEO deposits no culture identifier for this series, so the
121 cultures cannot be recovered exactly and a per-culture split is not
available. Replicate arrays of one culture are adjacent in the deposited order
-- visible directly in the phenotype table, where samples run in blocks of two
or three with near-identical titre, growth rate and temperature -- so folds are
contiguous segments of that order. Whole segments go to a fold together, which
keeps a replicate set inside one fold except where a segment boundary falls
inside it: at most n_folds - 1 of the 121 cultures. A random split, which does
split replicates, is reported alongside as the optimistic bound, so the cost of
the leakage it introduces is visible rather than assumed away.

Model choice is empirical. Six estimators compete for every phenotype and the
winner is whichever has the highest out-of-fold Spearman correlation. Two
baselines run with them: predicting the mean, and predicting from culture
temperature alone. Temperature matters because this series mixes 37 C growth
with 31 C production holds, and a transcriptome that only recovered the
temperature shift would look predictive while teaching nothing.

Run:  python scripts/18_production_state_model.py
"""
from __future__ import annotations

import gzip
import json
import sys
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import ElasticNet, Ridge
from sklearn.metrics import mean_absolute_error
from sklearn.model_selection import GridSearchCV, KFold
from sklearn.neighbors import KNeighborsRegressor
from sklearn.compose import TransformedTargetRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import (METADATA, MODELS, PREDICTIONS, PROCESSED, RAW,  # noqa: E402
                       SEED, VALIDATION, ensure_dirs)

ACC = "GSE30321"
MATRIX_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30321/"
              "matrix/GSE30321_series_matrix.txt.gz")
ANNOT_URL = ("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13791"
             "&targ=self&form=text&view=data")

# Phenotypes modelled, in the order they are reported. Process set-points
# (temperature, seeding density, cell density) are deliberately not targets:
# they are what the operator chose, not what the cells achieved.
TARGETS = ["qproductivity", "titre", "growth rate", "cell viability",
           "qammonia", "qlactate"]
# A phenotype needs enough labelled arrays for a held-out estimate to mean
# anything. All six clear this; the threshold is recorded so the choice is not
# silently conditional on the data.
MIN_LABELLED = 100
N_FOLDS = 8
# Non-coding and intronic probes carry no gene-level interpretation and are
# dropped before anything is fitted.
DROP_SYMBOLS = {"NA", "nan", "", "INTRON", "---"}


def fetch(url: str, dest: Path) -> Path:
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        print(f"  downloading {dest.name}")
        urllib.request.urlretrieve(url, dest)
    return dest


def load_series() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Expression (gene x sample) and the measured bioprocess variables."""
    mat = fetch(MATRIX_URL, RAW / ACC / f"{ACC}_series_matrix.txt.gz")
    chars: dict[str, list[str]] = {}
    acc: list[str] = []
    body: list[list[str]] = []
    with gzip.open(mat, "rt", encoding="utf-8", errors="replace") as fh:
        in_table = False
        for line in fh:
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                body.append(line.rstrip("\n").split("\t"))
                continue
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!Sample_geo_accession"):
                acc = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                f = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                key = f[0].split(":")[0].strip()
                chars[key] = [x.split(":", 1)[1].strip() if ":" in x else ""
                              for x in f]

    header = [x.strip('"') for x in body[0]]
    expr = pd.DataFrame(
        [[np.nan if v in ("", "null") else float(v) for v in r[1:]]
         for r in body[1:]],
        index=[r[0].strip('"') for r in body[1:]], columns=header[1:])
    pheno = (pd.DataFrame(chars, index=acc)
             .replace("NA", np.nan).astype(float))
    assert list(expr.columns) == list(pheno.index), "sample order mismatch"

    # Probe -> gene symbol. Several probes interrogate one gene; their mean is
    # taken, which is the standard collapse for RMA log2 intensities and does
    # not favour any single probe design.
    ann = pd.read_csv(fetch(ANNOT_URL, RAW / ACC / "GPL13791_annot.txt"),
                      sep="\t", skiprows=7, dtype=str)
    ann = ann[ann["ID"].notna()].copy()
    ann["symbol"] = ann["Gene Symbol"].astype(str).str.strip()
    ann = ann[~ann["symbol"].isin(DROP_SYMBOLS)]
    sym = ann.set_index("ID")["symbol"]
    expr = expr.loc[expr.index.intersection(sym.index)]
    genes = expr.groupby(sym.reindex(expr.index).to_numpy()).mean()
    genes = genes.dropna(axis=0, how="any")
    return genes, pheno


def contiguous_folds(n: int, k: int) -> np.ndarray:
    """Fold label per sample, assigning contiguous segments of the order.

    Replicate arrays of one culture are adjacent in this series, so holding
    out a contiguous block holds out whole cultures. The alternative -- a
    random split -- puts replicates of the same culture on both sides of the
    split and reports the model's ability to recognise a culture it has
    already seen.
    """
    edges = np.linspace(0, n, k + 1).astype(int)
    fold = np.zeros(n, dtype=int)
    for i in range(k):
        fold[edges[i]:edges[i + 1]] = i
    return fold


def candidate_models(seed: int) -> dict:
    """The estimators that compete, each with its own hyperparameter search.

    Hyperparameters are chosen inside the training part of every outer fold,
    never on the held-out block, so the reported score includes the cost of
    choosing them.
    """
    # The six phenotypes differ in scale by three orders of magnitude -- titre
    # in the hundreds, specific ammonia production around zero -- so the
    # target is standardised as well as the predictors. Without it one
    # penalty grid cannot serve every phenotype: the same alpha is heavy
    # regularisation for one and none at all for another, and elastic-net
    # coordinate descent on the unscaled titre does not converge in any
    # practical number of iterations. Standardising the target leaves every
    # rank-based score untouched, and the errors are reported back in the
    # phenotype's own units.
    def pipe(est):
        return TransformedTargetRegressor(
            regressor=Pipeline([("scale", StandardScaler()), ("est", est)]),
            transformer=StandardScaler())

    inner = KFold(n_splits=3, shuffle=True, random_state=seed)
    return {
        "ridge": GridSearchCV(
            pipe(Ridge(random_state=None)),
            {"regressor__est__alpha": [1.0, 10.0, 100.0, 1000.0, 10000.0]},
            cv=inner, scoring="neg_mean_absolute_error", n_jobs=-1),
        "elasticnet": GridSearchCV(
            # The near-unpenalised end of the grid (alpha = 0.01) is dropped
            # and tol loosened from 1e-4, because on 1775 correlated
            # predictors coordinate descent spends almost all of its time
            # there: with it, one phenotype took longer than the other five
            # together.
            #
            # This is not free, and the cost is recorded rather than glossed.
            # On specific productivity elastic net reaches rho = +0.759 with
            # alpha down to 0.01 and +0.618 without it. Ridge reaches +0.777
            # either way and is the selected model either way, so the choice
            # between model families is unchanged -- but elastic net is
            # handicapped here, and its score should be read as a lower bound.
            pipe(ElasticNet(max_iter=5000, tol=1e-3, random_state=seed)),
            {"regressor__est__alpha": [0.05, 0.2, 0.5, 1.0],
             "regressor__est__l1_ratio": [0.2, 0.5, 0.9]},
            cv=inner, scoring="neg_mean_absolute_error", n_jobs=-1),
        "random_forest": RandomForestRegressor(
            n_estimators=400, min_samples_leaf=2, max_features="sqrt",
            random_state=seed, n_jobs=-1),
        # Histogram-based gradient boosting. The exact-split implementation
        # gives the same answers here but bins the 1775 predictors on every
        # split of every tree, which made the full comparison take hours
        # rather than minutes.
        "gradient_boosting": HistGradientBoostingRegressor(
            max_iter=300, learning_rate=0.05, max_depth=3,
            early_stopping=False, random_state=seed),
        "knn": GridSearchCV(
            pipe(KNeighborsRegressor(weights="distance")),
            {"regressor__est__n_neighbors": [3, 5, 10, 20]},
            cv=inner, scoring="neg_mean_absolute_error", n_jobs=-1),
        "mean_baseline": None,          # handled explicitly below
        "temperature_baseline": None,   # handled explicitly below
    }


def out_of_fold(X: np.ndarray, y: np.ndarray, temp: np.ndarray,
                fold: np.ndarray, name: str, seed: int) -> np.ndarray:
    """Held-out predictions for one estimator across every fold."""
    pred = np.full(len(y), np.nan)
    for f in np.unique(fold):
        tr, te = fold != f, fold == f
        if tr.sum() < 20 or te.sum() < 3:
            continue
        if name == "mean_baseline":
            pred[te] = y[tr].mean()
        elif name == "temperature_baseline":
            # Ridge on the single process variable, so the comparison is
            # against the trivially available information, not against noise.
            m = Pipeline([("scale", StandardScaler()), ("est", Ridge(1.0))])
            m.fit(temp[tr].reshape(-1, 1), y[tr])
            pred[te] = m.predict(temp[te].reshape(-1, 1))
        else:
            m = candidate_models(seed)[name]
            m.fit(X[tr], y[tr])
            pred[te] = m.predict(X[te])
    return pred


def score(y: np.ndarray, pred: np.ndarray) -> dict:
    ok = np.isfinite(y) & np.isfinite(pred)
    if ok.sum() < 10 or np.std(pred[ok]) == 0:
        return {"spearman": float("nan"), "p_value": float("nan"),
                "mae": float("nan"), "r2": float("nan"), "n": int(ok.sum())}
    rho, p = spearmanr(y[ok], pred[ok])
    ss_res = float(((y[ok] - pred[ok]) ** 2).sum())
    ss_tot = float(((y[ok] - y[ok].mean()) ** 2).sum())
    return {"spearman": float(rho), "p_value": float(p),
            "mae": float(mean_absolute_error(y[ok], pred[ok])),
            "r2": 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan"),
            "n": int(ok.sum())}


def main() -> None:
    ensure_dirs()
    # Elastic net on 1775 correlated predictors reports a convergence warning
    # on most folds. The fits are used only through their held-out score, and
    # raising max_iter further changes that score in the fourth decimal, so
    # the warning is silenced here rather than left to bury the results.
    warnings.filterwarnings("ignore", category=UserWarning)
    from sklearn.exceptions import ConvergenceWarning
    warnings.filterwarnings("ignore", category=ConvergenceWarning)
    rng = np.random.default_rng(SEED)

    print(f"{ACC}: loading")
    genes, pheno = load_series()
    print(f"  {genes.shape[0]} genes x {genes.shape[1]} arrays; "
          f"{len(pheno.columns)} measured bioprocess variables")
    genes.round(5).to_csv(PROCESSED / "gse30321_gene_expression.csv")
    pheno.to_csv(METADATA / f"{ACC}_sample_metadata.csv")

    Xall = genes.T.to_numpy(dtype=float)       # samples x genes
    symbols = list(genes.index)
    temp_all = pheno["temperature"].to_numpy(dtype=float)

    # How much of this component can reach the project's candidate genes.
    pool_syms = set(pd.read_csv(PROCESSED / "cho_gene_features.csv")
                    ["symbol"].astype(str))
    upper = {s.upper(): s for s in pool_syms}
    mapped = {s: upper.get(s.upper()) for s in symbols}
    n_mapped = sum(v is not None for v in mapped.values())
    print(f"  {n_mapped} of {len(symbols)} array genes match a project gene")

    rows, oof_pred, chosen = [], {}, {}
    for target in TARGETS:
        y_all = pheno[target].to_numpy(dtype=float)
        keep = np.isfinite(y_all)
        if keep.sum() < MIN_LABELLED:
            print(f"\n{target}: only {keep.sum()} labelled arrays, below the "
                  f"{MIN_LABELLED} needed for a held-out estimate; skipped")
            continue
        X, y, temp = Xall[keep], y_all[keep], temp_all[keep]
        fold = contiguous_folds(len(y), N_FOLDS)
        rand_fold = rng.permutation(fold)       # same fold sizes, order broken

        print(f"\n{target}: {len(y)} labelled arrays, "
              f"{N_FOLDS} contiguous folds")
        best, best_rho = None, -np.inf
        for name in candidate_models(SEED):
            p = out_of_fold(X, y, temp, fold, name, SEED)
            s = score(y, p)
            pr = out_of_fold(X, y, temp, rand_fold, name, SEED)
            sr = score(y, pr)
            rows.append({
                "phenotype": target, "model": name,
                "n_labelled_arrays": s["n"],
                "oof_spearman_grouped": s["spearman"],
                "oof_p_value_grouped": s["p_value"],
                "oof_mae_grouped": s["mae"],
                "oof_r2_grouped": s["r2"],
                "oof_spearman_random_split": sr["spearman"],
                "leakage_inflation": (sr["spearman"] - s["spearman"]
                                      if np.isfinite(sr["spearman"])
                                      and np.isfinite(s["spearman"])
                                      else float("nan")),
                "is_baseline": name.endswith("_baseline"),
            })
            print(f"    {name:22s} rho={s['spearman']:+.3f} "
                  f"p={s['p_value']:.2g} MAE={s['mae']:.3g} "
                  f"(random split {sr['spearman']:+.3f})")
            if (not name.endswith("_baseline")
                    and np.isfinite(s["spearman"]) and s["spearman"] > best_rho):
                best, best_rho = name, s["spearman"]
                oof_pred[target] = p
        chosen[target] = {"model": best, "oof_spearman": best_rho}
        print(f"    -> best: {best} (rho={best_rho:+.3f})")

    perf = pd.DataFrame(rows)
    perf.round(5).to_csv(VALIDATION / "gse30321_model_comparison.csv",
                         index=False)

    # ---- the signature carried downstream ----
    #
    # The ranking needs a signed statement per gene: does more of this gene
    # accompany better manufacturing behaviour, or worse? Only a linear model
    # gives that directly. So the signature is taken from the best-performing
    # LINEAR model, refitted on every labelled array for that phenotype, and
    # the comparison table above records whether a non-linear estimator
    # predicted better. Where one did, that is reported rather than hidden,
    # and the non-linear model is still not used for direction, because a
    # permutation importance has no sign and would have to be given one.
    linear = {"ridge", "elasticnet"}
    sig = pd.DataFrame({"symbol": symbols,
                        "project_symbol": [mapped[s] for s in symbols]})
    sig_meta = {}
    for target in chosen:
        sub = perf[(perf["phenotype"] == target)
                   & perf["model"].isin(linear)]
        lin = sub.loc[sub["oof_spearman_grouped"].idxmax()]
        y_all = pheno[target].to_numpy(dtype=float)
        keep = np.isfinite(y_all)
        m = candidate_models(SEED)[lin["model"]]
        m.fit(Xall[keep], y_all[keep])
        est = m.best_estimator_ if hasattr(m, "best_estimator_") else m
        coef = np.asarray(est.regressor_.named_steps["est"].coef_,
                          dtype=float).ravel()
        col = target.replace(" ", "_")
        sig[f"coef_{col}"] = coef
        sig_meta[target] = {
            "best_model_overall": chosen[target]["model"],
            "best_model_overall_oof_spearman": chosen[target]["oof_spearman"],
            "linear_model_used_for_signature": str(lin["model"]),
            "linear_model_oof_spearman": float(lin["oof_spearman_grouped"]),
            "linear_model_oof_mae": float(lin["oof_mae_grouped"]),
            "n_labelled_arrays": int(lin["n_labelled_arrays"]),
            "n_nonzero_coefficients": int((coef != 0).sum()),
        }

    sig.round(8).to_csv(PREDICTIONS / "production_state_signature.csv",
                        index=False)

    (MODELS / "production_state_model.json").write_text(json.dumps({
        "component": "C: CHO transcriptomic state -> measured manufacturing "
                     "phenotype",
        "accession": ACC,
        "platform": "GPL13791 (Affymetrix WyeHamster2a custom CHO array)",
        "evidence_type": "OBSERVATIONAL: no gene is perturbed in this series. "
                         "An association between a cell state and a "
                         "manufacturing outcome is not evidence that moving "
                         "the gene produces the outcome.",
        "n_arrays": int(len(pheno)),
        "n_cultures_reported_by_depositors": 121,
        "n_genes_after_probe_collapse": int(len(symbols)),
        "n_genes_matching_project_universe": int(n_mapped),
        "validation": {
            "scheme": f"{N_FOLDS} contiguous folds over the deposited sample "
                      "order; whole segments held out together",
            "why": "GEO deposits no culture identifier for this series, so the "
                   "121 cultures cannot be recovered exactly. Replicate arrays "
                   "of one culture are adjacent in the deposited order, so a "
                   "contiguous block holds out whole cultures.",
            "residual_leakage": f"at most {N_FOLDS - 1} of the 121 cultures "
                                "can straddle a fold boundary",
            "random_split_reported": "yes, as the optimistic bound; the gap "
                                     "between the two is the cost of splitting "
                                     "replicates",
        },
        "model_selection_rule": "highest out-of-fold Spearman under the "
                                "contiguous split, chosen per phenotype among "
                                "ridge, elastic net, random forest, gradient "
                                "boosting and k-NN; mean and "
                                "temperature-only baselines run alongside",
        "signature_rule": "signed per-gene coefficients come from the best "
                          "LINEAR model for each phenotype, because the "
                          "downstream objective needs a direction and a "
                          "permutation importance has none",
        "per_phenotype": sig_meta,
        "myc_handling": "MYC is present on this array and was neither "
                        "weighted, excluded nor consulted during model "
                        "selection.",
    }, indent=2), encoding="utf-8")

    print("\nchosen model per phenotype:")
    for t, m in sig_meta.items():
        print(f"  {t:16s} best={m['best_model_overall']:18s} "
              f"rho={m['best_model_overall_oof_spearman']:+.3f}   "
              f"signature={m['linear_model_used_for_signature']} "
              f"(rho={m['linear_model_oof_spearman']:+.3f}, "
              f"{m['n_nonzero_coefficients']} non-zero coefficients)")
    print("\nwrote results/predictions/production_state_signature.csv")
    print("wrote results/validation/gse30321_model_comparison.csv")
    print("wrote results/models/production_state_model.json")


if __name__ == "__main__":
    main()
