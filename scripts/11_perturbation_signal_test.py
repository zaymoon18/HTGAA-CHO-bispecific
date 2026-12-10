"""Test whether measured perturbation outcomes propagate through the CHO network.

The question this answers, before any model is rebuilt: is there a representation
of a genetic intervention that (a) is built from *measured* perturbation
outcomes rather than from expression level alone, and (b) can still be computed
for a gene that nobody has perturbed?

The candidate representation is network propagation. For a gene g, the measured
knockout effects of the genes co-expressed with g are aggregated into a small
set of features. Those features describe what happens when genes *like g* are
perturbed. They exist for any gene with expression data, so they are available
for untested genes, and they are made of perturbation measurements, so they are
not an observational proxy.

Leakage control is the whole point of this script. When gene g is held out, its
own measured effect is excluded from every aggregate it receives, and so are
the effects of every other held-out gene in that fold. A neighbour feature is
therefore never a disguised copy of the label.

If the propagated features do not beat the observational baseline out of fold,
the redesign is not supported and the project should say so.

Run:  python scripts/11_perturbation_signal_test.py
"""
from __future__ import annotations

import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import KFold

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import PROCESSED, RAW, SEED, VALIDATION, ensure_dirs  # noqa: E402

SAMPLE_RE = re.compile(r"GSM\d+_(?P<line>[A-Za-z0-9]+)_D(?P<day>\d+)_(?P<rep>\d+)")
N_SPLITS = 10
# Several neighbourhood sizes are tried because the right scale is an empirical
# question, not something to assert. All are reported.
K_NEIGHBOURS = (10, 25, 50, 100)
PRIMARY_MOLECULE = 2


def load_log_cpm() -> pd.DataFrame:
    """Fed-batch log-CPM matrix, 35 samples. Same construction as script 04."""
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


def correlation_to_measured(log_cpm: pd.DataFrame, all_syms: list[str],
                            measured_syms: list[str],
                            sym_to_id: dict[str, str]) -> pd.DataFrame:
    """Correlation of every gene with every measured gene, across samples.

    Rows are all genes of interest, columns are the genes that carry a measured
    knockout effect. This matrix is built from expression only, so it is
    equally available for genes that were never perturbed.
    """
    rows = [s for s in all_syms if sym_to_id.get(s) in log_cpm.index]
    cols = [s for s in measured_syms if sym_to_id.get(s) in log_cpm.index]
    A = log_cpm.loc[[sym_to_id[s] for s in rows]].to_numpy(dtype=float)
    B = log_cpm.loc[[sym_to_id[s] for s in cols]].to_numpy(dtype=float)
    A = (A - A.mean(1, keepdims=True)) / (A.std(1, keepdims=True) + 1e-9)
    B = (B - B.mean(1, keepdims=True)) / (B.std(1, keepdims=True) + 1e-9)
    corr = (A @ B.T) / A.shape[1]
    return pd.DataFrame(corr, index=rows, columns=cols)


def propagate(corr: pd.DataFrame, effects: pd.Series, targets: list[str],
              allowed: set[str], k: int) -> pd.DataFrame:
    """Aggregate the measured effects of each target's nearest neighbours.

    `allowed` is the set of genes whose measured effect may be used. Holding a
    gene out means removing it from `allowed`, so neither it nor any other
    held-out gene can leak into a feature.
    """
    usable = [c for c in corr.columns if c in allowed]
    sub = corr.loc[targets, usable]
    eff = effects.loc[usable].to_numpy(dtype=float)
    out = np.full((len(targets), 4), np.nan)
    C = sub.to_numpy(dtype=float)
    for i in range(len(targets)):
        c = C[i].copy()
        # A gene is never its own neighbour.
        if targets[i] in usable:
            c[usable.index(targets[i])] = np.nan
        order = np.argsort(-np.abs(np.nan_to_num(c, nan=-np.inf)))[:k]
        w = np.abs(c[order])
        e = eff[order]
        ok = np.isfinite(w) & np.isfinite(e)
        if ok.sum() >= 3:
            w, e, cc = w[ok], e[ok], c[order][ok]
            out[i, 0] = np.average(e, weights=w)          # weighted mean effect
            out[i, 1] = e.mean()                          # unweighted mean
            out[i, 2] = np.average(e, weights=np.clip(cc, 0, None) + 1e-9)
            out[i, 3] = np.std(e)                          # local heterogeneity
    return pd.DataFrame(
        out, index=targets,
        columns=[f"nb{k}_wmean", f"nb{k}_mean", f"nb{k}_posw", f"nb{k}_sd"])


def main() -> None:
    ensure_dirs()
    feats = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    log_cpm = load_log_cpm()

    sym_to_id: dict[str, str] = {}
    for _, r in feats.iterrows():
        sym_to_id.setdefault(str(r["symbol"]), str(r["gene_id"]))

    t = screen[~screen["is_control_row"] & screen["symbol"].notna()].copy()
    t = t[t["symbol"].isin(feats["symbol"])]
    col = f"titer_molecule{PRIMARY_MOLECULE}"
    t = t.dropna(subset=[col]).drop_duplicates("symbol")
    measured_syms = t["symbol"].tolist()
    y = pd.Series(t[col].to_numpy(dtype=float), index=measured_syms)
    print(f"measured genes with expression features: {len(measured_syms)}")

    corr = correlation_to_measured(log_cpm, measured_syms, measured_syms,
                                   sym_to_id)
    genes = list(corr.index)
    y = y.loc[genes]
    print(f"genes retained after expression matching: {len(genes)}")

    # ---- fold-safe out-of-fold propagation ----
    results = {}
    oof_store = {}
    kf = KFold(n_splits=N_SPLITS, shuffle=True, random_state=SEED)
    for k in K_NEIGHBOURS:
        oof = pd.DataFrame(index=genes, columns=[f"nb{k}_wmean", f"nb{k}_mean",
                                                 f"nb{k}_posw", f"nb{k}_sd"],
                           dtype=float)
        for tr, te in kf.split(genes):
            allowed = {genes[i] for i in tr}        # held-out genes excluded
            test_genes = [genes[i] for i in te]
            oof.loc[test_genes] = propagate(corr, y, test_genes, allowed, k)
        oof_store[k] = oof
        rho, p = spearmanr(oof[f"nb{k}_wmean"], y, nan_policy="omit")
        # precision@10: of the 10 genes the feature ranks best, how many are
        # truly in the measured top 10
        pred_top = set(oof[f"nb{k}_wmean"].nlargest(10).index)
        true_top = set(y.nlargest(10).index)
        myc_rank = int(oof[f"nb{k}_wmean"].rank(ascending=False).get("Myc", -1))
        results[k] = {
            "spearman": float(rho), "p_value": float(p),
            "precision_at_10": len(pred_top & true_top) / 10,
            "myc_rank_out_of_fold": myc_rank,
            "n_genes": int(oof[f"nb{k}_wmean"].notna().sum()),
        }
        print(f"  k={k:>3}  rho={rho:+.3f} (p={p:.2g})  "
              f"precision@10={len(pred_top & true_top)/10:.2f}  "
              f"Myc rank {myc_rank} of {len(genes)}")

    best_k = max(results, key=lambda k: results[k]["spearman"])
    best = results[best_k]
    # The observational baseline this must beat, from the completed diagnosis.
    comp = json.loads((VALIDATION / "formulation_comparison.json")
                      .read_text(encoding="utf-8"))
    obs_rho = comp["observational_inputs"]["spearman_molecule2"]

    supported = bool(best["p_value"] < 0.05 and best["spearman"] > obs_rho)
    out = {
        "question": ("Do measured knockout effects propagate through the CHO "
                     "co-expression network to genes held out of the fold?"),
        "representation": ("neighbour-aggregated measured knockout effects; "
                           "computable for any gene with expression data"),
        "leakage_control": ("the held-out gene and every other gene in its "
                            "fold are removed from the neighbour pool"),
        "by_k": {str(k): v for k, v in results.items()},
        "best_k": best_k,
        "best": best,
        "observational_baseline_spearman": obs_rho,
        "redesign_supported": supported,
    }
    (VALIDATION / "perturbation_signal_test.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8")
    for k, oof in oof_store.items():
        oof.to_csv(VALIDATION / f"propagated_features_k{k}.csv")

    print(f"\nbest k={best_k}: rho={best['spearman']:+.3f}, "
          f"p={best['p_value']:.2g}")
    print(f"observational baseline: rho={obs_rho:+.3f}")
    print(f"REDESIGN SUPPORTED: {supported}")


if __name__ == "__main__":
    main()
