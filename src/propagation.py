"""Represent a genetic intervention by the measured outcomes of similar ones.

The project needs a representation of "what happens if this gene is perturbed"
that can be computed for a gene nobody has perturbed. Expression level alone is
such a representation, but the diagnosis in decision 7b showed it carries no
signal for perturbation outcome.

The representation here is built from perturbation measurements instead. For a
gene g, the measured knockout effects of the genes co-expressed with g are
aggregated into a few features. Those features say what happened when genes
functionally similar to g were knocked out. They require only expression data
for g itself, so they exist for untested genes.

Two rules keep this honest and they are enforced in code, not by convention:

  * a gene is never its own neighbour, so a measured gene cannot receive its
    own label as a feature;
  * the caller passes the set of genes whose measurements may be used, so
    cross-validation can exclude every held-out gene from every aggregate.
"""
from __future__ import annotations

import gzip
import re

import numpy as np
import pandas as pd

SAMPLE_RE = re.compile(r"GSM\d+_(?P<line>[A-Za-z0-9]+)_D(?P<day>\d+)_(?P<rep>\d+)")

# Neighbourhood size. Chosen in scripts/11_perturbation_signal_test.py by
# out-of-fold Spearman across k = 10, 25, 50, 100 against the measured effect,
# before any downstream ranking was built and without reference to Myc.
K_NEIGHBOURS = 25

FEATURE_NAMES = [f"nb{K_NEIGHBOURS}_wmean", f"nb{K_NEIGHBOURS}_mean",
                 f"nb{K_NEIGHBOURS}_posw", f"nb{K_NEIGHBOURS}_sd"]


def load_log_cpm(raw_dir) -> pd.DataFrame:
    """Fed-batch log-CPM matrix (35 samples), as built everywhere else."""
    frames = {}
    for path in sorted((raw_dir / "GSE217637").glob("*.txt.gz")):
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


def correlation_to_measured(log_cpm: pd.DataFrame, row_syms: list[str],
                            measured_syms: list[str],
                            sym_to_id: dict[str, str]) -> pd.DataFrame:
    """Expression correlation of each gene with each measured gene.

    Built from expression only, so an untested gene gets a row on exactly the
    same footing as a tested one.
    """
    rows = [s for s in row_syms if sym_to_id.get(s) in log_cpm.index]
    cols = [s for s in measured_syms if sym_to_id.get(s) in log_cpm.index]
    A = log_cpm.loc[[sym_to_id[s] for s in rows]].to_numpy(dtype=float)
    B = log_cpm.loc[[sym_to_id[s] for s in cols]].to_numpy(dtype=float)
    A = (A - A.mean(1, keepdims=True)) / (A.std(1, keepdims=True) + 1e-9)
    B = (B - B.mean(1, keepdims=True)) / (B.std(1, keepdims=True) + 1e-9)
    return pd.DataFrame((A @ B.T) / A.shape[1], index=rows, columns=cols)


COLLAPSE_PCT = 50.0      # the screen's production-collapse threshold
N_BOOT = 200


def propagate_full(corr: pd.DataFrame, effects: pd.Series, targets: list[str],
                   allowed: set[str], k: int = K_NEIGHBOURS,
                   seed: int = 0) -> pd.DataFrame:
    """The deployed estimator: predict a gene's knockout outcome from its
    neighbours' measured outcomes.

    This is a k-nearest-neighbour regression in co-expression space over
    measured perturbation results. It was selected over the richer learners in
    scripts/14_specification_diagnosis.py, where adding the twelve
    observational cell-state features drove out-of-fold performance to zero:
    with 176 labelled genes a flexible model cannot tell the one informative
    input from twelve uninformative ones.

    Returns, per target gene:
      pred_titer      weighted mean of the neighbours' measured titres, already
                      on the screen's "% of control" scale
      p_collapse      weighted fraction of neighbours whose knockout collapsed
                      production, so risk is estimated from measurements too
      pred_sd         bootstrap spread over resampled neighbourhoods
      n_neighbours    how many measured neighbours the estimate rests on
      mean_abs_corr   how tight that neighbourhood is
    """
    rng = np.random.default_rng(seed)
    usable = [c for c in corr.columns if c in allowed]
    pos = {s: i for i, s in enumerate(usable)}
    C = corr.loc[targets, usable].to_numpy(dtype=float)
    eff = effects.loc[usable].to_numpy(dtype=float)
    collapsed = (eff < COLLAPSE_PCT).astype(float)

    out = np.full((len(targets), 5), np.nan)
    for i, g in enumerate(targets):
        c = C[i].copy()
        if g in pos:
            c[pos[g]] = np.nan
        order = np.argsort(-np.abs(np.nan_to_num(c, nan=-np.inf)))[:k]
        cc, e, col = c[order], eff[order], collapsed[order]
        ok = np.isfinite(cc) & np.isfinite(e)
        if ok.sum() < 3:
            continue
        cc, e, col = cc[ok], e[ok], col[ok]
        w = np.abs(cc)
        out[i, 0] = np.average(e, weights=w)
        out[i, 1] = np.average(col, weights=w)
        idx = rng.integers(0, len(e), size=(N_BOOT, len(e)))
        out[i, 2] = np.array([np.average(e[j], weights=w[j])
                              for j in idx]).std()
        out[i, 3] = len(e)
        out[i, 4] = w.mean()
    return pd.DataFrame(
        out, index=targets,
        columns=["pred_titer", "p_collapse", "pred_sd", "n_neighbours",
                 "mean_abs_corr"])


class NeighbourTiterRegressor:
    """Adapter so the propagation estimate reaches the existing search code.

    The prediction is already computed per gene; this object simply exposes it
    through the `.predict` interface that gene_direction_effects expects.
    """

    column = "pred_titer"

    def predict(self, X: pd.DataFrame) -> np.ndarray:
        return np.asarray(X[self.column], dtype=float)


class NeighbourCollapseClassifier:
    """Collapse risk from the same neighbourhood, as a two-column probability."""

    column = "p_collapse"

    def predict_proba(self, X: pd.DataFrame) -> np.ndarray:
        p = np.clip(np.asarray(X[self.column], dtype=float), 0.0, 1.0)
        return np.column_stack([1.0 - p, p])


def propagate(corr: pd.DataFrame, effects: pd.Series, targets: list[str],
              allowed: set[str], k: int = K_NEIGHBOURS) -> pd.DataFrame:
    """Neighbour-aggregated measured effects for each target gene.

    `allowed` lists the genes whose measured effect may contribute. Excluding
    the held-out fold from `allowed` is what makes the out-of-fold estimate
    honest; excluding the target itself is enforced here regardless.
    """
    usable = [c for c in corr.columns if c in allowed]
    pos = {s: i for i, s in enumerate(usable)}
    C = corr.loc[targets, usable].to_numpy(dtype=float)
    eff = effects.loc[usable].to_numpy(dtype=float)
    out = np.full((len(targets), 4), np.nan)
    for i, g in enumerate(targets):
        c = C[i].copy()
        if g in pos:
            c[pos[g]] = np.nan          # a gene is never its own neighbour
        order = np.argsort(-np.abs(np.nan_to_num(c, nan=-np.inf)))[:k]
        cc, e = c[order], eff[order]
        ok = np.isfinite(cc) & np.isfinite(e)
        if ok.sum() >= 3:
            cc, e = cc[ok], e[ok]
            out[i, 0] = np.average(e, weights=np.abs(cc))
            out[i, 1] = e.mean()
            out[i, 2] = np.average(e, weights=np.clip(cc, 0, None) + 1e-9)
            out[i, 3] = e.std()
    return pd.DataFrame(out, index=targets, columns=FEATURE_NAMES)
