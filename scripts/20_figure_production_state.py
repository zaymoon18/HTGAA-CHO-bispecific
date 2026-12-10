"""Figure 10: the production-state model and the bispecific assembly axis.

Four panels, each answering a question that could sink the component if the
answer went the other way:

  A  Which estimator actually predicts each manufacturing phenotype, and does
     any of them beat predicting the mean or predicting from culture
     temperature alone? A transcriptome that only recovers the 37 C / 31 C
     shift would look predictive and teach nothing.
  B  How much of the apparent performance is replicate leakage? The same
     models are scored under a random split, which puts replicate arrays of
     one culture on both sides, and under the contiguous split, which does
     not. The gap is the cost of getting that wrong.
  C  Does the chosen model's held-out prediction track the measured specific
     productivity on cultures it never saw? Recomputed here from the series
     rather than read from a cached prediction, so the panel is an
     independent check of panel A.
  D  How much of the expressed bispecific material is the intended species?
     This is the measured assembly burden the product objective exists to
     address.

Run:  python scripts/20_figure_production_state.py
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import (FIGURES, MODELS, PROCESSED, SEED,  # noqa: E402
                       VALIDATION, ensure_dirs)
from src.product_objective import split_formats  # noqa: E402

# Component C's own code is reused rather than reimplemented, so panel C
# cannot drift away from the numbers the component reported.
_spec = importlib.util.spec_from_file_location(
    "component_c", Path(__file__).resolve().parent / "18_production_state_model.py")
component_c = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(component_c)

PANEL_C_TARGET = "qproductivity"
MODEL_COLOURS = {
    "ridge": "#2c6fbb", "elasticnet": "#59a14f",
    "random_forest": "#e1943a", "gradient_boosting": "#b4462f",
    "knn": "#8a6bbe",
    "mean_baseline": "#9aa0a6", "temperature_baseline": "#5f6368",
}
SHORT = {"ridge": "ridge", "elasticnet": "elastic\nnet",
         "random_forest": "random\nforest",
         "gradient_boosting": "gradient\nboosting", "knn": "k-NN",
         "mean_baseline": "mean\n(baseline)",
         "temperature_baseline": "temp.\n(baseline)"}


def panel_a(ax, perf: pd.DataFrame) -> None:
    phens = list(dict.fromkeys(perf["phenotype"]))
    models = list(MODEL_COLOURS)
    w = 0.11
    for j, m in enumerate(models):
        vals = [perf[(perf["phenotype"] == p) & (perf["model"] == m)]
                ["oof_spearman_grouped"].max() for p in phens]
        x = np.arange(len(phens)) + (j - len(models) / 2 + 0.5) * w
        ax.bar(x, vals, width=w, color=MODEL_COLOURS[m],
               label=SHORT[m].replace("\n", " "),
               hatch="//" if m.endswith("_baseline") else None,
               edgecolor="white", linewidth=0.4)
    ax.axhline(0, color="#333", linewidth=0.8)
    ax.set_xticks(np.arange(len(phens)))
    ax.set_xticklabels([p.replace(" ", "\n") for p in phens], fontsize=7)
    ax.set_ylabel("held-out Spearman\n(contiguous split)", fontsize=8)
    ax.set_title("A  Which model predicts which phenotype\n"
                 "hatched = baselines that use no transcriptome",
                 fontsize=9, loc="left")
    ax.legend(fontsize=6, ncol=4, frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, -0.22))
    ax.tick_params(labelsize=7)


def panel_b(ax, perf: pd.DataFrame, meta: dict) -> None:
    rows = []
    for phen, info in meta.items():
        best = info["best_model_overall"]
        r = perf[(perf["phenotype"] == phen) & (perf["model"] == best)].iloc[0]
        rows.append((phen, best, r["oof_spearman_grouped"],
                     r["oof_spearman_random_split"]))
    if not rows:
        ax.axis("off")
        return
    y = np.arange(len(rows))
    ax.barh(y + 0.19, [r[3] for r in rows], height=0.36, color="#d4a0a0",
            label="random split (replicates split)")
    ax.barh(y - 0.19, [r[2] for r in rows], height=0.36, color="#2c6fbb",
            label="contiguous split (cultures held out)")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r[0]}\n({r[1].replace('_', ' ')})" for r in rows],
                       fontsize=7)
    ax.axvline(0, color="#333", linewidth=0.8)
    ax.set_xlabel("held-out Spearman", fontsize=8)
    ax.set_title("B  What splitting replicates buys you\n"
                 "the gap is leakage, not performance",
                 fontsize=9, loc="left")
    ax.legend(fontsize=6, frameon=False, loc="lower right")
    ax.tick_params(labelsize=7)
    ax.invert_yaxis()


def panel_c(ax, meta: dict) -> None:
    name = meta[PANEL_C_TARGET]["best_model_overall"]
    genes, pheno = component_c.load_series()
    X = genes.T.to_numpy(dtype=float)
    y = pheno[PANEL_C_TARGET].to_numpy(dtype=float)
    temp = pheno["temperature"].to_numpy(dtype=float)
    keep = np.isfinite(y)
    fold = component_c.contiguous_folds(int(keep.sum()), component_c.N_FOLDS)
    pred = component_c.out_of_fold(X[keep], y[keep], temp[keep], fold,
                                   name, SEED)
    ok = np.isfinite(pred)
    rho, p = spearmanr(y[keep][ok], pred[ok])
    ax.scatter(y[keep][ok], pred[ok], s=14, alpha=0.6,
               c=temp[keep][ok], cmap="coolwarm", edgecolor="none")
    lo = float(min(y[keep][ok].min(), pred[ok].min()))
    hi = float(max(y[keep][ok].max(), pred[ok].max()))
    ax.plot([lo, hi], [lo, hi], color="#888", linestyle="--", linewidth=0.8)
    ax.set_xlabel("measured specific productivity", fontsize=8)
    ax.set_ylabel("held-out prediction", fontsize=8)
    ax.set_title(f"C  {name.replace('_', ' ')} on cultures it never saw\n"
                 f"Spearman {rho:+.3f}, p = {p:.1e}, n = {int(ok.sum())} "
                 f"arrays  (colour = culture temperature)",
                 fontsize=9, loc="left")
    ax.tick_params(labelsize=7)


def panel_d(ax, bis: pd.DataFrame, burden: dict) -> None:
    v = bis["purity_pct"].dropna()
    ax.hist(v, bins=22, color="#59a14f", edgecolor="white", linewidth=0.5)
    med = burden["median_pct_correct"]
    ax.axvline(med, color="#b4462f", linewidth=1.6)
    ax.axvline(50, color="#333", linestyle=":", linewidth=1.0)
    ax.annotate(f"median {med:.1f}% correct\n"
                f"= {100 - med:.1f}% misassembled",
                xy=(med, ax.get_ylim()[1] * 0.92),
                xytext=(6, 0), textcoords="offset points",
                fontsize=7, color="#b4462f", va="top")
    ax.annotate(f"{burden['n_below_50_pct_correct']} of "
                f"{burden['n_measured']} below 50%",
                xy=(50, ax.get_ylim()[1] * 0.45),
                xytext=(-80, 0), textcoords="offset points", fontsize=7)
    ax.set_xlabel("intact-MS purity: % intended bispecific species",
                  fontsize=8)
    ax.set_ylabel("molecules", fontsize=8)
    ax.set_title("D  The measured assembly burden\n"
                 "GDPa4 bispecifics; monospecific parents have no "
                 "mispairing to make", fontsize=9, loc="left")
    ax.tick_params(labelsize=7)


def main() -> None:
    ensure_dirs()
    perf = pd.read_csv(VALIDATION / "gse30321_model_comparison.csv")
    model = json.loads((MODELS / "production_state_model.json")
                       .read_text(encoding="utf-8"))
    meta = model["per_phenotype"]
    check = json.loads((VALIDATION / "bispecific_assembly_check.json")
                       .read_text(encoding="utf-8"))
    quality = pd.read_csv(PROCESSED / "gdpa4_product_quality.csv")
    bis, _ = split_formats(quality)

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.4))
    panel_a(axes[0, 0], perf)
    panel_b(axes[0, 1], perf, meta)
    panel_c(axes[1, 0], meta)
    panel_d(axes[1, 1], bis, check["measured_assembly_burden"])

    fig.suptitle(
        "Component C: CHO transcriptomic state to measured manufacturing "
        "phenotype (GSE30321, 295 arrays, 121 cultures), and the bispecific "
        "assembly axis (GDPa4).\nBoth layers are OBSERVATIONAL. No gene is "
        "perturbed in either dataset, so neither shows that moving a gene "
        "causes the outcome; they enter the ranking as objectives, not as "
        "predicted effects.",
        fontsize=9.5, y=0.985)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES / f"fig10_production_state_model.{ext}",
                    dpi=200, bbox_inches="tight")
    print("wrote figures/fig10_production_state_model.png / .pdf")


if __name__ == "__main__":
    main()
