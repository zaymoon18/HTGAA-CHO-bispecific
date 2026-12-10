"""Figure: what the perturbation-aware representation changed, and what it did not.

Three honest panels: the neighbourhood-size scan that chose k before anything
downstream was built, the out-of-fold comparison of the two representations on
identical folds, and where Myc sits as an untouched positive control.

Run:  python scripts/13_figure_perturbation_model.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import FIGURES, MODELS, VALIDATION, ensure_dirs  # noqa: E402

BLUE, ORANGE, GREEN, GREY = "#2b6cb0", "#c05621", "#2f855a", "#8a8f98"
plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 300, "font.size": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 10, "axes.titleweight": "bold",
})


def main() -> None:
    ensure_dirs()
    sig = json.loads((VALIDATION / "perturbation_signal_test.json")
                     .read_text(encoding="utf-8"))
    sel = json.loads((MODELS / "perturbation_model_selection.json")
                     .read_text(encoding="utf-8"))
    oof = sel["out_of_fold"]
    specs = sel["why_not_a_richer_learner"]

    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.4))

    # A: the k scan that selected the neighbourhood size
    ax = axes[0]
    ks = sorted(int(k) for k in sig["by_k"])
    rhos = [sig["by_k"][str(k)]["spearman"] for k in ks]
    ps = [sig["by_k"][str(k)]["p_value"] for k in ks]
    ax.plot(ks, rhos, "o-", color=BLUE, lw=1.6)
    for k, r, p in zip(ks, rhos, ps):
        ax.annotate(f"p={p:.3f}", (k, r), textcoords="offset points",
                    xytext=(0, 7), ha="center", fontsize=6.5, color=GREY)
    best_k = sig["best_k"]
    ax.axvline(best_k, color=ORANGE, ls="--", lw=1,
               label=f"selected k={best_k}")
    ax.axhline(sig["observational_baseline_spearman"], color=GREY, ls=":",
               lw=1.2, label="observational baseline")
    ax.set_xscale("log")
    ax.set_xticks(ks)
    ax.set_xticklabels(ks)
    ax.set_xlabel("co-expression neighbours used (k)")
    ax.set_ylabel(r"out-of-fold Spearman $\rho$")
    ax.set_title("A  Neighbourhood size chosen\nbefore any ranking was built")
    ax.legend(fontsize=6.5, frameon=False, loc="lower right")

    # B: where the signal survives along the model chain
    ax = axes[1]
    short = {
        "A  propagated feature alone, no model": "propagated\nalone",
        "B  ridge on augmented, direct titre": "+ ridge",
        "B  elasticnet on augmented, direct titre": "+ elastic\nnet",
        "B  random_forest on augmented, direct titre": "+ random\nforest",
        "C  hurdle composite, augmented": "hurdle\naugm.",
        "D  hurdle composite, observational only": "hurdle\nobserv.",
    }
    rows = [s for s in specs if s["specification"] in short]
    labels = [short[s["specification"]] for s in rows]
    vals = [s["spearman"] for s in rows]
    colours = [BLUE if i == 0 else GREY for i in range(len(rows))]
    bars = ax.bar(range(len(rows)), vals, color=colours, width=.65)
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels(labels, fontsize=6.5)
    ax.axhline(0, color="k", lw=.8)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2,
                v + (.006 if v >= 0 else -.018),
                f"{v:+.3f}", ha="center", fontsize=6.8, fontweight="bold")
    ax.set_ylabel(r"out-of-fold Spearman $\rho$")
    ax.set_ylim(min(vals) - .04, max(vals) + .06)
    ax.set_title("B  Adding features destroys\nthe signal (same folds)")

    # C: Myc as an untouched positive control
    ax = axes[2]
    ax.axis("off")
    n = oof["n_genes"]
    txt = (
        "Deployed model, out of fold\n\n"
        f"Spearman        {oof['spearman_expected_titer']:+.3f} "
        f"(p={oof['p_value']:.3f})\n"
        f"precision@10    {oof['precision_at_10']:.2f} "
        f"(random {oof['random_at_10']:.3f})\n"
        f"MAE             {oof['mae']:.1f} points\n\n"
        "Myc: independent positive control\n\n"
        f"model rank      {oof['myc_rank']:>4} of {n}\n"
        f"measured rank      1 of {n}\n\n"
        "Myc chose nothing here: not k, not\n"
        "the model, not a threshold. It is\n"
        "recovered poorly and that is reported,\n"
        "not tuned away. Its knockout reaches\n"
        "214% of control and its neighbours\n"
        "do not behave that way.")
    ax.text(0, 1, txt, va="top", ha="left", fontsize=8, family="monospace",
            color="#1a1a1a")
    ax.set_title("C  Positive control, not a target", loc="left")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES / f"fig09_perturbation_model.{ext}",
                    bbox_inches="tight")
    plt.close(fig)
    print("  figures/fig09_perturbation_model.png / .pdf")


if __name__ == "__main__":
    main()
