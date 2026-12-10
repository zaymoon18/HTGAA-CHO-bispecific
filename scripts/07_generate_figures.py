"""Generate every figure, each from the analysis outputs on disk.

Figures are written as PNG (300 dpi) and PDF with the same basename.

Run:  python scripts/07_generate_figures.py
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
from src.paths import (CANDIDATES, FIGURES, METADATA, MODELS, PREDICTIONS,  # noqa: E402
                       PROCESSED, VALIDATION, ensure_dirs)

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 300, "font.size": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 10, "axes.titleweight": "bold",
})
BLUE, ORANGE, GREEN, GREY = "#2b6cb0", "#c05621", "#2f855a", "#8a8f98"


def save(fig: plt.Figure, name: str) -> None:
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)
    print(f"  figures/{name}.png / .pdf")


def fig_dataset_overview() -> None:
    """What each dataset contributes, with its real sample counts."""
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    quality = pd.read_csv(PROCESSED / "gdpa4_product_quality.csv")
    meta = pd.read_csv(METADATA / "GSE217637_sample_metadata.csv")
    feats = pd.read_csv(PROCESSED / "cho_gene_features.csv")

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
    t = screen[~screen["is_control_row"]]
    axes[0].hist(t["titer_molecule1"].dropna(), bins=28, alpha=.75,
                 color=BLUE, label="molecule 1")
    axes[0].hist(t["titer_molecule2"].dropna(), bins=28, alpha=.6,
                 color=ORANGE, label="molecule 2")
    axes[0].axvline(100, color="k", ls="--", lw=1, label="control (100%)")
    axes[0].axvline(50, color=GREY, ls=":", lw=1.2, label="collapse threshold")
    axes[0].set_xlabel("normalised titre (% of control)")
    axes[0].set_ylabel("knocked-out genes")
    axes[0].set_title(f"A  CRISPR screen labels (n={len(t)} genes)")
    axes[0].legend(fontsize=6.5, frameon=False)

    counts = meta.groupby(["cell_line", "day"]).size().unstack(fill_value=0)
    counts.plot(kind="bar", stacked=True, ax=axes[1],
                colormap="viridis", width=.7, legend=False)
    axes[1].set_xlabel("")
    axes[1].set_ylabel("RNA-seq samples")
    axes[1].set_title(f"B  CHO fed-batch panel (n={len(meta)} samples)")
    axes[1].tick_params(axis="x", rotation=18)
    axes[1].legend(title="day", fontsize=6.5, title_fontsize=6.5,
                   frameon=False, ncol=2)

    is_bis = quality["antibody_name"].str.contains("__x__", regex=False)
    axes[2].hist(quality.loc[is_bis, "thermostability_tm1"].dropna(), bins=24,
                 alpha=.75, color=BLUE, label=f"bispecific (n={is_bis.sum()})")
    axes[2].hist(quality.loc[~is_bis, "thermostability_tm1"].dropna(), bins=24,
                 alpha=.6, color=ORANGE,
                 label=f"monospecific (n={(~is_bis).sum()})")
    axes[2].set_xlabel("thermostability Tm1 (deg C)")
    axes[2].set_ylabel("antibodies")
    axes[2].set_title("C  GDPa4 product quality")
    axes[2].legend(fontsize=6.5, frameon=False)

    fig.suptitle(f"Datasets used; cell-state features computed for "
                 f"{len(feats):,} Chinese hamster genes", y=1.04, fontsize=9)
    fig.tight_layout()
    save(fig, "fig01_dataset_overview")


def fig_model_performance() -> None:
    """Model comparison and the out-of-fold fit, reported as measured."""
    reg = pd.read_csv(MODELS / "model_selection_regression.csv")
    cls = pd.read_csv(MODELS / "model_selection_classification.csv")
    oof = pd.read_csv(PREDICTIONS / "out_of_fold_predictions.csv")

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
    axes[0].barh(reg["model"], reg["spearman"],
                 color=[GREY if m.startswith("baseline") else BLUE
                        for m in reg["model"]])
    axes[0].axvline(0, color="k", lw=.8)
    axes[0].set_xlabel("out-of-fold Spearman rho")
    axes[0].set_title("A  Titre regressors")

    axes[1].barh(cls["model"], cls["average_precision"],
                 color=[GREY if m.startswith("baseline") else GREEN
                        for m in cls["model"]])
    axes[1].set_xlabel("average precision")
    axes[1].set_title("B  Production-collapse classifiers")

    sub = oof.dropna(subset=["oof_pred_titer"])
    axes[2].scatter(sub["oof_pred_titer"], sub["normalised_titer"], s=9,
                    alpha=.55, color=BLUE, edgecolor="none")
    lims = [sub["oof_pred_titer"].min() - 2, sub["oof_pred_titer"].max() + 2]
    axes[2].plot(lims, lims, ls="--", lw=.9, color="k")
    best = reg.loc[reg["model"] != "baseline_mean"].nlargest(1, "spearman").iloc[0]
    axes[2].set_xlabel("predicted titre (held-out genes)")
    axes[2].set_ylabel("observed titre (%)")
    axes[2].set_title(f"C  rho={best['spearman']:+.2f}, "
                      f"R2={best['r2']:+.2f}")
    # This figure documents the OBSERVATIONAL model, which this evidence
    # retired. The model the search uses is the perturbation-aware one of
    # figure 9; saying so on the figure keeps the two from being confused.
    fig.suptitle("SUPERSEDED observational model (cell-state features only): "
                 "weak in rank, no absolute accuracy (R2 near zero).\n"
                 "The deployed perturbation-aware model is in figure 9.",
                 y=1.07, fontsize=9)
    fig.tight_layout()
    save(fig, "fig02_model_performance")


def fig_cell_state_landscape() -> None:
    """The growth-to-production axis that the project is built around."""
    f = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    # The screen table carries one unmapped control row, so drop rows without
    # a symbol before indexing by it.
    scr = (screen[screen["symbol"].notna()]
           .drop_duplicates("symbol").set_index("symbol")["titer_molecule2"])

    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4))
    axes[0].scatter(f["corr_proliferation"], f["corr_secretory_upr"], s=3,
                    alpha=.16, color=GREY, edgecolor="none")
    hit = f[f["symbol"].isin(scr.dropna().index)].copy()
    hit["titer"] = hit["symbol"].map(scr)
    sc = axes[0].scatter(hit["corr_proliferation"], hit["corr_secretory_upr"],
                         c=hit["titer"], s=26, cmap="coolwarm",
                         vmin=0, vmax=200, edgecolor="k", linewidth=.3)
    for g in ("Myc", "Xbp1", "Hspa5", "Ern1", "Atf4"):
        r = f[f["symbol"] == g]
        if len(r):
            axes[0].annotate(g, (r["corr_proliferation"].iloc[0],
                                 r["corr_secretory_upr"].iloc[0]),
                             fontsize=7, fontweight="bold")
    plt.colorbar(sc, ax=axes[0], label="measured titre after KO (%)")
    axes[0].set_xlabel("correlation with proliferation module")
    axes[0].set_ylabel("correlation with secretory/UPR module")
    axes[0].set_title("A  CHO cell-state landscape")

    axes[1].scatter(f["lfc_late_vs_early"], f["lfc_producer_vs_host"], s=3,
                    alpha=.16, color=GREY, edgecolor="none")
    axes[1].axhline(0, color="k", lw=.6)
    axes[1].axvline(0, color="k", lw=.6)
    for g in ("Myc", "Xbp1", "Hspa5", "Ern1", "Atf4", "Ddit3"):
        r = f[f["symbol"] == g]
        if len(r):
            axes[1].scatter(r["lfc_late_vs_early"], r["lfc_producer_vs_host"],
                            s=34, color=ORANGE, edgecolor="k", linewidth=.4,
                            zorder=3)
            axes[1].annotate(g, (r["lfc_late_vs_early"].iloc[0],
                                 r["lfc_producer_vs_host"].iloc[0]),
                             fontsize=7, fontweight="bold")
    axes[1].set_xlabel("log2FC late vs early fed-batch (production shift)")
    axes[1].set_ylabel("log2FC producer vs host")
    axes[1].set_title("B  Growth-phase to production-phase axis")
    fig.tight_layout()
    save(fig, "fig03_cell_state_landscape")


def fig_product_objective() -> None:
    """Which bispecific attributes actually degrade, from GDPa4."""
    pen = pd.read_csv(VALIDATION / "gdpa4_format_penalties.csv").dropna(
        subset=["bispecific_penalty_sd"]).sort_values("bispecific_penalty_sd")
    fig, ax = plt.subplots(figsize=(7, 3.4))
    colors = [ORANGE if v > 0 else BLUE for v in pen["bispecific_penalty_sd"]]
    ax.barh(pen["attribute"], pen["bispecific_penalty_sd"], color=colors)
    ax.axvline(0, color="k", lw=.9)
    ax.set_xlabel("worse in bispecifics  (pooled SD)  ->")
    ax.set_title("Bispecific format penalty measured in GDPa4\n"
                 "thermostability degrades; monomer purity does not")
    fig.tight_layout()
    save(fig, "fig04_product_objective")


def fig_search_and_tradeoff() -> None:
    """The search space and the multi-objective trade-off."""
    p = pd.read_csv(CANDIDATES / "all_candidate_programs.csv")
    top = pd.read_csv(CANDIDATES / "top20_candidates.csv")
    sample = p.sample(min(40000, len(p)), random_state=0)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4))
    for stratum, color in (("repress_repress", BLUE), ("mixed", GREEN),
                           ("activate_activate", GREY)):
        s = sample[sample["stratum"] == stratum]
        axes[0].scatter(s["objective_host_effect"], s["objective_product_support"],
                        s=3, alpha=.18, color=color, edgecolor="none",
                        label=stratum)
    front = p[p["pareto_optimal"] == 1]
    axes[0].scatter(front["objective_host_effect"],
                    front["objective_product_support"],
                    s=14, color=ORANGE, edgecolor="k", linewidth=.3,
                    label="Pareto optimal", zorder=3)
    axes[0].set_xlabel("host effect objective (percentile)")
    axes[0].set_ylabel("product support objective (percentile)")
    axes[0].set_title(f"A  Trade-off across {len(p):,} programmes")
    axes[0].legend(fontsize=6.5, frameon=False, loc="lower left")

    lab = [f"{r.gene_A}{'^' if r.direction_A == 'up' else 'v'} + "
           f"{r.gene_B}{'^' if r.direction_B == 'up' else 'v'}"
           for r in top.itertuples()][::-1]
    y = np.arange(len(lab))
    axes[1].barh(y, top["composite_score"][::-1], color=BLUE, height=.72)
    axes[1].errorbar(top["composite_score"][::-1], y, fmt="none",
                     xerr=top["effect_uncertainty_sd"][::-1] / 100,
                     ecolor="k", elinewidth=.7, capsize=2)
    axes[1].set_yticks(y)
    axes[1].set_yticklabels(lab, fontsize=6.6)
    axes[1].set_xlabel("composite score")
    axes[1].set_xlim(top["composite_score"].min() - .03,
                     top["composite_score"].max() + .01)
    axes[1].set_title("B  Top 20 candidate programmes\n(^ activation, v repression)")
    fig.tight_layout()
    save(fig, "fig05_search_and_tradeoff")


def fig_validation() -> None:
    """Baselines and the retrospective leave-one-gene-out result."""
    base = pd.read_csv(VALIDATION / "baseline_comparison.csv")
    retro = json.loads((VALIDATION / "retrospective_leave_gene_out.json").read_text())
    cm = pd.read_csv(VALIDATION / "cross_molecule_validation.csv")

    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.4))
    x = np.arange(len(base))
    axes[0].bar(x - .2, base["mean_composite"], width=.4, color=BLUE,
                label="composite")
    axes[0].bar(x + .2, base["frac_pareto_optimal"], width=.4, color=ORANGE,
                label="fraction Pareto optimal")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(base["strategy"], rotation=20, ha="right", fontsize=6.6)
    axes[0].legend(fontsize=6.5, frameon=False)
    axes[0].set_title("A  Baseline comparison")

    axes[1].bar([f"M{int(r.train_molecule)}->M{int(r.test_molecule)}"
                 for r in cm.itertuples()], cm["spearman"], color=GREEN)
    axes[1].axhline(0, color="k", lw=.8)
    axes[1].set_ylabel("Spearman rho")
    axes[1].set_title("B  Cross-molecule transfer\n(neither is significant)")

    if "Myc" in retro:
        mols = list(retro["Myc"])
        obs = [retro["Myc"][m]["observed_rank"] for m in mols]
        pred = [retro["Myc"][m]["predicted_rank_when_held_out"] for m in mols]
        n = retro["Myc"][mols[0]]["n_genes"]
        xx = np.arange(len(mols))
        axes[2].bar(xx - .2, obs, width=.4, color=ORANGE, label="observed rank")
        axes[2].bar(xx + .2, pred, width=.4, color=GREY,
                    label="model rank when held out")
        axes[2].set_xticks(xx)
        axes[2].set_xticklabels(mols)
        axes[2].set_ylabel(f"rank of Myc (of {n})")
        axes[2].invert_yaxis()
        axes[2].legend(fontsize=6.5, frameon=False)
        axes[2].set_title("C  Retrospective test: Myc\nthe model does not recover it")
    fig.tight_layout()
    save(fig, "fig06_validation")


def fig_observational_vs_causal() -> None:
    """Why observational association cannot stand in for a perturbation."""
    from scipy.stats import spearmanr
    f = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    s = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    d = s[~s["is_control_row"] & s["symbol"].notna()].merge(f, on="symbol")
    d = d.dropna(subset=["lfc_high_vs_low_mean", "titer_molecule2"])

    fig, ax = plt.subplots(figsize=(5.4, 4.2))
    ax.scatter(d["lfc_high_vs_low_mean"], d["titer_molecule2"], s=16,
               alpha=.6, color=BLUE, edgecolor="none")
    myc = d[d["symbol"] == "Myc"]
    ax.scatter(myc["lfc_high_vs_low_mean"], myc["titer_molecule2"], s=70,
               color=ORANGE, edgecolor="k", zorder=3)
    ax.annotate("Myc: high in high-producing clones,\n"
                "yet its knockout raises titre",
                (myc["lfc_high_vs_low_mean"].iloc[0],
                 myc["titer_molecule2"].iloc[0]),
                textcoords="offset points", xytext=(-140, -22), fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=.8))
    ax.axhline(100, color="k", ls="--", lw=.9)
    ax.axvline(0, color=GREY, ls=":", lw=.9)
    rho, p = spearmanr(d["lfc_high_vs_low_mean"], d["titer_molecule2"])
    ax.set_xlabel("log2FC high- vs low-producing clones (observational)")
    ax.set_ylabel("measured titre after knockout (%)")
    ax.set_title(f"Observational association does not predict\n"
                 f"the perturbation effect (rho={rho:+.3f}, p={p:.2f})")
    fig.tight_layout()
    save(fig, "fig07_observational_vs_causal")


def main() -> None:
    ensure_dirs()
    print("Generating figures:")
    fig_dataset_overview()
    fig_model_performance()
    fig_cell_state_landscape()
    fig_product_objective()
    fig_search_and_tradeoff()
    fig_validation()
    fig_observational_vs_causal()
    print("Done.")


if __name__ == "__main__":
    main()
