"""Bispecific product-quality objective derived from the GDPa4 release.

GDPa4 measures 160 bispecific antibodies and 71 monospecific IgG1s. It carries
no CHO genetic perturbation, so it cannot be joined to the knockout screen at
sample level and is never used as paired training data. What it can do, and
what it is used for here, is answer an empirical question about the product:

    which manufacturing attributes actually degrade when a molecule is built
    as a bispecific rather than a monospecific?

The answer sets how much weight the host-cell objectives carry. If yield is
what collapses, host programmes that raise titre matter most; if assembly and
aggregation are what degrade, host folding and secretory capacity matter more.
The weights below are therefore computed from measured effect sizes rather
than chosen by hand.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# Attributes grouped by the host-cell capability they are limited by, with the
# sign that means "better product" for each.
#   yield      -> how much correctly assembled material the host makes
#   assembly   -> correct pairing and monomeric, non-aggregated product
#   stability  -> folded stability of the assembled molecule
#
# production_amount_mg is deliberately NOT compared between the two formats.
# Every monospecific in the release was produced at a 10 mL expression scale
# while the bispecific scale is not recorded per antibody, so the ~4x higher
# bispecific mass reflects expression volume, not host productivity. Treating
# it as a yield comparison would assert a relationship the data do not
# support. It is still used *within* the bispecific cohort, where the
# molecules are mutually comparable.
ATTRIBUTES = {
    "production_purity_sechplc_pct": ("assembly", +1),
    "sehplc_pct_mono":               ("assembly", +1),
    "purity_pct":                    ("assembly", +1),
    "acsins_delta_Lmax":             ("assembly", -1),   # self-association
    "hihplc_normretentiontime":      ("assembly", -1),   # hydrophobicity
    "thermostability_tm1":           ("stability", +1),
    "thermostability_tonset":        ("stability", +1),
}

AXES = ("assembly", "stability")

# Attributes measured only on the bispecific cohort, used for within-cohort
# analysis rather than format comparison.
WITHIN_BISPECIFIC_ONLY = ("production_amount_mg",)


def split_formats(quality: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Separate bispecifics from their monospecific parents.

    GDPa4 names bispecifics as `parentA__x__parentB`, so the separator is an
    unambiguous format label supplied by the depositors.
    """
    is_bis = quality["antibody_name"].str.contains("__x__", regex=False)
    return quality[is_bis].copy(), quality[~is_bis].copy()


def _standardised_gap(bis: pd.Series, mono: pd.Series, sign: int) -> float:
    """Effect size for how much an attribute worsens in the bispecific format.

    Reported as a pooled-SD standardised difference, oriented so that a
    positive value always means "worse in bispecifics".
    """
    b, m = bis.dropna(), mono.dropna()
    if len(b) < 5 or len(m) < 5:
        return float("nan")
    pooled = np.sqrt((b.var(ddof=1) + m.var(ddof=1)) / 2.0)
    if not np.isfinite(pooled) or pooled == 0:
        return float("nan")
    return float(-sign * (b.mean() - m.mean()) / pooled)


def format_penalty_table(quality: pd.DataFrame) -> pd.DataFrame:
    """Per-attribute comparison of the bispecific and monospecific cohorts."""
    bis, mono = split_formats(quality)
    rows = []
    for col, (axis, sign) in ATTRIBUTES.items():
        if col not in quality.columns:
            continue
        rows.append({
            "attribute": col,
            "host_axis": axis,
            "better_direction": "higher" if sign > 0 else "lower",
            "n_bispecific": int(bis[col].notna().sum()),
            "n_monospecific": int(mono[col].notna().sum()),
            "mean_bispecific": float(bis[col].mean()),
            "mean_monospecific": float(mono[col].mean()),
            "bispecific_penalty_sd": _standardised_gap(bis[col], mono[col], sign),
        })
    return pd.DataFrame(rows)


def axis_weights(penalties: pd.DataFrame) -> dict[str, float]:
    """Convert measured bispecific penalties into host-objective weights.

    Only attributes that are genuinely worse in bispecifics contribute; an
    attribute that is unchanged or better carries no weight, because it is not
    the bottleneck this project is trying to relieve. Weights are normalised to
    sum to one so the composite score stays on a fixed scale.
    """
    pos = penalties.copy()
    pos["weight_raw"] = pos["bispecific_penalty_sd"].clip(lower=0).fillna(0.0)
    by_axis = pos.groupby("host_axis")["weight_raw"].mean()
    weights = {axis: float(by_axis.get(axis, 0.0)) for axis in AXES}
    total = sum(weights.values())
    if total <= 0:
        # No attribute degrades measurably: fall back to equal weighting and
        # say so, rather than inventing a preference between the axes.
        return {axis: 1.0 / len(AXES) for axis in AXES}
    return {axis: w / total for axis, w in weights.items()}


def folding_pressure(penalties: pd.DataFrame) -> float:
    """How strongly the bispecific format degrades folding-dependent quality.

    This single number is the product evidence that sets the trade-off weight
    in the ranking step: the larger it is, the more the ranking should favour
    host programmes that support folding and secretion over programmes that
    only raise titre. It is a measured effect size, in pooled standard
    deviations, averaged over the attributes that genuinely worsen.
    """
    worse = penalties["bispecific_penalty_sd"].clip(lower=0).dropna()
    return float(worse.mean()) if len(worse) else 0.0


def trade_off_weight(penalties: pd.DataFrame, cap: float = 1.0) -> float:
    """Map the measured folding pressure onto a weight in [0, 1].

    A pressure of one pooled standard deviation or more saturates the weight.
    The ranking step reports results across a sweep of this weight as well, so
    no conclusion rests on the exact value.
    """
    return float(min(folding_pressure(penalties), cap) / cap)


def yield_quality_coupling(quality: pd.DataFrame) -> pd.DataFrame:
    """Within bispecifics, how does measured yield relate to product quality?

    Used to check whether pushing the host for titre would be expected to
    trade off against assembly quality in this molecule class.
    """
    from scipy.stats import spearmanr

    bis, _ = split_formats(quality)
    rows = []
    for col, (axis, sign) in ATTRIBUTES.items():
        if col == "production_amount_mg" or col not in bis.columns:
            continue
        sub = bis[["production_amount_mg", col]].dropna()
        if len(sub) < 10:
            continue
        rho, p = spearmanr(sub["production_amount_mg"], sub[col])
        rows.append({"attribute": col, "host_axis": axis,
                     "n": int(len(sub)), "spearman_vs_yield": float(rho),
                     "p_value": float(p),
                     "interpretation_sign": "higher is better" if sign > 0
                                            else "lower is better"})
    return pd.DataFrame(rows)
