"""Build the analysis tables: CHO cell-state features, screen labels, product data.

Three independent data layers are produced, and they are deliberately kept
separate because they come from different experiments and cannot be joined at
sample level:

  1. CHO cell-state features (observed transcriptomes, GSE217637 + GSE326386)
     -> one row per Chinese hamster gene.
  2. Supervised labels (Bauer et al. 2022 arrayed CRISPR knockout screen)
     -> normalised titre per knocked-out gene, per antibody molecule.
  3. Product-quality measurements (GDPa4 bispecific release)
     -> one row per antibody. These antibodies were never produced in the CHO
        clones of layer 1 or 2, so this layer is only used later to define the
        product objective, never as paired training data.

Run:  python scripts/02_preprocess_data.py
"""
from __future__ import annotations

import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import PROCESSED, RAW, METADATA, ensure_dirs  # noqa: E402
from src.gene_mapping import map_label  # noqa: E402
from src.genesets import PROLIFERATION, SECRETORY_UPR  # noqa: E402

PSEUDOCOUNT = 1.0
MIN_CPM = 1.0          # expression floor for a gene to be called "expressed"
MIN_SAMPLES_EXPRESSED = 3


# ---------------------------------------------------------------------------
# Gene annotation
# ---------------------------------------------------------------------------

def load_annotation() -> tuple[pd.DataFrame, dict[str, str]]:
    """Chinese hamster gene annotation plus a lookup from any alias to symbol."""
    ann = pd.read_csv(RAW / "ncbi" / "cricetulus_griseus_gene_info.tsv", sep="\t")
    ann["gene_id"] = ann["gene_id"].astype(str)

    index: dict[str, str] = {}
    # Official symbols take precedence over synonyms, so insert them last.
    for sym, syns in zip(ann["symbol"], ann["synonyms"].fillna("-")):
        if syns and syns != "-":
            for s in str(syns).split("|"):
                index.setdefault(s.strip().lower(), sym)
    for sym in ann["symbol"]:
        index[str(sym).strip().lower()] = sym
    return ann, index


# ---------------------------------------------------------------------------
# Layer 1a: fed-batch time course (GSE217637)
# ---------------------------------------------------------------------------

SAMPLE_RE = re.compile(r"GSM\d+_(?P<line>[A-Z0-9]+)_D(?P<day>\d+)_(?P<rep>\d+)")

# Cell-line codes used by the depositors of GSE217637.
LINE_META = {
    "ZN": ("CHOZN GS-/-", "non-producing host"),
    "I23": ("IgG1 producer", "producer"),
    "E33": ("EPO-Fc producer", "producer"),
}


def load_fedbatch_counts() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Assemble the 35 per-sample count files into one matrix."""
    frames, meta = {}, []
    for path in sorted((RAW / "GSE217637").glob("*.txt.gz")):
        m = SAMPLE_RE.match(path.name)
        if not m:
            continue
        name = f"{m['line']}_D{m['day']}_{m['rep']}"
        with gzip.open(path, "rt") as fh:
            df = pd.read_csv(fh, sep="\t")
        df.columns = ["gene_id", name]
        frames[name] = df.set_index("gene_id")[name]
        meta.append({"sample": name, "cell_line_code": m["line"],
                     "cell_line": LINE_META[m["line"]][0],
                     "role": LINE_META[m["line"]][1],
                     "day": int(m["day"]), "replicate": int(m["rep"])})
    counts = pd.DataFrame(frames)
    counts.index = counts.index.astype(str)
    return counts, pd.DataFrame(meta)


def to_log_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    """Counts per million on a log2 scale.

    CPM removes differences in sequencing depth between samples; the log makes
    fold-changes additive, which is what the downstream features measure.
    """
    cpm = counts / counts.sum(axis=0) * 1e6
    return np.log2(cpm + PSEUDOCOUNT)


def fedbatch_features(log_cpm: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Cell-state features from the host/producer fed-batch time course.

    Two contrasts matter for this project:
      * producer vs non-producing host: which genes track the burden of making
        a recombinant protein at all;
      * late vs early fed-batch: the growth-phase to production-phase
        transition that the Week 2 construct is designed to impose.
    """
    meta = meta.set_index("sample").loc[log_cpm.columns]
    producer = meta["role"].eq("producer").to_numpy()
    late = meta["day"].ge(3).to_numpy()          # D3/D5 vs D0/D1

    X = log_cpm.to_numpy()
    feat = pd.DataFrame(index=log_cpm.index)
    feat["expr_mean_logcpm"] = X.mean(axis=1)
    feat["expr_sd_logcpm"] = X.std(axis=1)
    feat["lfc_producer_vs_host"] = X[:, producer].mean(1) - X[:, ~producer].mean(1)
    feat["lfc_late_vs_early"] = X[:, late].mean(1) - X[:, ~late].mean(1)
    feat["n_samples_expressed"] = (X > np.log2(MIN_CPM + PSEUDOCOUNT)).sum(axis=1)
    return feat


def module_correlations(log_cpm: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    """Correlate every gene with the secretory/UPR and proliferation modules.

    The module score is the mean log-CPM of its marker genes across samples;
    each gene's Pearson correlation to that score says whether it moves with
    the secretory programme or with the growth programme. This is observational
    association in a transcriptome, not evidence of a causal effect.
    """
    id_to_sym = dict(zip(ann["gene_id"], ann["symbol"]))
    sym_to_id = {}
    for gid, sym in id_to_sym.items():
        sym_to_id.setdefault(str(sym).lower(), gid)

    out = pd.DataFrame(index=log_cpm.index)
    X = log_cpm.to_numpy()
    Xc = X - X.mean(axis=1, keepdims=True)
    Xn = np.sqrt((Xc ** 2).sum(axis=1))
    Xn[Xn == 0] = np.nan

    for name, panel in (("secretory_upr", SECRETORY_UPR),
                        ("proliferation", PROLIFERATION)):
        ids = [sym_to_id[s.lower()] for s in panel if s.lower() in sym_to_id]
        ids = [i for i in ids if i in log_cpm.index]
        score = log_cpm.loc[ids].mean(axis=0).to_numpy()
        sc = score - score.mean()
        out[f"corr_{name}"] = (Xc @ sc) / (Xn * np.sqrt((sc ** 2).sum()))
        out.attrs[name] = ids
    return out


# ---------------------------------------------------------------------------
# Layer 1b: high- vs low-producing clones (GSE326386)
# ---------------------------------------------------------------------------

def producer_contrast_features(ann: pd.DataFrame) -> pd.DataFrame:
    """Expression difference between high- and low-producing CHO clones.

    GSE326386 profiled clones of three different antibody molecules, each with
    high- and low-producing isolates. A gene that is consistently higher in the
    high producers of several independent molecules is associated with the
    productive state in a product-independent way.
    """
    sym_index = {str(s).lower(): s for s in ann["symbol"]}
    per_molecule = {}
    for mol in (1, 2, 3):
        path = RAW / "GSE326386" / f"GSE326386_Molecule{mol}_raw_counts.txt.gz"
        df = pd.read_csv(path, sep="\t")
        df["symbol"] = (df["gene_id"].astype(str)
                        .str.replace("^gene-", "", regex=True))
        df = df.drop(columns=["gene_id"]).groupby("symbol").sum()

        cols = list(df.columns)
        # Clone identity is encoded in the column name, e.g. Molecule1-H1_count.
        high = [c for c in cols if re.search(r"-H", c)]
        low = [c for c in cols if re.search(r"-L", c)]
        if not high or not low:
            raise ValueError(f"Could not identify clones for molecule {mol}: {cols}")

        lcpm = np.log2(df / df.sum(axis=0) * 1e6 + PSEUDOCOUNT)
        per_molecule[f"lfc_high_vs_low_m{mol}"] = (
            lcpm[high].mean(axis=1) - lcpm[low].mean(axis=1))

    out = pd.DataFrame(per_molecule)
    lfcs = out.to_numpy()
    out["lfc_high_vs_low_mean"] = lfcs.mean(axis=1)
    # Sign consistency: how many of the three molecules agree with the mean
    # direction. A gene supported by all three is far stronger evidence than
    # one driven by a single molecule.
    out["high_vs_low_sign_consistency"] = (
        np.sign(lfcs) == np.sign(lfcs.mean(axis=1, keepdims=True))).sum(axis=1)
    out.index = [sym_index.get(str(s).lower(), s) for s in out.index]
    out = out[~out.index.duplicated()]
    out.index.name = "symbol"
    return out


# ---------------------------------------------------------------------------
# Layer 2: supervised labels from the arrayed CRISPR screen
# ---------------------------------------------------------------------------

def load_screen(symbol_index: dict[str, str]) -> pd.DataFrame:
    """Bauer et al. 2022 Table S1: normalised titre per knocked-out gene."""
    df = pd.read_excel(RAW / "bauer2022" / "Table S1.xlsx", header=1)
    df.columns = ["screen_label", "titer_molecule1", "titer_molecule2",
                  "primer_f", "primer_r", "guide_1", "guide_2", "guide_3"]
    mapped = [map_label(x, symbol_index) for x in df["screen_label"]]
    df["symbol"] = [m[0] for m in mapped]
    df["mapping_method"] = [m[1] for m in mapped]
    df["is_control_row"] = df["screen_label"].str.strip().str.lower().eq("control")
    return df


# ---------------------------------------------------------------------------
# Layer 3: product-quality measurements (GDPa4)
# ---------------------------------------------------------------------------

def load_measured_product_quality() -> pd.DataFrame:
    """Bauer et al. Table S5: product quality of Myc knockout vs control.

    This is the only *measured* product-quality readout for any perturbation in
    the candidate pool. It pairs control and Myc-KO material for several
    molecules across glycoform, oxidation, deamidation and C-terminal
    attributes.

    Note on scope: these are chemical and glycan attributes of the product,
    measured on the same molecules in the same CHO clones. They do not measure
    bispecific chain pairing or aggregation, so they answer "does this
    knockout degrade product quality" only for the attributes listed.
    """
    df = pd.read_excel(RAW / "bauer2022" / "Table S5.xlsx")
    df = df.rename(columns={df.columns[0]: "attribute"})
    pairs = []
    for col in df.columns[1:]:
        if "Myc KO" not in str(col):
            continue
        molecule = str(col).split()[0]
        ctrl = next((c for c in df.columns
                     if str(c).startswith(molecule) and "Myc" not in str(c)), None)
        if ctrl is None:
            continue
        for attr, a, b in zip(df["attribute"], df[ctrl], df[col]):
            a = pd.to_numeric(a, errors="coerce")
            b = pd.to_numeric(b, errors="coerce")
            if pd.isna(a) or pd.isna(b):
                continue
            pairs.append({"gene": "Myc", "perturbation": "knockout",
                          "molecule": molecule, "attribute": attr,
                          "control": float(a), "myc_ko": float(b),
                          "absolute_difference": float(b - a),
                          # Relative change is undefined when the control is
                          # zero, so it is left empty rather than forced.
                          "relative_change": float((b - a) / a) if a else np.nan})
    out = pd.DataFrame(pairs)
    # Scale each shift by how much that attribute varies between the control
    # molecules. Relative change is unusable for attributes whose control
    # value is near zero (a 0.01% deamidation signal moving to 0.001% is a
    # 90% "change" but is assay noise), whereas the spread across controls is
    # a natural yardstick for whether a shift is material.
    sd = out.groupby("attribute")["control"].transform("std")
    out["shift_in_control_sd"] = np.where(
        sd > 0, out["absolute_difference"].abs() / sd, np.nan)
    return out


def load_gdpa4() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Tidy the GDPa4 release into one row per antibody.

    Replicate measurements are collapsed with the median, which is robust to
    the occasional extreme assay replicate. Rows the depositors flagged as
    "Unusable" are dropped. The Production and Intact MS rows carry no
    usability flag at all, so they are kept: filtering on == "Usable" would
    silently discard every yield and purity measurement in the release.
    """
    tall = pd.read_csv(RAW / "gdpa4" / "GDPa4_N3_N4_Summary_tall.csv")
    usable = tall[~tall["usability"].eq("Unusable")].copy()
    wide = (usable.pivot_table(index="antibody_name", columns="value_col",
                               values="value", aggfunc="median"))
    wide.index.name = "antibody_name"
    return tall, wide.reset_index()


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------

def main() -> None:
    ensure_dirs()
    ann, symbol_index = load_annotation()
    print(f"Annotation: {len(ann)} Chinese hamster genes")

    counts, meta = load_fedbatch_counts()
    print(f"GSE217637: {counts.shape[0]} genes x {counts.shape[1]} samples")
    keep = (counts > 0).sum(axis=1).ge(MIN_SAMPLES_EXPRESSED)
    counts = counts[keep]
    log_cpm = to_log_cpm(counts)
    fb = fedbatch_features(log_cpm, meta)
    mod = module_correlations(log_cpm, ann)
    print(f"  retained {len(fb)} expressed genes; "
          f"secretory panel {len(mod.attrs['secretory_upr'])} genes, "
          f"proliferation panel {len(mod.attrs['proliferation'])} genes")

    cho = fb.join(mod)
    cho.index.name = "gene_id"
    cho = cho.reset_index().merge(
        ann[["gene_id", "symbol", "description", "gene_type"]],
        on="gene_id", how="left")

    pc = producer_contrast_features(ann)
    print(f"GSE326386: {len(pc)} genes with high/low producer contrasts")
    cho = cho.merge(pc.reset_index(), on="symbol", how="left")
    cho = cho[cho["symbol"].notna()].drop_duplicates(subset="symbol")

    screen = load_screen(symbol_index)
    n_mapped = screen["symbol"].notna().sum()
    print(f"Screen: {len(screen)} table rows, "
          f"{(~screen['is_control_row']).sum()} target genes, "
          f"{n_mapped} mapped to CHO symbols")
    for method, n in screen["mapping_method"].value_counts().items():
        print(f"    {method}: {n}")
    unmatched = screen.loc[screen["symbol"].isna(), "screen_label"].tolist()
    if unmatched:
        print(f"    unmapped labels: {unmatched}")

    mpq = load_measured_product_quality()
    mpq.to_csv(PROCESSED / "measured_product_quality_myc_ko.csv", index=False)
    med = mpq["shift_in_control_sd"].median()
    print(f"Measured product quality (Bauer Table S5): {len(mpq)} paired "
          f"control/Myc-KO measurements across "
          f"{mpq['molecule'].nunique()} molecules and "
          f"{mpq['attribute'].nunique()} attributes; "
          f"median shift = {med:.2f} control-molecule SD")

    tall, gdpa4 = load_gdpa4()
    print(f"GDPa4: {tall['antibody_name'].nunique()} antibodies, "
          f"{len(tall)} measurement rows, {gdpa4.shape[1] - 1} variables")

    cho.to_csv(PROCESSED / "cho_gene_features.csv", index=False)
    screen.to_csv(PROCESSED / "crispr_screen_labels.csv", index=False)
    gdpa4.to_csv(PROCESSED / "gdpa4_product_quality.csv", index=False)
    meta.to_csv(METADATA / "GSE217637_sample_metadata.csv", index=False)
    print("\nWrote processed tables to data/processed/")


if __name__ == "__main__":
    main()
