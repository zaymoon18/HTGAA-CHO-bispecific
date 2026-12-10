"""Regenerate the dataset metadata and record what each dataset actually does.

Two things motivated this step. First, data/metadata/CHO_dataset_metadata.csv
had been written by hand and did not parse: an unquoted units field
("Assay-specific (nm, deg C, %, mg, mg/mL, EU/mg)") split one row into
nineteen columns against a fourteen-column header. A metadata file that cannot
be read is not metadata, so it is now generated with proper quoting.

Second, and more important, "used in the project" is too coarse a claim. After
the model was rebuilt the deployed estimator stopped reading most of the
observational feature set, so a dataset can be present, preprocessed, and
genuinely useful for one purpose while contributing nothing to the model. This
script records, per dataset, whether the evidence is observational or
perturbational and exactly which pipeline stages consume it.

Counts are read from the processed files rather than typed in, so the table
cannot drift away from the data.

Run:  python scripts/16_dataset_audit.py
"""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.paths import METADATA, PROCESSED, RAW, ensure_dirs  # noqa: E402


def observed_counts() -> dict[str, str]:
    """Read the real sizes off the processed data."""
    screen = pd.read_csv(PROCESSED / "crispr_screen_labels.csv")
    targets = screen[~screen["is_control_row"] & screen["symbol"].notna()]
    feats = pd.read_csv(PROCESSED / "cho_gene_features.csv")
    quality = pd.read_csv(PROCESSED / "gdpa4_product_quality.csv")
    mpq = pd.read_csv(PROCESSED / "measured_product_quality_myc_ko.csv")
    fb = pd.read_csv(METADATA / "GSE217637_sample_metadata.csv")
    n326 = 0
    for m in (1, 2, 3):
        p = RAW / "GSE326386" / f"GSE326386_Molecule{m}_raw_counts.txt.gz"
        if p.exists():
            with gzip.open(p, "rt") as fh:
                n326 += len(pd.read_csv(fh, sep="\t", nrows=1).columns) - 1
    return {
        "screen": f"{len(screen)} rows = 1 control + {len(screen) - 1} targets; "
                  f"{targets['symbol'].nunique()} mapped to hamster symbols",
        "s5": f"{len(mpq)} paired control/Myc-KO measurements across "
              f"{mpq['molecule'].nunique()} molecules",
        "gdpa4": f"{quality['antibody_name'].nunique()} antibodies",
        "fedbatch": f"{len(fb)} samples; {fb['cell_line'].nunique()} cell lines; "
                    f"days {sorted(fb['day'].unique())}",
        "producers": f"{n326} samples across 3 molecules",
        "features": f"{feats['symbol'].nunique()} genes with cell-state features",
        "gse30321": _gse30321_counts(),
    }


def _gse30321_counts() -> str:
    """Size of the production-culture series, read off the parsed files."""
    expr = METADATA.parent / "processed" / "gse30321_gene_expression.csv"
    meta = METADATA / "GSE30321_sample_metadata.csv"
    if not (expr.exists() and meta.exists()):
        return "not parsed; run scripts/18_production_state_model.py"
    e = pd.read_csv(expr, index_col=0, nrows=5)
    n_genes = sum(1 for _ in open(expr, encoding="utf-8")) - 1
    m = pd.read_csv(meta, index_col=0)
    labelled = {c: int(m[c].notna().sum()) for c in m.columns}
    return (f"{len(e.columns)} arrays x {n_genes} probe-collapsed genes; "
            f"labelled arrays per variable: "
            + ", ".join(f"{k} {v}" for k, v in labelled.items()))


def main() -> None:
    ensure_dirs()
    n = observed_counts()

    meta = [
        {
            "dataset": "Bauer et al. 2022 arrayed CRISPR knockout screen (Table S1)",
            "accession": "PMC9700384 / PMID 36452067",
            "cell_line_or_clone": "CHO cells expressing two difficult-to-express complex antibody formats (molecule 1, molecule 2)",
            "perturbation": "Cas9 knockout, one gene per arrayed population",
            "experimental_conditions": "4-day batch culture; titre normalised to the non-targeting control",
            "n_samples_or_genes": n["screen"],
            "measured_phenotype": "Normalised titre (productivity) per knockout, per molecule",
            "units": "% of control titre",
            "evidence_type": "PERTURBATIONAL (experimentally observed perturbation response)",
            "biological_state_represented": "Productivity / titre response to loss of each gene",
            "used_for": "Model labels; measured effect in the ranking; measured collapse status; positive-control validation",
            "used_by_deployed_model": "YES - supplies both the labels and the neighbour outcomes the k-NN transfers",
            "integration_level": "Gene level; the only causal layer in the project",
            "notes": "The abstract's >40% titre gain is a clonal ambr bioreactor result, a different context, and is never substituted for these screen values.",
        },
        {
            "dataset": "Bauer et al. 2022 product-quality panel (Table S5)",
            "accession": "PMC9700384 / PMID 36452067",
            "cell_line_or_clone": "CHO, control vs Myc knockout",
            "perturbation": "Myc knockout",
            "experimental_conditions": "Paired control and Myc-KO material, several molecules",
            "n_samples_or_genes": n["s5"],
            "measured_phenotype": "Glycan and product-quality attributes",
            "units": "Attribute-specific; rescaled to between-control-molecule standard deviations",
            "evidence_type": "PERTURBATIONAL (product quality under a real perturbation)",
            "biological_state_represented": "Whether a productivity-raising knockout degrades product quality",
            "used_for": "The measured product-support objective",
            "used_by_deployed_model": "NO - enters the ranking objective, not the model",
            "integration_level": "Gene level, but only for Myc",
            "notes": "The only gene in the project with measured product quality; every other gene falls back to the transcriptional proxy and the source is recorded per row.",
        },
        {
            "dataset": "GDPa4 bispecific developability release",
            "accession": "GDPa4 (Ginkgo Datapoints)",
            "cell_line_or_clone": "Not a CHO perturbation study; antibodies expressed transiently (CHO-S per the production workbook)",
            "perturbation": "None (no genetic perturbation)",
            "experimental_conditions": "PROPHET-Ab platform, 10 assays, knobs-into-holes CrossMab IgG1 scaffold",
            "n_samples_or_genes": n["gdpa4"],
            "measured_phenotype": "Self-association (AC-SINS), polyreactivity, BVP, hydrophobicity (HIC), charge (HAC), SEC %monomer, SMAC, intact-MS purity, thermostability Tm1/Tm2/Tonset",
            "units": "Assay-specific (nm, deg C, %, mg, mg/mL, EU/mg)",
            "evidence_type": "OBSERVATIONAL (product biophysics; no perturbation, no CHO genotype)",
            "biological_state_represented": "What makes a bispecific product desirable, and which axis the format strains",
            "used_for": "Sets the trade-off weight lambda between titre and folding/secretion support",
            "used_by_deployed_model": "NO - and it never selects genes",
            "integration_level": "OBJECTIVE LEVEL ONLY - a single scalar; no sample-level join to any CHO dataset is possible or attempted",
            "notes": "production_amount_mg excluded from the format comparison: monospecifics were all produced at 10 mL and the bispecific scale is unrecorded.",
        },
        {
            "dataset": "CHO fed-batch time course",
            "accession": "GSE217637",
            "cell_line_or_clone": "CHOZN GS-/- non-producing host, IgG1 producer, EPO-Fc producer",
            "perturbation": "None (cell lines compared as they are)",
            "experimental_conditions": "Fed-batch, days 0, 1, 3 and 5, triplicate",
            "n_samples_or_genes": n["fedbatch"],
            "measured_phenotype": "Transcriptome across the growth-to-production transition",
            "units": "log2 counts per million",
            "evidence_type": "OBSERVATIONAL (association only)",
            "biological_state_represented": "Growth phase vs production phase; secretory/UPR and proliferation module activity; producer vs non-producing host",
            "used_for": "Candidate-pool selection; up-direction (activation) effect estimates; AND the gene-gene similarity the k-NN model uses",
            "used_by_deployed_model": "YES - supplies the correlation metric that defines a gene's neighbours",
            "integration_level": "Gene level",
            "notes": "This is the dataset that makes prediction for never-perturbed genes possible: similarity here is what carries measured outcomes to untested genes.",
        },
        {
            "dataset": "High- vs low-producing CHO clones",
            "accession": "GSE326386",
            "cell_line_or_clone": "High (H) and low (L) producing clones for three independent antibody molecules",
            "perturbation": "None (clones compared as isolated)",
            "experimental_conditions": "Paired high/low producer clones per molecule",
            "n_samples_or_genes": n["producers"],
            "measured_phenotype": "Transcriptome of high vs low producers",
            "units": "log2 counts per million",
            "evidence_type": "OBSERVATIONAL (association with productivity, not causation)",
            "biological_state_represented": "Which genes separate productive from unproductive clones",
            "used_for": "Candidate-pool selection; up-direction (activation) effect estimates; figure 7 interpretation",
            "used_by_deployed_model": "NO - dropped when the parsimonious estimator was selected (DECISIONS 12b)",
            "integration_level": "Gene level",
            "notes": "Myc is the clearest warning from this dataset: high in high producers, yet knocking it out RAISES titre. Association and perturbation point opposite ways.",
        },
        {
            "dataset": "CHO production cultures with measured bioprocess variables",
            "accession": "GSE30321 (platform GPL13791)",
            "cell_line_or_clone": "121 CHO production cultures: monoclonal antibody, fusion protein and therapeutic factor producers, plus non-producing lines",
            "perturbation": "None (cultures compared as they were run)",
            "experimental_conditions": "Shake flask and benchtop bioreactor, 37 C growth and 31 C production holds, sampled on days 3-14",
            "n_samples_or_genes": n["gse30321"],
            "measured_phenotype": "Titre, specific productivity, growth rate, cell viability, specific ammonia and lactate production, cell and seeding density, temperature",
            "units": "Variable-specific (mg/L, pg/cell/day, 1/h, %, mmol/cell/day, 1e6 cells/mL, deg C)",
            "evidence_type": "OBSERVATIONAL (no gene is perturbed; association only)",
            "biological_state_represented": "Which transcriptomic states accompany which measured manufacturing outcomes, across many products and scales",
            "used_for": "Component C: the validated state -> manufacturing-phenotype model behind the manufacturing-state objective",
            "used_by_deployed_model": "NO for the perturbation model; YES for the fourth ranking objective, whose per-gene signature it supplies",
            "integration_level": "Gene level, as a signed per-gene coefficient per phenotype",
            "notes": "This is what made growth, viability and metabolism real objectives instead of descriptive or absent. GEO deposits no culture identifier, so validation holds out contiguous blocks of the deposited order rather than exact cultures; the random split is reported alongside as the optimistic bound.",
        },
        {
            "dataset": "Shin et al. 2025 genome-scale CHO CRISPR screen",
            "accession": "not integrated",
            "cell_line_or_clone": "CHO-K1 / CHO-S",
            "perturbation": "Genome-scale CRISPR knockout",
            "experimental_conditions": "n/a",
            "n_samples_or_genes": "0 used",
            "measured_phenotype": "n/a",
            "units": "n/a",
            "evidence_type": "EXCLUDED",
            "biological_state_represented": "n/a",
            "used_for": "NOTHING - documented exclusion",
            "used_by_deployed_model": "NO",
            "integration_level": "none",
            "notes": "The gRNA library design file the notebooks reference is not released, so raw FASTQ cannot be mapped to genes. Excluded rather than approximated.",
        },
    ]
    df = pd.DataFrame(meta)
    df.to_csv(METADATA / "CHO_dataset_metadata.csv", index=False)

    # Round-trip check: a metadata file that does not parse is not metadata.
    back = pd.read_csv(METADATA / "CHO_dataset_metadata.csv")
    assert back.shape == df.shape, (back.shape, df.shape)

    print(f"wrote CHO_dataset_metadata.csv: {back.shape[0]} datasets x "
          f"{back.shape[1]} fields, re-read cleanly")
    print("\nevidence type and model use:")
    for _, r in df.iterrows():
        print(f"  {r['dataset'][:46]:46s} {r['evidence_type'].split(' ')[0]:16s}"
              f" model={r['used_by_deployed_model'].split(' ')[0]}")
    n_pert = int(df["evidence_type"].str.startswith("PERTURBATIONAL").sum())
    n_obs = int(df["evidence_type"].str.startswith("OBSERVATIONAL").sum())
    print(f"\nperturbational datasets: {n_pert}   observational: {n_obs}   "
          f"excluded: {int(df['evidence_type'].eq('EXCLUDED').sum())}")


if __name__ == "__main__":
    main()
