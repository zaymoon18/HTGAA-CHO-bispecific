"""Biological circuit interpretation of the validated two-gene candidate programmes.

This script is an INTERPRETATION LAYER. It adds nothing to, and takes nothing
away from, the quantitative ranking. It does not fit a model, does not rescore
any programme, and does not reorder the eligible pool. Every composite score,
rank, objective and evidence tier reported here is copied unchanged from the
validated candidate files written by scripts 05, 09 and 21.

Three levels of evidence are kept in separate columns throughout, and the
column prefixes are the contract:

  measured_*   experimentally measured perturbation outcome (arrayed CRISPR
               knockout screen, normalised titre as % of non-targeting control)
  pred_*       model-predicted effect from the perturbation-aware estimator
  data_*       quantity computed from transcriptomic data in this project
               (co-expression with declared module sets; Component C
               state-signature subscores). Observational, not perturbational.
  bio_*        BIOLOGICAL INTERPRETATION. Established gene function from the
               literature, assigned by hand in the tables below. This is a
               hypothesis-generating annotation. It is NOT a measurement, NOT
               a model output, and NOT derived from any dataset in this project.

No pair is described as synergistic or epistatic anywhere in this layer. The
project contains no combinatorial perturbation measurement, so no interaction
has been tested. The relationship classes below describe what is known about
the two genes' cellular roles; they say nothing about what a double knockout
would do.

Outputs (all new files; nothing is overwritten):
  results/candidates/circuit_gene_annotation.csv
  results/candidates/circuit_pair_interpretation.csv
  results/candidates/circuit_presentation_programs.csv
  results/candidates/circuit_interpretation_summary.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CAND = ROOT / "results" / "candidates"
PRED = ROOT / "results" / "predictions"

# --------------------------------------------------------------------------
# Level 3: biological interpretation. Hand-assigned from established gene
# function. Not derived from any data in this project.
#
# module  - manufacturing-relevant cellular process the gene is placed in
# axis    - declared signalling/pathway axis, used for the same-pathway test.
#           "none" means the gene is not placed on a declared axis; it does
#           not mean the gene has no pathway, only that none is declared here.
# role    - one-line statement of the gene's established function
# conf    - confidence in the module/axis assignment for a CHO production
#           context: high / moderate / low / none
# --------------------------------------------------------------------------
MODULES = {
    "growth_proliferation": "Growth, biosynthetic drive and cell-cycle progression",
    "metabolism_energy": "Nutrient sensing, energy and intermediary metabolism",
    "viability_stress": "Survival signalling and stress tolerance",
    "er_secretory": "ER and secretory-pathway capacity",
    "proteostasis_degradation": "Chaperones, autophagy and degradative quality control",
    "trafficking_membrane": "Vesicular trafficking and membrane organisation",
    "transcription_chromatin": "Transcriptional and chromatin regulation",
    "signalling_hub": "Broad signalling hub spanning several processes",
    "cytoskeleton_adhesion": "Cytoskeleton, adhesion and junctional organisation",
    "dna_repair_replication": "DNA replication and repair",
    "unannotated": "No assignable biological role",
}

GENE_BIOLOGY = {
    "Akt1": ("growth_proliferation", "pi3k_akt_mtor_ampk",
             "Serine/threonine kinase of the PI3K-AKT axis; promotes mTORC1 activity, "
             "biosynthesis and survival", "high"),
    "Apex1": ("dna_repair_replication", "none",
              "APE1/Ref-1: base-excision-repair endonuclease and redox-dependent "
              "transcriptional co-activator", "high"),
    "Arnt": ("metabolism_energy", "hif_hypoxia",
             "HIF-1-beta/ARNT: obligate dimerisation partner of HIF-alpha; also the AhR partner",
             "high"),
    "Arrdc3": ("trafficking_membrane", "none",
               "Arrestin-domain adaptor recruiting ubiquitin ligases to membrane receptors; "
               "receptor trafficking and turnover", "moderate"),
    "Azin1": ("metabolism_energy", "polyamine",
              "Antizyme inhibitor 1; de-represses ornithine decarboxylase and raises "
              "polyamine synthesis", "high"),
    "Cacna1g": ("signalling_hub", "calcium",
                "T-type voltage-gated calcium channel subunit; relevance to suspension-adapted "
                "CHO culture is unclear", "low"),
    "Cavin4": ("trafficking_membrane", "caveolae",
               "Caveolae-associated protein (MURC); membrane-domain organisation, characterised "
               "mainly in muscle", "low"),
    "Cdk12": ("transcription_chromatin", "none",
              "Transcription-associated cyclin-dependent kinase; phosphorylates the RNA Pol II "
              "CTD and is required for expression of long genes including DNA-damage-response genes",
              "high"),
    "Cgnl1": ("cytoskeleton_adhesion", "none",
              "Cingulin-like 1 (JACOP); junctional adaptor linking tight junctions to the actin "
              "cytoskeleton", "moderate"),
    "Dab2": ("trafficking_membrane", "none",
             "Clathrin adaptor for endocytic cargo selection; modulates TGF-beta and Wnt signalling",
             "moderate"),
    "Dot1l": ("transcription_chromatin", "none",
              "H3K79 methyltransferase; transcriptional elongation and chromatin state", "high"),
    "Dram1": ("proteostasis_degradation", "autophagy_lysosome",
              "DNA-damage-regulated autophagy modulator; lysosomal membrane protein promoting "
              "autophagy", "high"),
    "Egln2": ("metabolism_energy", "hif_hypoxia",
              "PHD1 prolyl hydroxylase; oxygen-dependent hydroxylation of HIF-alpha targeting it "
              "for degradation (negative regulator of HIF)", "high"),
    "Fry": ("cytoskeleton_adhesion", "hippo",
            "FRY/furry: cytoskeletal scaffold reported to support NDR/LATS kinase activity",
            "moderate"),
    "Hif1an": ("metabolism_energy", "hif_hypoxia",
               "FIH-1 asparaginyl hydroxylase; blocks HIF-alpha transactivation (negative "
               "regulator of HIF)", "high"),
    "Hsp90aa1": ("proteostasis_degradation", "chaperone_hsp90",
                 "Cytosolic HSP90-alpha chaperone; folding and stability of client proteins",
                 "high"),
    "Hsp90b1": ("er_secretory", "chaperone_hsp90",
                "GRP94: ER-resident HSP90-family chaperone; folding of secretory-pathway clients "
                "including immunoglobulins", "high"),
    "Itga1": ("cytoskeleton_adhesion", "none",
              "Integrin alpha-1 subunit; collagen and laminin adhesion receptor", "high"),
    "Lamp2": ("proteostasis_degradation", "autophagy_lysosome",
              "Lysosome-associated membrane protein 2; lysosomal membrane integrity and "
              "chaperone-mediated autophagy receptor", "high"),
    "Mcm7": ("dna_repair_replication", "myc_e2f_proliferation",
             "Subunit of the MCM2-7 replicative helicase; replication licensing, E2F/MYC-responsive",
             "high"),
    "Mtdh": ("viability_stress", "nfkb_stress",
             "Metadherin/AEG-1; promotes NF-kB-dependent survival signalling and binds SND1 in "
             "translational control", "moderate"),
    "Mtrfr": ("metabolism_energy", "mitochondrial_translation",
              "C12orf65: mitochondrial translation release factor; synthesis of OXPHOS subunits",
              "high"),
    "Myc": ("growth_proliferation", "myc_e2f_proliferation",
            "MYC transcription factor; global driver of ribosome biogenesis, biosynthetic capacity "
            "and proliferation", "high"),
    "Nfkbia": ("viability_stress", "nfkb_stress",
               "IkB-alpha; sequesters NF-kB in the cytoplasm (negative regulator of NF-kB)", "high"),
    "Nnmt": ("metabolism_energy", "nad_methyl_donor",
             "Nicotinamide N-methyltransferase; consumes an NAD+ precursor and SAM, shifting "
             "methyl-donor and NAD+ balance", "high"),
    "P4ha2": ("er_secretory", "collagen_hydroxylation",
              "Prolyl 4-hydroxylase alpha-2; ER-lumenal, ascorbate- and oxygen-dependent "
              "hydroxylation of collagen substrates", "high"),
    "Pkmyt1": ("growth_proliferation", "cell_cycle_g2m",
               "MYT1 kinase; inhibitory phosphorylation of CDK1 gating the G2/M transition", "high"),
    "Ppp2cb": ("signalling_hub", "pi3k_akt_mtor_ampk",
               "PP2A catalytic subunit beta; broad phosphatase opposing growth-signalling kinases "
               "including AKT", "high"),
    "Rap1gap2": ("trafficking_membrane", "none",
                 "Rap1 GTPase-activating protein; characterised in platelet granule secretion and "
                 "adhesion", "moderate"),
    "Septin10": ("cytoskeleton_adhesion", "none",
                 "Septin GTPase; membrane compartmentalisation and cytokinesis", "moderate"),
    "Serpine1": ("er_secretory", "tgfb_smad",
                 "PAI-1; abundantly secreted serpin, a canonical TGF-beta target and senescence "
                 "marker", "high"),
    "Sin3a": ("transcription_chromatin", "myc_e2f_proliferation",
              "SIN3A scaffold of the HDAC co-repressor complex; broad transcriptional repression, "
              "interacts with MYC-family networks", "high"),
    "Smad4": ("signalling_hub", "tgfb_smad",
              "Common-mediator SMAD; obligate partner for TGF-beta/BMP transcriptional output",
              "high"),
    "Sqstm1": ("proteostasis_degradation", "autophagy_lysosome",
               "p62/SQSTM1; selective-autophagy cargo receptor and KEAP1-NRF2 stress-response node",
               "high"),
    "Stk11": ("metabolism_energy", "pi3k_akt_mtor_ampk",
              "LKB1; master upstream kinase activating AMPK under energy stress, thereby "
              "restraining mTORC1", "high"),
    "Stk3": ("signalling_hub", "hippo",
             "MST2 kinase of the Hippo pathway; acts upstream of LATS to restrain growth and "
             "promote apoptosis", "high"),
    "Tcf7l1": ("transcription_chromatin", "wnt",
               "TCF7L1/TCF3; predominantly repressive TCF in Wnt/beta-catenin transcription",
               "high"),
    "Ubxn6": ("proteostasis_degradation", "p97_vcp_erad",
              "UBXD1; UBX-domain cofactor of the p97/VCP ATPase that extracts substrates during "
              "ERAD and membrane quality control", "high"),
    "Uhrf2": ("transcription_chromatin", "none",
              "UHRF2; E3 ligase and epigenetic reader coupling chromatin state to ubiquitylation "
              "and cell-cycle control", "moderate"),
}

UNANNOTATED_PREFIX = "LOC"
UNANNOTATED_ROLE = (
    "Unannotated Cricetulus griseus locus with no assigned gene symbol. No biological role "
    "can be stated, and no pathway membership can be claimed."
)

# Declared known functional links between specific genes. Each carries the
# relationship class it implies and the mechanism it rests on. These are
# literature statements entered by hand, not fitted or inferred from data.
KNOWN_LINKS = {
    frozenset(("Akt1", "Stk11")): (
        "functionally_connected_different_nodes",
        "AKT drives mTORC1 activity while LKB1-AMPK restrains it: two opposing nodes of one "
        "nutrient- and energy-sensing growth axis", "high"),
    frozenset(("Akt1", "Ppp2cb")): (
        "functionally_connected_different_nodes",
        "PP2A dephosphorylates AKT; kinase and the phosphatase acting on it", "high"),
    frozenset(("Akt1", "Pkmyt1")): (
        "functionally_connected_different_nodes",
        "AKT has been reported to phosphorylate MYT1, linking growth signalling to the G2/M gate",
        "moderate"),
    frozenset(("Hif1an", "Egln2")): (
        "same_or_related_pathway_module",
        "Both are oxygen-dependent hydroxylases that negatively regulate HIF-alpha output, acting "
        "on different residues by different chemistry", "high"),
    frozenset(("Hif1an", "Arnt")): (
        "functionally_connected_different_nodes",
        "Negative regulator of HIF-alpha transactivation versus the obligate HIF-beta "
        "dimerisation partner", "high"),
    frozenset(("Egln2", "Arnt")): (
        "functionally_connected_different_nodes",
        "Hydroxylase that destabilises HIF-alpha versus the obligate HIF-beta dimerisation partner",
        "high"),
    frozenset(("Mtdh", "Nfkbia")): (
        "functionally_connected_different_nodes",
        "MTDH promotes NF-kB-dependent transcription while IkB-alpha inhibits it: opposite-sign "
        "regulators of one stress-survival node", "moderate"),
    frozenset(("Myc", "Mcm7")): (
        "functionally_connected_different_nodes",
        "MYC/E2F transcriptional input versus the replicative helicase effector it induces", "high"),
    frozenset(("Myc", "Sin3a")): (
        "functionally_connected_different_nodes",
        "MYC-family transcriptional activation versus SIN3A-HDAC co-repression at overlapping "
        "target promoters", "high"),
    frozenset(("Sqstm1", "Lamp2")): (
        "functionally_connected_different_nodes",
        "p62 selects autophagic cargo; LAMP2 maintains the lysosome that degrades it", "high"),
    frozenset(("Sqstm1", "Dram1")): (
        "functionally_connected_different_nodes",
        "Cargo receptor versus lysosomal autophagy modulator in one degradative route", "high"),
    frozenset(("Dram1", "Lamp2")): (
        "same_or_related_pathway_module",
        "Both are lysosomal membrane proteins acting in the autophagy-lysosome route", "high"),
    frozenset(("Stk3", "Fry")): (
        "functionally_connected_different_nodes",
        "MST2 and FRY both feed NDR/LATS kinase activation in the Hippo axis, from different "
        "directions", "moderate"),
    frozenset(("Smad4", "Serpine1")): (
        "functionally_connected_different_nodes",
        "SMAD4 is required for TGF-beta transcriptional output; SERPINE1/PAI-1 is a canonical "
        "TGF-beta target gene", "high"),
    frozenset(("Hsp90aa1", "Hsp90b1")): (
        "same_or_related_pathway_module",
        "Paralogous HSP90-family chaperones acting in different compartments, cytosol versus ER "
        "lumen", "high"),
    frozenset(("Hsp90b1", "Ubxn6")): (
        "functionally_connected_different_nodes",
        "ER folding by GRP94 versus p97/VCP-dependent extraction of terminally misfolded ER "
        "clients in ERAD", "high"),
    frozenset(("Myc", "Stk11")): (
        "functionally_connected_different_nodes",
        "MYC drives ribosome biogenesis and biosynthetic capacity while LKB1-AMPK restrains "
        "mTORC1-dependent biosynthesis under energy stress: opposite-sign inputs to one growth "
        "economy", "moderate"),
    frozenset(("Myc", "Tcf7l1")): (
        "functionally_connected_different_nodes",
        "MYC is a canonical Wnt/beta-catenin-TCF target gene; TCF7L1 is a predominantly "
        "repressive TCF acting upstream of it", "high"),
    frozenset(("Myc", "Smad4")): (
        "functionally_connected_different_nodes",
        "TGF-beta signalling through SMAD complexes represses MYC transcription: upstream "
        "repressive input versus the target transcription factor", "moderate"),
    frozenset(("Hsp90aa1", "Stk11")): (
        "functionally_connected_different_nodes",
        "LKB1 is an established HSP90 client whose stability depends on the cytosolic chaperone: "
        "chaperone and client", "high"),
    frozenset(("Akt1", "Hsp90aa1")): (
        "functionally_connected_different_nodes",
        "AKT1 is an established HSP90 client whose stability depends on the cytosolic chaperone: "
        "chaperone and client", "high"),
    frozenset(("Akt1", "Stk3")): (
        "functionally_connected_different_nodes",
        "AKT phosphorylates and inhibits MST1/2, coupling growth signalling to Hippo-pathway "
        "output", "moderate"),
    frozenset(("Akt1", "Itga1")): (
        "functionally_connected_different_nodes",
        "Integrin engagement activates PI3K-AKT: adhesion-receptor input versus the downstream "
        "kinase", "moderate"),
}

# Declared complementary module pairings for antibody manufacturing: one module
# raising biosynthetic or metabolic drive, the other raising the capacity to
# fold, secrete, clear or survive the resulting load. This is a design
# rationale, not a measured interaction.
COMPLEMENTARY_MODULE_PAIRS = {
    frozenset(("growth_proliferation", "er_secretory")):
        "biosynthetic drive paired with folding and secretory capacity",
    frozenset(("growth_proliferation", "proteostasis_degradation")):
        "biosynthetic drive paired with clearance of misfolded or mispaired product",
    frozenset(("growth_proliferation", "viability_stress")):
        "biosynthetic drive paired with stress tolerance during the production phase",
    frozenset(("metabolism_energy", "er_secretory")):
        "altered nutrient and energy handling paired with folding and secretory capacity",
    frozenset(("metabolism_energy", "proteostasis_degradation")):
        "altered nutrient and energy handling paired with degradative quality control",
    frozenset(("metabolism_energy", "viability_stress")):
        "altered nutrient and energy handling paired with stress tolerance",
    frozenset(("er_secretory", "proteostasis_degradation")):
        "folding and secretory capacity paired with clearance of what fails to fold",
    frozenset(("er_secretory", "viability_stress")):
        "folding and secretory capacity paired with stress tolerance under secretory load",
    frozenset(("proteostasis_degradation", "viability_stress")):
        "degradative quality control paired with stress tolerance",
}

SOURCE_FILES = {
    "shortlist_top20": "top20_candidates.csv",
    "by_evidence_combination": "candidate_programs_by_evidence_combination.csv",
    "fully_measured": "candidate_programs_fully_measured.csv",
    "myc_benchmark": "candidate_programs_myc_benchmark.csv",
}


def annotate_gene(symbol: str) -> dict:
    """Level-3 annotation for one gene. Unannotated loci get no role."""
    if symbol in GENE_BIOLOGY:
        module, axis, role, conf = GENE_BIOLOGY[symbol]
        return {
            "bio_module": module,
            "bio_module_meaning": MODULES[module],
            "bio_axis": axis,
            "bio_role": role,
            "bio_annotation_confidence": conf,
            "bio_annotation_basis": "established gene function (literature, hand-assigned)",
        }
    if symbol.startswith(UNANNOTATED_PREFIX):
        return {
            "bio_module": "unannotated",
            "bio_module_meaning": MODULES["unannotated"],
            "bio_axis": "none",
            "bio_role": UNANNOTATED_ROLE,
            "bio_annotation_confidence": "none",
            "bio_annotation_basis": "no annotation available",
        }
    return {
        "bio_module": "unannotated",
        "bio_module_meaning": MODULES["unannotated"],
        "bio_axis": "none",
        "bio_role": "Gene present in the candidate pool but not annotated in this layer.",
        "bio_annotation_confidence": "none",
        "bio_annotation_basis": "not annotated in this layer",
    }


def classify_pair(gene_a: str, gene_b: str) -> dict:
    """Assign one of the four relationship classes, with its basis.

    Rule order is fixed and declared:
      1. either gene unannotated                 -> no_clear_relationship
      2. a declared known functional link        -> that link's class
      3. same declared pathway axis              -> same_or_related_pathway_module
      4. same module, no declared axis in common -> same_or_related_pathway_module
      5. declared complementary module pairing   -> complementary_modules
      6. otherwise                               -> no_clear_relationship
    """
    ann_a, ann_b = annotate_gene(gene_a), annotate_gene(gene_b)
    mod_a, mod_b = ann_a["bio_module"], ann_b["bio_module"]
    ax_a, ax_b = ann_a["bio_axis"], ann_b["bio_axis"]

    if "unannotated" in (mod_a, mod_b):
        which = gene_a if mod_a == "unannotated" else gene_b
        return {
            "bio_relationship_class": "no_clear_relationship",
            "bio_relationship_basis": (
                f"{which} is an unannotated locus, so no relationship between the two genes "
                "can be stated"),
            "bio_relationship_rule": "rule 1: unannotated component",
            "bio_relationship_confidence": "none",
        }

    link = KNOWN_LINKS.get(frozenset((gene_a, gene_b)))
    if link is not None:
        cls, mech, conf = link
        return {
            "bio_relationship_class": cls,
            "bio_relationship_basis": mech,
            "bio_relationship_rule": "rule 2: declared known functional link",
            "bio_relationship_confidence": conf,
        }

    if ax_a != "none" and ax_a == ax_b:
        return {
            "bio_relationship_class": "same_or_related_pathway_module",
            "bio_relationship_basis": (
                f"both genes are placed on the declared {ax_a} axis, but no specific functional "
                "link between these two genes is declared here"),
            "bio_relationship_rule": "rule 3: shared declared pathway axis",
            "bio_relationship_confidence": "moderate",
        }

    if mod_a == mod_b:
        return {
            "bio_relationship_class": "same_or_related_pathway_module",
            "bio_relationship_basis": (
                f"both genes act in the same broad module ({MODULES[mod_a].lower()}), without a "
                "declared shared pathway axis or a specific functional link"),
            "bio_relationship_rule": "rule 4: shared module",
            "bio_relationship_confidence": "low",
        }

    comp = COMPLEMENTARY_MODULE_PAIRS.get(frozenset((mod_a, mod_b)))
    if comp is not None:
        return {
            "bio_relationship_class": "complementary_modules",
            "bio_relationship_basis": (
                f"declared complementary pairing for antibody manufacturing: {comp}. This is a "
                "design rationale; no combinatorial perturbation has been measured"),
            "bio_relationship_rule": "rule 5: declared complementary module pairing",
            "bio_relationship_confidence": "moderate",
        }

    return {
        "bio_relationship_class": "no_clear_relationship",
        "bio_relationship_basis": (
            f"both genes are annotated ({mod_a}, {mod_b}) but they share no declared axis, no "
            "module, and no declared complementary pairing"),
        "bio_relationship_rule": "rule 6: no declared relationship",
        "bio_relationship_confidence": "none",
    }


# --------------------------------------------------------------------------
# Level 1 and 2 quantities, copied unchanged from the validated outputs.
# --------------------------------------------------------------------------
RANK_COLS = [
    "stratum", "rank_within_stratum", "rank_in_eligible_pool", "in_shortlist_eligible_pool",
    "composite_score", "objective_host_effect", "objective_manufacturing_state",
    "objective_product_support", "objective_viability", "combined_collapse_risk",
    "effect_uncertainty_sd", "coexpression_abs", "additive_effect_rank",
    "redundancy_adjustment", "min_evidence_grade", "n_components_with_state_evidence",
    "n_components_with_measured_quality", "evidence_combination",
]
PAIR_EVIDENCE_COLS = [
    "tier_A", "status_A", "measured_titer_A_pct_of_control",
    "expected_titer_A_pct_of_control", "titer_effect_A",
    "tier_B", "status_B", "measured_titer_B_pct_of_control",
    "expected_titer_B_pct_of_control", "titer_effect_B",
]

DATA_GENE_COLS = {
    "secretory_support": "data_corr_secretory_upr",
    "proliferation_shift": "data_corr_proliferation",
    "manufacturing_productivity": "data_state_productivity",
    "manufacturing_growth": "data_state_growth",
    "manufacturing_viability": "data_state_viability",
    "manufacturing_metabolism": "data_state_metabolism",
}


def load_candidate_pool() -> pd.DataFrame:
    """Union of the four validated candidate report files, one row per programme."""
    frames = []
    for source, fname in SOURCE_FILES.items():
        df = pd.read_csv(CAND / fname)
        if source == "shortlist_top20":
            df = df.rename(columns={"rank": "rank_within_stratum"})
            df["rank_in_eligible_pool"] = np.nan
            df["in_shortlist_eligible_pool"] = True
            df["evidence_combination"] = np.nan
            for col in PAIR_EVIDENCE_COLS:
                if col not in df.columns:
                    df[col] = np.nan
            df["tier_A"] = df["evidence_tier_A"]
            df["tier_B"] = df["evidence_tier_B"]
        keep = ["gene_A", "direction_A", "gene_B", "direction_B"]
        keep += [c for c in RANK_COLS + PAIR_EVIDENCE_COLS if c in df.columns]
        sub = df[keep].copy()
        sub["source_file"] = fname
        frames.append(sub)
    pool = pd.concat(frames, ignore_index=True)
    # One row per distinct programme; keep the most informative source row
    # (the one with an evidence_combination label) when a programme appears twice.
    pool["_has_combo"] = pool["evidence_combination"].notna().astype(int)
    pool = (pool.sort_values("_has_combo", ascending=False)
                .drop_duplicates(subset=["gene_A", "direction_A", "gene_B", "direction_B"],
                                 keep="first")
                .drop(columns="_has_combo")
                .reset_index(drop=True))
    return pool


def gene_level_data() -> pd.DataFrame:
    """Per gene+direction data-derived quantities from the validated effects table."""
    eff = pd.read_csv(PRED / "gene_direction_effects.csv")
    cols = ["symbol", "direction", "evidence_tier", "effect_source",
            "measured_normalised_titer", "expected_normalised_titer", "titer_effect_vs_control",
            "manufacturing_state_estimable", "description"] + list(DATA_GENE_COLS)
    eff = eff[[c for c in cols if c in eff.columns]].copy()
    return eff.drop_duplicates(subset=["symbol", "direction"], keep="first")


def main() -> None:
    pool = load_candidate_pool()
    eff = gene_level_data()
    signed = pd.read_csv(CAND / "pair_scoring_relationship_terms.csv")

    # ---------------- gene-level table ----------------
    genes = sorted(set(pool["gene_A"]) | set(pool["gene_B"]))
    rows = []
    for g in genes:
        ann = annotate_gene(g)
        sub = eff[eff["symbol"] == g]
        row = {"gene": g}
        row.update(ann)
        row["bio_annotated"] = ann["bio_module"] != "unannotated"
        if not sub.empty:
            r = sub.iloc[0]
            row["evidence_tier"] = r.get("evidence_tier")
            row["description_in_pipeline"] = r.get("description")
            row["data_state_estimable"] = bool(r.get("manufacturing_state_estimable", False))
            for src, dst in DATA_GENE_COLS.items():
                row[dst] = r.get(src, np.nan)
            meas = sub.loc[sub["effect_source"] == "measured", "measured_normalised_titer"]
            row["measured_titre_pct_of_control_any_direction"] = (
                float(meas.iloc[0]) if len(meas) and pd.notna(meas.iloc[0]) else np.nan)
        rows.append(row)
    gene_tab = pd.DataFrame(rows)
    gene_tab.to_csv(CAND / "circuit_gene_annotation.csv", index=False)

    # ---------------- pair-level table ----------------
    cls = pool.apply(lambda r: classify_pair(r["gene_A"], r["gene_B"]), axis=1, result_type="expand")
    pairs = pd.concat([pool, cls], axis=1)

    for side in ("A", "B"):
        ann = gene_tab.add_suffix(f"_{side}").rename(columns={f"gene_{side}": f"gene_{side}"})
        cols = [f"gene_{side}", f"bio_module_{side}", f"bio_axis_{side}", f"bio_role_{side}",
                f"bio_annotation_confidence_{side}",
                f"data_corr_secretory_upr_{side}", f"data_corr_proliferation_{side}",
                f"data_state_productivity_{side}", f"data_state_growth_{side}",
                f"data_state_viability_{side}", f"data_state_metabolism_{side}"]
        pairs = pairs.merge(ann[[c for c in cols if c in ann.columns]],
                            on=f"gene_{side}", how="left")

    # data-derived signed co-expression and direction-aware coherence, where the
    # pair is present in the eligible relationship-terms table
    key = ["gene_A", "direction_A", "gene_B", "direction_B"]
    pairs = pairs.merge(
        signed[key + ["coexpression_signed", "direction_aware_coherence", "module_pair_class"]]
        .rename(columns={"coexpression_signed": "data_coexpression_signed",
                         "direction_aware_coherence": "data_direction_aware_coherence",
                         "module_pair_class": "data_module_pair_class"}),
        on=key, how="left")
    pairs = pairs.rename(columns={"coexpression_abs": "data_coexpression_abs"})

    pairs["bio_mixed_direction"] = pairs["direction_A"] != pairs["direction_B"]
    pairs["interpretation_level"] = "level 3: biological interpretation (not measured, not modelled)"
    pairs.to_csv(CAND / "circuit_pair_interpretation.csv", index=False)

    # ---------------- presentation selection ----------------
    # Selection is filtering and sorting for presentation only. No composite
    # score, rank or objective is recomputed or altered anywhere below.
    sel = []

    fm = pairs[pairs["source_file"] == "candidate_programs_fully_measured.csv"]
    if fm.empty:
        fm = pairs[(pairs["tier_A"] == "measured") & (pairs["tier_B"] == "measured")]
    fm = fm.copy()
    fm["_obs"] = (pd.to_numeric(fm["measured_titer_A_pct_of_control"], errors="coerce")
                  + pd.to_numeric(fm["measured_titer_B_pct_of_control"], errors="coerce"))
    for _, r in fm.sort_values("_obs", ascending=False).head(6).iterrows():
        sel.append(("strongest_fully_measured", r))

    # Script 21 labels combinations with the short tier codes MEAS / PRED / OBS.
    mp = pairs[pairs["evidence_combination"].isin(["MEAS+PRED", "PRED+MEAS"])]
    for _, r in mp.sort_values("composite_score", ascending=False).head(5).iterrows():
        sel.append(("strongest_measured_plus_predicted", r))

    mx = pairs[pairs["bio_mixed_direction"]]
    for _, r in mx.sort_values("composite_score", ascending=False).head(5).iterrows():
        sel.append(("strongest_mixed_direction", r))

    coherent = pairs[pairs["bio_relationship_class"].isin(
        ["functionally_connected_different_nodes", "complementary_modules",
         "same_or_related_pathway_module"])]
    for _, r in coherent.sort_values("composite_score", ascending=False).head(10).iterrows():
        sel.append(("biologically_coherent_circuit", r))

    pres = pd.DataFrame([dict(r, presentation_category=cat) for cat, r in sel])
    if not pres.empty:
        pres = (pres.sort_values("presentation_category")
                    .drop_duplicates(subset=["presentation_category", "gene_A", "direction_A",
                                             "gene_B", "direction_B"])
                    .reset_index(drop=True))
        pres["selection_note"] = (
            "Selected for presentation by filtering and sorting the validated candidate pool. "
            "No score, rank or objective was altered by the biological interpretation.")
        pres.to_csv(CAND / "circuit_presentation_programs.csv", index=False)

    # ---------------- summary ----------------
    counts = pairs["bio_relationship_class"].value_counts().to_dict()
    summary = {
        "layer": "biological circuit interpretation (exploratory)",
        "is_a_model": False,
        "alters_numerical_ranking": False,
        "interaction_tested": False,
        "interaction_note": (
            "No combinatorial perturbation measurement exists in this project, so no pair is "
            "described as synergistic or epistatic. Relationship classes describe the two genes' "
            "established cellular roles only."),
        "source_files": list(SOURCE_FILES.values()),
        "n_programs_interpreted": int(len(pairs)),
        "n_genes_annotated": int(gene_tab["bio_annotated"].sum()),
        "n_genes_unannotated": int((~gene_tab["bio_annotated"]).sum()),
        "unannotated_genes": sorted(gene_tab.loc[~gene_tab["bio_annotated"], "gene"]),
        "relationship_class_counts": {k: int(v) for k, v in counts.items()},
        "annotation_confidence_counts": gene_tab["bio_annotation_confidence"]
            .value_counts().to_dict(),
        "modules_used": MODULES,
        "n_declared_known_links": len(KNOWN_LINKS),
        "n_declared_complementary_module_pairs": len(COMPLEMENTARY_MODULE_PAIRS),
        "evidence_level_contract": {
            "measured_*": "experimentally measured perturbation outcome",
            "pred_*": "model-predicted effect",
            "data_*": "computed from transcriptomic data in this project (observational)",
            "bio_*": "biological interpretation, hand-assigned from literature",
        },
        "limitations": [
            "Module and pathway assignments are hand-entered literature statements, not the "
            "output of a pathway-enrichment analysis. No curated pathway resource exists for "
            "Cricetulus griseus, which is why this layer is declared rather than computed.",
            "Relationship classes depend on the declared axis, module and known-link tables "
            "above; a different declaration would give different classes.",
            "Four candidate genes are unannotated LOC loci and receive no biological role.",
            "Complementary module pairings are a manufacturing design rationale. They are not "
            "evidence that a two-gene programme will outperform either single perturbation.",
            "The known-link table was assembled by hand while inspecting which pairs appear in "
            "the candidate reports, so pairs near the top of the ranking received more attention "
            "than pairs further down. The class counts in this file are therefore NOT an "
            "unbiased enrichment statistic and must not be read as evidence that high-ranking "
            "programmes are more biologically coherent than low-ranking ones.",
        ],
        "known_link_table_assembly": (
            "Hand-entered from established molecular biology. A link was recorded only where a "
            "specific, documented molecular relationship could be stated, with its confidence. "
            "Absence of a link means none was declared here, not that none exists."),
    }
    (CAND / "circuit_interpretation_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")

    print(f"programmes interpreted: {len(pairs)}")
    print(f"genes annotated: {summary['n_genes_annotated']}, "
          f"unannotated: {summary['n_genes_unannotated']}")
    for k, v in sorted(counts.items(), key=lambda kv: -kv[1]):
        print(f"  {k}: {v}")
    if not pres.empty:
        print("\npresentation selection:")
        for cat, grp in pres.groupby("presentation_category"):
            print(f"  {cat}: {len(grp)}")


if __name__ == "__main__":
    main()
