# Project checklist

Status vocabulary, used strictly:

| Status | Meaning |
|---|---|
| **VALIDATED** | Executed with the current data and the current model, and its output was checked against something that could have contradicted it |
| **COMPLETED** | Executed with the current data and the current model; its output exists and was read |
| **PENDING** | Not executed |
| **FAILED** | Executed and did not give a usable result; the reason is recorded |
| **EXCLUDED** | Deliberately not done, with the reason recorded |
| **EXPLORATORY** | Executed, but its content is interpretation rather than a validated result. It is not derived from data in this repository, nothing was validated against it, and it changes no number anywhere |

A step is never marked above PENDING on the strength of the code having been
written. The run has to have happened, against the data that are in the
repository now.

**Sections 1–8 are the validated computational pipeline. Sections 9 and 10 are
exploratory layers held to a different standard: nothing in them is validated
as a result, and nothing in them feeds back into sections 1–8.** No item may
be in both. Section 10 scores are not on the two-gene scale.

_Last updated: 2026-12-06, after the biological interpretation layer and the
three-gene exploration were added. The validated pipeline was not rerun or
modified, and its outputs are byte-identical._

---

## 1. Data acquisition and preprocessing

| # | Step | Status | Evidence |
|---|---|---|---|
| 1.1 | Bauer et al. 2022 arrayed CRISPR knockout screen (Table S1) retrieved and parsed | VALIDATED | `data/processed/crispr_screen_labels.csv`; 187 rows = 1 control + 186 targets, 185 mapped to hamster symbols |
| 1.2 | Bauer et al. Table S5 product quality under Myc knockout | COMPLETED | `data/processed/measured_product_quality_myc_ko.csv` |
| 1.3 | GSE217637 fed-batch time course | COMPLETED | 35 samples, 3 cell lines, days 0/1/3/5 |
| 1.4 | GSE326386 high- vs low-producer clones | COMPLETED | 3 molecules, paired clones |
| 1.5 | GDPa4 bispecific developability release | COMPLETED | 160 bispecifics + 71 monospecific parents, 10 assay families |
| 1.6 | **GSE30321 production-culture series** | **VALIDATED** | 295 arrays × 1775 probe-collapsed genes; 9 measured bioprocess variables parsed from sample metadata; 1234 of 1775 genes match the project universe |
| 1.7 | Shin et al. genome-scale CHO screen | EXCLUDED | gRNA library design file not released, so FASTQ cannot be mapped to genes |
| 1.8 | Dataset metadata regenerated programmatically and round-trip parsed | VALIDATED | `scripts/16_dataset_audit.py`; assertion on re-read shape |

## 2. Public-data survey and inspection

| # | Step | Status | Evidence |
|---|---|---|---|
| 2.1 | Re-runnable GEO search, accessions verified at NCBI | VALIDATED | `scripts/17_public_dataset_survey.py`; 10 accessions confirmed |
| 2.2 | Sample-level inspection of the 8 shortlisted series | VALIDATED | `data/metadata/public_dataset_inspection.csv`; two of my own survey labels were corrected by it (GSE79512 is not perturbational; GSE232813 is clonal heterogeneity, not a stress panel) |
| 2.3 | Focused bispecific product-quality check | VALIDATED | `scripts/19_bispecific_assembly_check.py`; `data/metadata/bispecific_product_data_check.csv` |
| 2.4 | Broader CHO dataset search | EXCLUDED | Scope frozen by instruction after 2.3 |

## 3. Component A — perturbation-aware model (causal layer)

| # | Step | Status | Evidence |
|---|---|---|---|
| 3.1 | Perturbation signal test over k, leakage-controlled | VALIDATED | `scripts/11_perturbation_signal_test.py`; k=25 ρ=+0.203, p=0.0069 |
| 3.2 | Deployed estimator validated out-of-fold, grouped by gene | VALIDATED | `scripts/12_train_perturbation_model.py`; ρ=+0.185, p=0.014, MAE 24.4, precision@10 = 0.20 against 0.057 at random |
| 3.3 | Richer learners compared and rejected on held-out score | VALIDATED | `scripts/14_specification_diagnosis.py`; ridge −0.006, elastic net +0.040, RF +0.068, hurdle +0.017 |
| 3.4 | Measured titres take precedence over predictions | VALIDATED | provenance check 3b; 0 of the measured gene-direction rows differ from the screen |
| 3.5 | Measured collapse status takes precedence over modelled risk | VALIDATED | bug found by audit and fixed; post-fix correlation of risk with observed collapse = 1.0 |

## 4. Component C — production-state model (observational layer)

| # | Step | Status | Evidence |
|---|---|---|---|
| 4.1 | Five model classes plus two baselines compared per phenotype | VALIDATED | `results/validation/gse30321_model_comparison.csv`; 6 phenotypes × 7 estimators |
| 4.2 | Leakage-safe validation design | VALIDATED | 8 contiguous folds; random split reported alongside (e.g. qP +0.777 grouped vs +0.854 random) |
| 4.3 | Transcriptome beats the temperature-only baseline | VALIDATED | all 6 phenotypes; largest margin qP (+0.777 vs −0.206), smallest qlactate (+0.783 vs +0.594) |
| 4.4 | Signed per-gene signature extracted from the best linear model | COMPLETED | `results/predictions/production_state_signature.csv`; 1,209 genes |
| 4.5 | Phenotypes that failed validation contribute nothing | VALIDATED | `src/production_state.py:usable_phenotypes`; **0 phenotypes excluded** — all six beat their baselines |
| 4.7 | Elastic-net penalty grid trimmed for runtime | COMPLETED | cost recorded: qP elastic net +0.759 with the full grid, +0.618 without; ridge wins either way so selection is unchanged (DECISIONS §16) |
| 4.8 | State axis shown not to duplicate the existing producer-state score | VALIDATED | ρ = +0.213, p = 0.056 — largely independent |
| 4.9 | State objective **did not** replace the secretory marker proxy | COMPLETED | and should not: the proxy stands for product quality, Component C for cell state. Earlier plan wording was wrong; corrected in README §5b |
| 4.6 | Chaining Component A to Component C | EXCLUDED | the intermediate model (perturbation → cell state) is not trainable: GSE221308 perturbs 1 gene, GSE144624 has 2 confounded genotypes with RNA-seq |

## 5. Component D — bispecific product layer

| # | Step | Status | Evidence |
|---|---|---|---|
| 5.1 | Measured format penalty → trade-off weight λ | VALIDATED | `results/validation/gdpa4_format_penalties.csv` |
| 5.2 | Bispecific-only attributes kept out of the format comparison | VALIDATED | `results/validation/gdpa4_attribute_cohort_coverage.csv`; intact-MS purity has 0 monospecific measurements |
| 5.3 | Measured assembly burden quantified | VALIDATED | median 60.8% intended species, i.e. 39.2% misassembled; 55 of 136 molecules below 50% |
| 5.4 | Assembly shown to be a distinct axis, not a duplicate of aggregation | VALIDATED | strongest \|ρ\| with any carried attribute = 0.342, ≤11.7% shared variance |
| 5.5 | Bispecific product quality as a function of a CHO gene perturbation | FAILED | no such dataset exists publicly; the Myc knockout is the only measured perturbation → product-quality link, and it is on different molecules |
| 5.6 | Intact-MS assembly entering the **per-gene** objective | **EXCLUDED** | nothing links an antibody's assembly fidelity to a CHO gene; asserting a mapping would invent one. It enters as the reason λ is a lower bound (DECISIONS §18) |
| 5.7 | λ shown to be a lower bound on the bispecific burden | VALIDATED | SEC cannot see mispairing (a mispaired species is still monomeric), so no cross-format-comparable attribute detects the largest liability |
| 5.8 | Yield vs correct assembly within the bispecific cohort | VALIDATED | ρ = +0.234 (p = 0.006) against mass produced — pushing yield does not cost assembly in this library |

## 6. Combinatorial search and ranking

| # | Step | Status | Evidence |
|---|---|---|---|
| 6.1 | Candidate pool selection | VALIDATED | `scripts/10_gene_count_audit.py`; 163 pool genes, 177 never-perturbed, 22 measured genes excluded with reasons |
| 6.2 | Gene × gene enumeration, all four direction combinations | COMPLETED | **230,520** programmes over 340 genes; `all_candidate_programs.csv` (34.2 MB) |
| 6.3 | Four separately reported objectives | COMPLETED | host effect, manufacturing state (96,876 programmes = 42%), product support, viability |
| 6.4 | Pareto fronts, three- and four-objective | COMPLETED | 72 non-dominated across strata; 215 on the four-objective front within the covered subset |
| 6.5 | Shortlist stability across λ, μ and the redundancy penalty | VALIDATED | overlap 0–20 of 20; **λ dominates** (4–20 at λ≈0.5, 0–1 at λ=0 or 1); μ matters less |
| 6.8 | Sensitivity reference corrected to the shipped setting | VALIDATED | was comparing against the sweep's first corner (λ=0, μ=0), which ships nothing; now penalty 0.5, λ 0.519, μ 0.25 |
| 6.9 | **Named candidate programmes reported, per evidence combination** | **VALIDATED** | `scripts/21_report_candidate_programs.py`; all six combinations occur (MEAS+MEAS 13,203; MEAS+PRED 28,851; PRED+PRED 15,576; MEAS+OBS 55,257; OBS+PRED 60,003; OBS+OBS 57,630) |
| 6.10 | Programme table verified against the final ranking | VALIDATED | 20 of 20 shortlist rows located in the search, max composite difference **0.0**, evidence tiers agree |
| 6.11 | Fully measured pairs reported on their own terms | VALIDATED | 1,128 pairs with both knockouts measured and both titres above control; `candidate_programs_fully_measured.csv` |
| 6.12 | No pair described as synergistic or epistatic | VALIDATED | every output row carries a `combination_rule` column stating the additive assumption and that no interaction was fitted |
| 6.13 | Audit of where biology enters the pair score | VALIDATED | exactly one channel: `abs(co-expression)` as a redundancy penalty. No pathway, network, GO or interaction database exists in the project |
| 6.14 | Relational term shown to be decisive at the top | VALIDATED | globally ρ(additive, combined) = 0.991, but within the top 500 the redundancy spread (0.144) ≈ the additive spread (0.154); changing the penalty swaps 17 of the top 20 |
| 6.15 | **Formulations A / B1 / B2 / C compared** | **VALIDATED** | `scripts/22_compare_pair_scoring.py`; formulation A reproduces the shipped ranking exactly (assertion, <1e-6), so the recomputation is sound |
| 6.16 | Signed formulation assessed for biological defensibility | VALIDATED | **not adopted.** B1 shifts 12 of 20 shortlist members with no evidence supporting the shift and fills the list with the anti-correlated pairs it stopped penalising (mean \|corr\| 0.100 → 0.254) |
| 6.17 | Module-complementarity prior tested | **FAILED (structurally inert)** | 0 of 26,016 eligible pairs are complementary or same-module; shortlist unchanged at every γ from 0 to 0.5 |
| 6.18 | Reason the module prior is inert | VALIDATED | all 7,500 complementary non-activation pairs have a negative predicted down-component effect (−1.1 to −100.0) and fail the ≥0 eligibility filter; only **7 of 100** module genes were ever CRISPR-screened |
| 6.19 | Preferred formulation decision | **VALIDATED — decided: keep A** | user decision 2026-12-06. No change applied; A was already shipping. Rationale and the rejected alternatives in DECISIONS §19 |
| 6.6 | Evidence tiers carried into every output | COMPLETED | `scripts/09_evidence_tiers.py` |
| 6.7 | Extrapolation to never-perturbed genes declared not defensible | VALIDATED | of 177 untested genes, 2 have a point estimate above control and 0 have a 95% interval clear of it |

## 7. Audit and provenance

| # | Step | Status | Evidence |
|---|---|---|---|
| 7.1 | Final ranking traced to the perturbation-aware model, not the superseded one | VALIDATED | `results/validation/provenance_audit.json` check 1 (max difference 0.0) and check 2 (old model differs by up to 48.8) |
| 7.2 | Measured outcomes confirmed not overwritten | VALIDATED | check 3b |
| 7.3 | Manufacturing-state objective confirmed to be Component C's output | VALIDATED | check 3c, recomputed from the signature |
| 7.4 | No stale output in the ranking path | VALIDATED | check 4, including the effects table against Component C |
| 7.5 | Gene-count provenance traced from the screen to the pool | VALIDATED | `data/metadata/gene_count_audit.csv` |
| 7.6 | MYC kept as an untuned benchmark | VALIDATED | not consulted in any model-selection step; μ was **not** retuned to recover it |
| 7.7 | MYC's position after Component C | VALIDATED | measured single-gene rank still **1 of 340**; best Myc-knockout programme fell from shortlist ranks 3/7/8 to **rank 2,099 of 26,016**. Reported, not tuned away (DECISIONS §17) |
| 7.8 | Repo-wide stale scan | VALIDATED | 0 downstream artefacts older than the effects table; the 31 older files are all upstream inputs |

## 8. Outputs

| # | Step | Status |
|---|---|---|
| 8.1 | Figures 1–10 regenerated from the current results | COMPLETED |
| 8.2 | README data-flow and architecture sections current | COMPLETED |
| 8.3 | DECISIONS.md records every methodological choice and every correction | COMPLETED |
| 8.4 | This checklist | COMPLETED |
| 8.5 | Presentation programme tables | COMPLETED — `candidate_programs_by_evidence_combination.csv`, `candidate_programs_fully_measured.csv`, `candidate_programs_myc_benchmark.csv`, `candidate_programs_summary.json` |

Nothing in sections 1–8 is left PENDING. The two FAILED and two EXCLUDED items
above are permanent: they record things the public data cannot support, not
work still to be done.

---

## 9. Biological circuit interpretation of the two-gene candidates — EXPLORATORY

Everything in this section is an **interpretation layer** sitting on top of the
finished ranking. It is separated from sections 1–8 on purpose. The boundary:

- **Sections 1–8** are computed from deposited data by code in this repository.
- **Section 9** is established gene function entered by hand. It is not
  computed from any dataset here, nothing was validated against it, and it
  changes no score, rank, objective or Pareto front.

`scripts/23_biological_circuit_interpretation.py` enforces the separation in
the column names of every file it writes: `measured_*` (experimental
perturbation outcome), `pred_*` (model prediction), `data_*` (computed from
transcriptomic data in this project, observational), `bio_*` (hand-assigned
literature interpretation).

| # | Step | Status | Evidence |
|---|---|---|---|
| 9.1 | Per-gene process/module annotation of the candidate pool | **EXPLORATORY** | `circuit_gene_annotation.csv`; **39 of 43** candidate genes annotated, **4 unannotated** (`LOC100750381`, `LOC100751044`, `LOC100754226`, `LOC100770202`) and given no biological role |
| 9.2 | Annotation confidence recorded per gene | **EXPLORATORY** | 29 high, 8 moderate, 2 low (`Cacna1g`, `Cavin4` — both characterised mainly in excitable or muscle tissue, relevance to suspension CHO unclear), 4 none |
| 9.3 | Four-class relationship assignment for each candidate pair | **EXPLORATORY** | 65 programmes classified: 36 no clear relationship, 15 complementary modules, 10 functionally connected at different nodes, 4 same or related pathway/module |
| 9.4 | Classification rules declared, not fitted | **EXPLORATORY** | six-rule order stated in the script: unannotated → declared known link → shared axis → shared module → declared complementary pairing → none. 23 known links and 9 complementary module pairings, each with a stated mechanism and confidence |
| 9.5 | Data-derived relationship quantities kept separate from interpretation | **VALIDATED** | `data_coexpression_abs`, `data_coexpression_signed`, `data_direction_aware_coherence` (65/65 programmes) and the module-correlation and Component C state subscores joined from the existing validated outputs, in `data_*` columns. Component C subscores cover only **20 of 65** programmes on the gene-A side, as expected from its 81-of-340 gene coverage; the gap is left empty, not imputed |
| 9.6 | Presentation programmes selected | **EXPLORATORY** | `circuit_presentation_programs.csv`; 6 strongest fully measured, 5 strongest measured+predicted, 5 strongest mixed-direction, 10 biologically coherent circuits |
| 9.7 | **Numerical ranking provably unchanged** | **VALIDATED** | all 70 rows across the four source candidate files relocated in the interpretation output, **max composite-score difference 0.0** |
| 9.8 | No pair called synergistic or epistatic | **VALIDATED** | `interaction_tested: false` in the summary JSON; relationship classes describe the two genes' cellular roles only, and the project contains no combinatorial perturbation measurement |
| 9.9 | Selection bias in the annotation declared | **EXPLORATORY** | the known-link table was written while inspecting which pairs appear at the top of the reports, so the class counts in 9.3 are **not** an unbiased enrichment statistic and must not be read as evidence that high-ranking programmes are more biologically coherent |
| 9.10 | Three-gene search | **PENDING (deliberately not started)** | user instruction 2026-12-06: finish the two-gene biological interpretation first |

**What section 9 may and may not be used for.** It may be used to choose which
already-ranked programmes to present and to state a mechanistic hypothesis for
each. It may not be used as evidence that a programme works, that two genes
interact, or that one programme is better than another. The ranking is the only
thing that orders candidates, and section 9 did not touch it.

---

## 10. Three-gene exploration — EXPLORATORY / DESIGN HYPOTHESIS

**The validated two-gene analysis in sections 1–8 remains the primary result.**
Section 10 is a design-space exploration. It is not a result, it is not
validated, and its scores are **not on the same scale as the two-gene
composites**.

Why the scores are not comparable: the composite ranks each objective as a
percentile *within the search population*, and the triple population (39
genes, 8 direction combinations) is a different population from the two-gene
search. A triple composite of 0.975 and a pair composite of 0.975 do not mean
the same thing. The two must never be tabulated together as if they were.

| # | Step | Status | Evidence |
|---|---|---|---|
| 10.1 | No model trained for triple outcomes | **VALIDATED** | `model_trained_here: false`. No experimental three-way perturbation label exists in this project, so a triple-outcome model could be neither fitted nor validated |
| 10.2 | Components A and C reused, not rebuilt | **VALIDATED** | read from `gene_direction_effects.csv`; the co-expression prior and script 23's annotation tables imported. No model file touched |
| 10.3 | Full triple space deliberately not enumerated | **EXPLORATORY** | focused set of **39 genes**, 9,139 triples × 8 direction combinations = **73,112** programmes, against ~52 M for the full pool |
| 10.4 | Gene set chosen by a declared rule, not by score | **VALIDATED** | every gene appearing in the two-gene candidate reports that carries a module annotation. Genes were **not** selected for having high individual scores, which would be circular. 4 unannotated LOC loci excluded (a locus with no module cannot be assessed on module composition) |
| 10.5 | Two-gene combination rule extended to three components | **EXPLORATORY** | additive single-gene effects; redundancy from co-expression over the 3 constituent pairs; collapse risk as independent events; state axis as a mean over covered components. Same assumptions as the pair rule, one more component |
| 10.6 | The one free choice in the extension reported under both settings | **VALIDATED** | mean over pairs (primary; reduces exactly to the pair formula at n=2) vs sum (penalty grows with set size). **It matters: only 11 of the top 20 are shared.** Every selected circuit carries its rank under both |
| 10.7 | Eligibility rule extended and deliberately tightened | **VALIDATED** | 73,112 → 63,973 after excluding all-activation → **23,863** after requiring *every* grounded down component to be non-negative. The two-gene code tested only the first down component; the difference is recorded, not hidden |
| 10.8 | Direction combinations evaluated, not assumed | **EXPLORATORY** | all 8 combinations per triple; strata `repress_repress_repress`, `activate_activate_activate`, `mixed` |
| 10.9 | Biological interpretation per triple, composed from section 9's rules | **EXPLORATORY** | over the top 4,000 band: 2,667 no clear relationship, 1,245 complementary modules, 68 functionally connected nodes, 20 same/closely related pathway. No new classification rule introduced |
| 10.10 | Triples not selected on component scores alone | **VALIDATED** | six categories, four of them evidence- or biology-constrained rather than score-ordered; **11 circuits** selected |
| 10.11 | Fully measured triples exist and are reported | **VALIDATED** | **1,140 of 23,863** eligible triples have all three components measured. Only 21 of the 39 genes have a measured knockout, and the screen measures only the `down` direction, so a fully measured triple is necessarily down-down-down |
| 10.12 | No triple called synergistic, epistatic or validated | **VALIDATED** | `interaction_tested: false`; every output row carries `analysis_status = EXPLORATORY / DESIGN HYPOTHESIS` and `comparable_to_two_gene_composite = false` |
| 10.13 | Circuit-intent text does not assert an unmeasured outcome | **VALIDATED** | corrected during this run: the first draft read "knock out Akt1 to raise biosynthetic drive", which asserts that the knockout moves the module favourably. Rewritten to name the lever each component acts on and to state explicitly that the module-level consequence was never measured |
| 10.14 | **Validated two-gene outputs byte-identical after the run** | **VALIDATED** | MD5 of `top20_candidates.csv`, `all_candidate_programs.csv`, `candidate_programs_fully_measured.csv` and `gene_direction_effects.csv` unchanged before and after; all 6 provenance checks still pass with 0 stale files |

### Carried limitations specific to section 10

1. **The additive assumption is least safe exactly where it matters most.**
   Three perturbations in one cell are more likely to interact than two, and
   nothing here can detect that.
2. **The redundancy prior is pairwise.** It cannot represent a three-way
   overlap that is invisible in every pair.
3. **Collapse risks are combined as independent events**, which probably
   understates the risk of three simultaneous perturbations. Worse, a risk of
   0 on an `up` component means the knockout screen could not measure that
   direction, **not** that it is safe — `n_components_with_estimable_risk`
   records how much of the figure rests on anything measurable, and for the
   selected circuits it ranges from 1 to 3 of 3.
4. **At λ = 0.519 over half the weight sits on product support**, which for
   most genes is a transcriptional proxy rather than a measurement. A triple
   containing one high-proxy observational component can reach the top of this
   search on weak evidence — `Serpine1 up` (observational only, proxy support
   0.92) appears in 5 of the 11 selected circuits for exactly this reason. The
   fully measured and measured-plus-predicted categories exist to show what
   the ranking looks like with that excluded.
5. **Module and relationship classes inherit section 9's declared selection
   bias** (item 9.9).

## Known limitations, carried forward

1. **No perturbation → cell-state model.** The causal layer predicts titre
   directly. It cannot say which cell state a knockout produces, so Component
   A and Component C are not chained; they are separate objectives.
2. **Component C is observational.** It identifies cell states that accompany
   good manufacturing, never states that a gene change causes them.
3. **Component C covers part of the pool.** GPL13791 carries 1,775 genes, of
   which 1,209 match the project universe but only **81 of 340** candidate
   genes — so just **3 of the 40 shortlist components** carry a score on that
   axis, and 42% of programmes do. The rest are ranked without it.
8. **The shortlist depends strongly on λ.** Overlap with the shipped top-20
   falls to 0–1 of 20 at λ = 0 or λ = 1. The shortlist is a statement about a
   particular weighting of host effect against product quality, not a
   weighting-free result.
9. **MYC is no longer a recommended programme** under the four-objective
   composite, though it remains rank 1 of 340 on the measured perturbational
   axis. See DECISIONS §17.
10. **Every model-predicted knockout effect is near-neutral.** The PRED
    components in the programme tables predict 90.6–100.8% of control, with
    uncertainties of 2.1–7.3 points. Programmes built from two predicted
    genes therefore combine two predictions of *no effect*, which is
    consistent with item 5 and is why they are reported but not recommended.
11. **One gene dominates the predicted categories.** Mtdh appears in most
    top MEAS+PRED and PRED+PRED rows, because a near-neutral predicted
    effect combined with high product support scores well. This is a property
    of the objective, not evidence about Mtdh.
4. **No bispecific product-quality measurement under any CHO perturbation.**
5. **Extrapolation to never-perturbed genes is reported but not recommended**
   as a basis for bench work; the intervals do not clear control.
6. **GSE30321 has no deposited culture identifier**, so the validation split
   is contiguous rather than exactly per-culture.
7. **No epistasis is fitted.** Gene pairs combine additively with a
   co-expression redundancy prior. Nothing in this project is called
   synergistic.

---

## 11. Final-project deliverables

**Section 11 is deliverables, not analysis.** Nothing in it executes a model,
produces a number, or feeds back into sections 1–10. The two deliverables
report results that already existed; they create none.

| # | Item | Status | Note |
|---|---|---|---|
| 11.1 | Three-slide presentation, editable PPTX (`docs/HTGAA2026_Almeyda_FinalProject.pptx`) | **COMPLETED** | Built by `docs/build_presentation.py`; hard cap of three slides asserted in code. Rendered and visually checked slide by slide. |
| 11.2 | Technical project page (`docs/HTGAA_project_page.md`) | **COMPLETED** | The scientific record behind the deck: counts, effects, scores, evidence tiers, model performance, λ and μ, network interpretation, triple exploration, provenance, BioParts, limitations, references. |
| 11.3 | Quantitative detail kept off the slides | **COMPLETED** | Composite scores, percentages of control, programme counts, objective weights and evidence-row counts appear only in 11.2 and in the speaker notes, never on the three slides. |
| 11.4 | Percentage-of-control reading documented for Q&A | **COMPLETED** | §6.0 of 11.2 states that 104.1% of control is a ~4.1% increase, not a 104.1% increase. |
| 11.5 | Akt1↓ + Stk11↓ not oversold | **COMPLETED** | Described as the top-ranked experimentally supported two-gene programme under this framework; the small individual effect of Akt1 is stated explicitly, and the pair is never called synergistic or epistatic. |
| 11.6 | Directionality question answered explicitly | **COMPLETED** | §7.0 of 11.2: 24 ↓ and 16 ↑ components in the top-20; ↓ is measured or predicted, ↑ is observational in all 340 cases; the activation-only architecture cannot implement the top-ranked ↓↓ programme. |
| 11.7 | No mixed-direction circuit forced; no CRISPR added to solve it | **COMPLETED** | The gap is reported. A repression arm, CRISPRi included, is named as future experimental work only, and is not part of the proposed architecture. |
| 11.8 | XBP1s retention evaluated rather than assumed | **COMPLETED** | §7.1 of 11.2 evaluates the computational ↑ alternatives by name (Serpine1, Dram1, Dab2, Nnmt, Atf4, Hsp90b1) and states why none is better supported. |
| 11.9 | XBP1s labelled a literature/HW2-derived component | **COMPLETED** | Stated in §7.1, §8.1 and the slide-3 speaker notes. No claim anywhere that the model selected XBP1s. |
| 11.10 | Homework 2 circuit preserved | **COMPLETED** | Both cassettes, all BioParts and the backbone are unchanged. What changed is the stated scope: the construct implements the activation arm only. |
| 11.11 | Sequence provenance table, with nothing invented | **COMPLETED** | §8.2 of 11.2. Every unverified sequence says so and names the source to retrieve it from. No nucleotide sequence and no accession is reproduced or fabricated. |
| 11.12 | Existing visual identity preserved | **COMPLETED** | The deck carries the project palette (navy/blue, orange, green, purple), rounded boxes, section-number circles and large conceptual titles. |
| 11.13 | No validated output altered | **VALIDATED** | Checked after the deliverables were written: the candidate tables are byte-identical and all provenance checks pass. |
| 11.14 | Authorship is human only | **VALIDATED** | A repository-wide search for automated-tool attribution of any kind returns nothing in any file. Authorship, acknowledgements and credits name only the project author. |

### Carried limitations of the deliverables

1. **The deck states no quantitative result.** This is deliberate, and it means
   the slides cannot be read as a standalone scientific record; 11.2 is the
   record.
2. **The speaker notes are an aid, not a source.** Every claim in them is
   traceable to 11.2; none originates in them.
3. **Nothing in section 11 was validated against data**, because nothing in it
   produces a value. Items 11.13 and 11.14 are marked VALIDATED because they
   assert a checkable fact about the repository, and that check was run.
