# AI-Guided Discovery of Combinatorial Genetic Programs for CHO Bispecific-Antibody Manufacturing

A computational framework that integrates CHO perturbation, transcriptomic and
bispecific product-quality data to prioritise two-gene genetic programmes that
may produce CHO cell states favourable for manufacturing complex antibody
formats.

**Scale the computational search, not the experiments.**

This project is **entirely computational**. No laboratory experiment was
performed. Every candidate programme is a hypothesis for future testing.

---

## What this is, in plain terms

**The problem.** A CHO cell that is busy growing is not in the same state as a
CHO cell that is good at folding, assembling and secreting a complex antibody.
The two jobs pull on the same resources. So the useful question is not "which
single gene makes cells produce more" but "which *combination* of changes moves
a cell into a state that balances both, and when should the cell enter it".

**What this project does.** It searches that question computationally, using
public CHO data instead of new experiments:

1. A published CRISPR knockout screen says what actually happened when each of
   186 genes was removed in CHO. That is the only causal layer here.
2. Most genes were never tested. For those, a k-nearest-neighbour model
   predicts the outcome from the measured outcomes of the 25 genes whose
   expression tracks theirs across a fed-batch time course.
3. Separately, ridge and elastic-net models learn which cell states accompany
   good manufacturing behaviour in 295 production-culture arrays.
4. Every two-gene combination, in every direction, is then enumerated and
   scored on several objectives at once, and the Pareto front is computed.

**What came out.** A ranked shortlist, with the top repression programme being
*Akt1* down plus *Stk11* down, both of which were measured rather than
predicted. The design that follows is a doxycycline-inducible circuit with two
arms, so the repression only engages after biomass has accumulated.

**What this is not.** Nothing here was built or tested at a bench. Effects are
combined additively, so no claim of synergy or epistasis is made. Predictions
are never presented as observations, and every claim carries the tier of
evidence behind it.

## How the repository is laid out

```text
scripts/    numbered pipeline, run in order; each writes to results/
src/        the reusable logic the scripts import
data/
  raw/      third-party downloads (not tracked; script 01 fetches them)
  processed/  the feature tables built from raw
  metadata/   provenance: what each dataset is and how it was used
results/
  models/      fitted models and model-selection tables
  predictions/ per-gene effect estimates and the state signature
  candidates/  the ranked programmes and evidence tables
  validation/  held-out, retrospective and baseline results
figures/    fig01-fig09, PNG at 300 dpi and PDF
docs/       the project write-up, the talk script, the Q&A, the slides
```

### The modules in `src/`

| Module | What it holds |
|---|---|
| `paths.py` | every path and the single random seed |
| `gene_mapping.py` | screen labels and array probes to hamster gene symbols |
| `genesets.py` | the secretory, UPR and proliferation gene sets |
| `propagation.py` | the neighbour model: co-expression, k = 25, predicted titre and collapse risk |
| `modeling.py` | the estimators that compete, and the cross-validation that picks one |
| `production_state.py` | turns the fitted linear models into one signed score per gene |
| `product_objective.py` | the bispecific format penalty that sets the trade-off weight |
| `search.py` | per-gene direction effects, the pair enumeration, the objectives |

### The pipeline in `scripts/`

| Script | What it does |
|---|---|
| `01_download_data` | fetches every dataset from its original public source |
| `02_preprocess_data` | builds the feature tables, keeping the evidence layers separate |
| `03_train_models` | fits the supervised models and records the selection |
| `04_combinatorial_search` | enumerates all two-gene programmes and scores them |
| `05_rank_candidates` | ranks them, computes the Pareto fronts, writes the shortlists |
| `06_validate_models` | cross-molecule, retrospective and baseline validation |
| `07_generate_figures` | the figures |
| `08_diagnose_generalization` | where the model succeeds and where it fails |
| `09_evidence_tiers` | splits every result by how strong its evidence is |
| `10_gene_count_audit` | traces every gene count back to its source |
| `11_perturbation_signal_test` | the leakage-controlled scan that chose k = 25 |
| `12_train_perturbation_model` | fits the deployed neighbour model |
| `13_figure_perturbation_model` | its figure |
| `14_specification_diagnosis` | finds the step where the signal was being lost |
| `15_provenance_audit` | proves the ranking uses the model it claims to |
| `16_dataset_audit` | records what each dataset is and is not usable for |
| `17_public_dataset_survey` | the datasets considered and why some were rejected |
| `18_production_state_model` | the cell-state to manufacturing-phenotype models |
| `19_bispecific_assembly_check` | the format-specific product-quality layer |
| `20_figure_production_state` | its figure |
| `21_report_candidate_programs` | the human-readable report of the shortlist |
| `22_compare_pair_scoring` | alternative pair-scoring schemes, as a sensitivity check |
| `23_biological_circuit_interpretation` | what the top programmes mean biologically |
| `24_three_gene_exploration` | an exploratory extension to three genes |

### Terms used throughout

| Term | Meaning here |
|---|---|
| **titre** | final antibody concentration in the culture, as a percentage of the non-targeting control |
| **fed-batch** | nutrients are fed during the run rather than the medium being exchanged |
| **knockout (KO)** | the gene was removed, and the result measured; the strongest evidence here |
| **collapse** | a knockout whose titre fell below 50% of control |
| **programme** | one pair of genes, each with a direction, up or down |
| **stratum** | the direction class of a pair: both down, both up, or mixed |
| **Pareto-optimal** | no other programme beats it on every objective at once |
| **evidence tier** | measured outranks model-predicted, which outranks observational |
| **observational** | an association seen in expression data, with nothing perturbed |

## 1. Scientific question

Growth and recombinant-protein production place different demands on a CHO
cell. Rather than holding cells in one engineered state, can public CHO data be
used to learn which **genetic programmes** move cells toward a state that is
favourable for producing a *bispecific* antibody — and can combinations of
regulators be searched computationally instead of screened blindly at the
bench?

The question is deliberately posed about **combinations** and about a **specific
product context**, not about recombinant protein in the abstract.

## 2. Connection to the Week 2 design

Week 2 built a proof-of-concept circuit:
`doxycycline → rtTA3G → TRE3G → XBP1s-T2A-mScarlet`, with XBP1s as a
biologically motivated hypothesis for a production-supporting state, and noted
that a later version might add repression of a growth programme such as MYC.

This project does **not** assume XBP1s is optimal. It asks the data which
programmes are supported. Two results connect directly back to that design:

- **MYC repression is strongly supported by measured data.** In the CRISPR
  screen used here, Myc knockout gives the highest titre of all 186 genes in
  *both* complex antibody formats (172.8% and 214.5% of control), and measured
  product-quality attributes are essentially unchanged. The Week 2 instinct to
  repress a growth regulator is borne out.
- **XBP1s is not recovered as a top candidate.** Xbp1 was not among the 186
  genes perturbed in the screen, so no measured effect exists for it here, and
  the observational evidence alone is not sufficient to promote it. This is
  reported as an absence of evidence, not as evidence against it.

## 3. Datasets

Full provenance is in `data/metadata/data_sources.csv`; the per-dataset audit
(sample counts, units, missingness, batch structure, suitability) is in
`data/metadata/CHO_dataset_metadata.csv`.

| Role | Dataset | Accession | Scale |
|---|---|---|---|
| Supervised labels | Bauer et al. 2022 arrayed CRISPR KO screen | PMC9700384, `10.1093/synbio/ysac026` | 186 genes × 2 complex antibody formats |
| Measured product quality | Bauer et al. 2022 Table S5 | PMC9700384 | 66 paired control/Myc-KO measurements, 7 molecules, 12 attributes |
| Cell-state features | CHO fed-batch time course (host, IgG1, EPO-Fc) | GSE217637 | 35 RNA-seq samples |
| Cell-state features | High- vs low-producing CHO clones | GSE326386 | 3 independent molecules, H/L clones |
| Product objective | GDPa4 bispecific developability | GDPa4, `10.64898/2026.06.15.732449` | 160 bispecifics + 71 monospecifics, 14,329 measurements |
| **Manufacturing phenotypes** | **CHO production cultures with measured bioprocess variables** | **GSE30321** (GPL13791) | **295 arrays, 121 cultures, 1,775 genes, 9 measured variables** |
| Gene annotation | NCBI Gene, *Cricetulus griseus* | taxid 10029 | 34,825 genes |

**One dataset was sought and could not be used.** The genome-scale CHO CRISPR
screen of Shin et al. 2025 (`10.1038/s41597-025-04438-6`, SRP509673) would have
supplied genome-wide fitness and productivity-sorted data. It deposits raw gRNA
FASTQ only, and the gRNA library design file needed to map reads to genes is
absent from the authors' repository, so no gene-level table could be
reconstructed from the public release. This is stated as a limitation rather
than substituted with an approximation.

## 4. Data acquisition and preprocessing

`scripts/01_download_data.py` downloads every file from its original public
archive (Europe PMC, NCBI GEO FTP, NCBI Gene FTP, the data-generating
laboratory's GitHub release). Nothing is mirrored or re-hosted.

`scripts/02_preprocess_data.py` builds three deliberately separate layers:

1. **CHO cell-state features** — one row per Chinese hamster gene (16,743 genes).
   Counts → CPM → log2. Features: mean and SD of expression; producer-vs-host
   log fold change; **late-vs-early fed-batch log fold change**, which is the
   growth-phase→production-phase axis; correlation with canonical
   secretory/UPR and proliferation marker modules; high-vs-low producer log fold
   change for each of three molecules, their mean, and a sign-consistency count.
2. **Supervised labels** — the screen's normalised titre per knocked-out gene.
   Gene labels are resolved to CHO symbols via NCBI symbols and synonyms plus a
   curated alias list (185 of 186 resolved; `AP1` is left unmapped because it
   names a dimeric transcription-factor family, not one gene).
3. **Product-quality measurements** — GDPa4, one row per antibody.

These layers are **never joined at sample level**, because the antibodies in
layer 3 were not produced in the CHO clones of layers 1 and 2.

## 5. Modelling

A two-part model, chosen because the labels are bimodal (a tight mode near the
control plus a small group of knockouts that abolish production):

- a **random-forest classifier** for production collapse (titre < 50% of control);
- an **elastic-net regressor** for titre among non-collapsing knockouts;
- expected titre = `(1 − P(collapse)) × titre_if_no_collapse`.

Five regressor families were compared on identical gene-grouped folds and the
winner selected on out-of-fold performance. Uncertainty is a 200-member
bootstrap ensemble resampled over genes.

**Reported performance, stated plainly.** On the non-collapsed central band the
regressor reaches Spearman ρ = +0.238 (p = 1.7 × 10⁻⁵), MAE 9.63 vs 9.89
baseline, R² = +0.008. But on the **full task** — ranking all 176 genes,
including both tails, with both model parts combined — the predictor has **no
significant signal**: ρ = +0.054 (p = 0.48) and +0.012 (p = 0.87), MAE ≈ 27,
median rank shift ≈ 50 of 176, precision@10 at or below chance.

**The model cannot predict the effect of knocking out an untested gene.** This
is the project's central empirical finding, not a footnote; see §10 and
`DECISIONS.md` §7a.

**Why: the formulation, not the biology.** The target is a perturbation
response, but every input feature is observational (expression in *unperturbed*
cells). Comparing input representations on the same genes and the same outcome:

| Input representation | Spearman | precision@10 (random 0.054) | Myc rank |
|---|---|---|---|
| Observational CHO state features | +0.012 (p=0.87) | 0.00 | 110 of 176 |
| **Measured perturbation (molecule 1)** | **+0.348** (p=1.2×10⁻⁶) | **0.50** | **1 of 185** (true rank 1) |

Perturbation data transfer across product contexts; expression state does not
substitute for them. **Myc is used as a positive control**, not as something to
rediscover from expression. Note that the +0.348 row is an *empirical transfer*
of a measured value, not a fitted model: it needs a measurement as its input,
so it cannot score an untested gene. See `DECISIONS.md` §7b.

### 5a. The model the search actually uses (perturbation-aware)

Because the observational formulation failed, the down-direction estimate was
rebuilt rather than merely documented (`DECISIONS.md` §12b). The model is a
**k-nearest-neighbour regression over measured knockout outcomes**:

- similarity = expression correlation across the 35 fed-batch samples;
- predicted titre = correlation-weighted mean of the **k = 25** neighbours'
  *measured* titres, on the % of control scale;
- collapse risk = weighted fraction of those neighbours whose knockout
  abolished production;
- uncertainty = bootstrap over each gene's own neighbourhood.

It learns from measured perturbations, represents the intervention by the
measured outcomes of similar interventions, and needs only the target gene's
expression profile — so it **can score genes nobody has perturbed**.

| Out-of-fold (molecule 2, 176 genes, GroupKFold by gene) | Value |
|---|---|
| Spearman | **+0.185** (p = 0.014) |
| MAE | 24.4 points |
| precision@10 | **0.20** (random 0.057) |
| Myc rank | 120 of 176 |

**Why not a richer learner.** Adding the twelve observational features and any
flexible model drove performance back to zero (ridge −0.006, elastic net
+0.040, random forest +0.068, hurdle composite +0.017). With 176 labelled genes
a flexible model cannot find one informative input among twelve uninformative
ones. The parsimonious estimator was selected on out-of-fold Spearman;
**Myc was used to select nothing** and is recovered poorly, which is reported
rather than tuned away.

**Provenance is verified, not assumed.** `scripts/15_provenance_audit.py`
recomputes the model from the raw screen and matches it against the shipped
predictions (max difference 0.0 across 177 genes), and confirms the retired
observational model does *not* reproduce them (differs by up to 48.8 points).
Figure 2 shows that retired model and is labelled as superseded.

### 5b. Component C — CHO state to measured manufacturing phenotype

GSE30321 is 295 arrays from 121 CHO production cultures with nine bioprocess
variables measured on the same material as the transcriptome. Five estimators
competed for each phenotype against two baselines; the winner is whichever
predicted held-out cultures best.

| Phenotype | n arrays | Best model | Held-out ρ | Temperature-only baseline | Signature model (ρ, non-zero coefs) |
|---|---|---|---|---|---|
| specific productivity | 169 | **ridge** | **+0.777** | −0.206 | ridge (+0.777, 1775) |
| titre | 169 | **elastic net** | **+0.725** | +0.066 | elastic net (+0.725, 131) |
| growth rate | 225 | **random forest** | **+0.822** | +0.552 | elastic net (+0.774, 60) |
| cell viability | 237 | **random forest** | **+0.631** | +0.080 | elastic net (+0.515, 177) |
| specific ammonia | 145 | **random forest** | **+0.784** | +0.389 | elastic net (+0.752, 74) |
| specific lactate | 129 | **random forest** | **+0.783** | +0.594 | ridge (+0.736, 1775) |

Neither k-NN nor random forest was assumed: ridge wins on specific
productivity, elastic net on titre, random forest on the other four. All six
beat both the mean and the temperature-only baseline, so this is not the
37 °C/31 °C process shift being rediscovered. The random split is reported
alongside in `results/validation/gse30321_model_comparison.csv`; the gap to it
(e.g. +0.777 vs +0.854 on specific productivity) is the replicate leakage the
contiguous split avoids.

**It is observational.** No gene is perturbed anywhere in GSE30321, so it
enters as its own objective at its own evidence tier, never as a predicted
consequence of a perturbation. The direction a gene contributes comes from the
best *linear* model, because the ranking needs a sign and a permutation
importance has none; where a non-linear model predicted better, that is
reported above rather than hidden.

**It did not replace the secretory marker proxy, and should not.** An earlier
plan said it would. That was wrong: the proxy stands in for *product-quality*
support (folding, secretion), while Component C models *cell-state →
manufacturing behaviour*. GSE30321 contains no product-quality measurement of
any kind, so substituting one for the other would answer a different question.
What Component C did replace is the gap §9a had to report: growth, viability
and metabolism were descriptive-only or absent, and are now validated
objectives. The two axes are also not redundant — the state score correlates
with the existing observational producer-state score at only ρ = +0.213
(p = 0.056).

**Coverage is the real limitation.** GPL13791 carries 1,775 genes after probe
collapse. 1,209 match the project's gene universe but only **81 of the 340
candidate-pool genes**, so **3 of the 40 shortlist components** carry a score
on this axis. Programmes without it are ranked on the perturbation estimate
alone (μ = 0 for them) rather than given a placeholder.

## 6. Candidate genes and the combinatorial search

340 protein-coding genes qualify for the pool, each expressed in ≥30 of 35
samples and supported by at least one recorded reason (in the screen; a
consistent high-vs-low producer difference across all three molecules; a strong
fed-batch state shift; or strong secretory/proliferation module membership).

All unordered gene pairs are enumerated in all four direction combinations
(A↑B↑, A↑B↓, A↓B↑, A↓B↓), giving **230,520 programmes**, all of which are saved.

Because the screen perturbed one gene at a time, it contains **no measured
epistasis**. Effects are therefore combined **additively** in rank space, with a
co-expression-based redundancy term declared as a prior and swept in the
sensitivity analysis. **No candidate is described as synergistic.**

## 7. Evidence tiers — the core design principle

Two rules are applied consistently throughout:

> **A measured experimental value outranks a model prediction**, when it matches
> on gene, perturbation, phenotype and biological context. The model is used to
> extrapolate to genes that were never perturbed, not to overwrite measurements.

> **Missing evidence is never scored as zero risk or as positive evidence.** It
> is left empty and flagged.

Three ordered tiers are carried in every output table:
`measured_knockout_in_cho_screen` > `model_prediction_from_knockout_screen` >
`observational_transcriptomic_association`. Effects are ranked **within** tier
and never averaged across them.

This matters empirically. Across all 176 screened genes with features, **no
observational feature predicts the measured knockout effect** (all |ρ| < 0.13,
all p > 0.09). Myc is the clearest case: it is high in high-producing clones
(94th percentile), yet removing it *raises* titre. Association and perturbation
point in opposite directions (see `figures/fig07_observational_vs_causal.png`).

### 7a. Validation on known perturbations is not discovery of untested ones

These are two different claims and the outputs keep them apart. Candidates are
reported in three tiers (`scripts/09_evidence_tiers.py`, figure 8):

| Tier | Genes | Basis | Status |
|---|---|---|---|
| 1 evidence-supported | 163 | measured CHO knockout | measured |
| 2 model-predicted | 177 | never perturbed; extrapolated | **unvalidated** |
| 3 combinatorial | programmes | per-component labels | mixed |

**The model cannot defensibly extrapolate to untested genes, and this is
reported rather than hidden.** The formulation that works takes a *measured*
knockout effect as its input (Spearman +0.348, p=1.2e-6, precision@10 = 0.50,
Myc recovered at rank 1 of 185), so it cannot be applied to a gene nobody has
perturbed. The formulation that can be applied to such a gene is observational
and does not predict perturbation effects (Spearman +0.012, p=0.87). Of the 177
untested genes, 2 have a point estimate above the control titre and **0** have a
95% bootstrap interval clear of it.

The shortlist is therefore **not** padded with tier-2 genes to look more
predictive. The full tier-2 ranking is published separately and every row is
labelled `unvalidated_model_extrapolation`.

## 8. Product-quality integration

GDPa4 contains no CHO genetic perturbation, so it is integrated **at the
objective level only**. Comparing 160 bispecifics with 71 monospecific parents:

- thermostability degrades most (Tm1 by **1.53 pooled SD**, Tonset by 1.24);
- hydrophobicity worsens slightly (0.35);
- monomer purity, SEC purity and self-association are **not** worse.

This independently reproduces the GDPa4 preprint's own conclusion that
thermostability is the bispecific-specific liability. The mean positive penalty
(0.519 SD) sets the trade-off weight λ, which is then swept from 0 to 1.

`production_amount_mg` is **excluded** from the format comparison: every
monospecific was made at a fixed 10 mL scale while the bispecific scale is
unrecorded, so the ~4× difference reflects expression volume, not productivity.

### 8a. The measured assembly burden

A focused check for additional public bispecific product data integrated
nothing new — the release already here is the relevant one — but it found that
the project was underusing it. GDPa4 carries an **intact-MS purity**
measurement: the percentage of expressed material that is the intended
bispecific species rather than a mispaired or partially assembled one. Across
the 136 bispecifics that carry it:

| | |
|---|---|
| median intended species | **60.8%** |
| median misassembled | **39.2%** of expressed material |
| range | 4.5% – 88.9% |
| below 50% correct | **55 of 136 molecules** |

It exists for **no** monospecific parent, which is not a gap — a monospecific
IgG has no wrong pairing available to it. So it is **excluded from λ**, where
there is nothing to compare it against, and used within the bispecific cohort,
which is the cohort this project is about.
`results/validation/gdpa4_attribute_cohort_coverage.csv` enforces that in code
rather than by hand.

**It is a distinct axis, not a duplicate.** The strongest absolute correlation
between measured assembly and any attribute already in the objective is 0.342
(SDS-PAGE purity, ≤11.7% shared variance); against SEC %monomer 0.110, against
AC-SINS self-association −0.070, against Tm1 +0.021. Aggregation,
self-association and thermostability do not see mispairing.

**What is still missing.** No dataset anywhere in this project measures a
bispecific product-quality attribute as a function of a CHO host-gene
perturbation — the Myc knockout is the sole exception, and it is on different
molecules. Glycosylation profile, charge-variant distribution and per-species
pairing stoichiometry are absent entirely. See `DECISIONS.md` §15.

## 9. Ranking

Three objectives are written out individually before any combination: host
effect, product support, and viability. Pareto fronts are computed **within**
direction stratum. The composite is
`((1−λ)·pct(host) + λ·pct(product support)) · (1 − collapse risk)`.

The headline shortlist requires at least one component whose direction was
actually perturbed in CHO. No gene may appear more than three times, so the list
is usable as an experimental plan.

### 9a. Which objectives are actually implemented

Documentation is not implementation, so this table reports what the code does.

| Objective | Status | How it enters |
|---|---|---|
| Productivity (titre) | **objective** | `objective_host_effect`, rank within evidence tier, weighted `1−λ` |
| Viability / collapse risk | **objective** | `objective_viability`, multiplicative `(1 − risk)`; measured where the knockout was performed |
| Secretion / proteostasis | **objective** | `objective_product_support`, weighted `λ`; measured CHO product quality where it exists (Myc only), else the secretory/UPR correlation |
| **Growth / proliferation** | **objective** (was descriptive only) | via `objective_manufacturing_state`, weighted `μ` inside the host axis; validated at ρ = +0.822 held out |
| **Metabolism** (ammonia, lactate) | **objective** (was absent) | same axis; validated at ρ = +0.784 and +0.783 held out |

Growth and metabolism were promoted only once there was something to validate
them against. Until GSE30321 the only growth signal was correlation with a
proliferation marker module — observational, ungrounded, and never scored
against a manufacturing measurement — so it was reported and left out. It now
enters through a model that predicts measured growth rate on held-out
cultures, and metabolism enters for the first time.

The composite is
`((1−λ)·((1−μ)·pct(host) + μ·pct(state)) + λ·pct(product support)) · (1 − collapse risk)`
with λ = 0.519 from the measured GDPa4 format penalty and μ = 0.25 as a
declared cap — observational evidence may refine the order of candidates that
perturbation data already support, and may not outvote it. Both are swept,
together with the redundancy penalty, against the shipped setting.

**Shortlist stability, stated honestly.** Across the full sweep the overlap
with the shipped top-20 ranges 0–20 of 20. **λ dominates**: at λ = 0.5–0.75
(which brackets the measured 0.519) the overlap is 4–20, but at λ = 0 or λ = 1
it collapses to 0–1. That is the real trade-off this project is about — how
much product quality is weighted against host effect — and the shortlist
genuinely depends on it. μ matters much less (median overlap 9 at the shipped
0.25, 4 at μ = 1). Earlier versions of this table compared against whichever
corner the sweep visited first (λ = 0, μ = 0), an extreme that ships nothing;
it now compares against the setting actually used.

All four implemented objectives are written out individually before any
combination. Two Pareto fronts are reported: the three-objective front over
every programme, and a four-objective front including the state axis, computed
only among the 42% of programmes that have a score on it — filling the rest
with zero would make every programme off a 1990s array easier to dominate.

## 10. Validation

| Test | Result |
|---|---|
| Held-out genes | ρ = +0.238 (p = 1.7 × 10⁻⁵), R² = +0.008 |
| Cross-molecule transfer | ρ = +0.145 (p = 0.067) and +0.076 (p = 0.34) — **not significant** |
| Retrospective leave-Myc-out | observed rank 1/176; model rank **27/176** and **128/176** — **the model does not recover Myc** |
| Top 20 vs random pairs | p = 4.9 × 10⁻¹⁵ — but **partly circular** (same score selects and evaluates) |
| All genes, both model parts | ρ = +0.054 / +0.012 (**not significant**); predictions regress to the mean at both tails |
| Observational features vs measured effect | **0 of 22** tests significant (p < 0.05) |
| Is the Myc failure Myc-specific? | **No** — its rank shift is at the 85th–86th percentile of all genes |
| Perturbation → perturbation transfer (M1→M2) | ρ = **+0.348** (p = 1.2 × 10⁻⁶), precision@10 = **0.50**, Myc recovered at **rank 1** |

The retrospective test is the only non-circular external check, and the model
fails it. A full quantitative diagnosis
(`scripts/08_diagnose_generalization.py`) shows this is **not** a Myc-specific
failure but a general one: transcript-abundance and co-expression features
carry no marginal information about what happens when a gene is removed. The
limitation is in the **feature class**, not the validation design and not the
model family (five families performed alike). See `DECISIONS.md` §7 and §7a.
The model was **not** retuned against this result.

**How the model is therefore used.** Model-extrapolated effects for unperturbed
genes are kept — they are the only way to search beyond the 186 measured genes
— but they are flagged as having **no demonstrated predictive skill** and are
never presented as validated. The defensible contribution of this project is
the framework, the evidence tiering and the product-aware objective, not a
demonstrated ability to predict untested perturbations.

### What the available data do and do not support

| Task | Supported? |
|---|---|
| Prioritise a **new product context** for genes already perturbed | **Yes** (ρ = +0.348, precision@10 = 0.50, Myc at rank 1) |
| Predict the effect of perturbing an **untested gene** | **No** (ρ ≈ 0, 0/22 features significant) |
| Predict **combinations** | **No** (only single knockouts measured; no epistasis in the data) |

## 11. Limitations

- 186 labelled genes is a small supervised set; this is the binding constraint.
- The model has **no significant ranking ability across all genes**
  (ρ = +0.054 / +0.012) and cannot predict absolute titre (R² ≈ 0).
- It regresses to the mean: it finds neither production-abolishing knockouts
  nor production-improving ones, and the improving tail is what matters most.
- It does not recover the known top hit when that hit is held out, and this is
  a general failure rather than a Myc-specific one.
- Effects do not transfer significantly between the two antibody molecules.
- **No measured data exist for any activation (↑) perturbation.** Up directions
  rest on observational association, and overexpression toxicity is unmeasured.
- No measured epistasis exists; all combination effects are additive by
  assumption.
- GDPa4 cannot be linked to CHO genotype at sample level.
- Bauer Table S5 covers chemical and glycan attributes, not bispecific chain
  pairing or aggregation.
- The shortlist is sensitive to λ; the Pareto front is the more robust object.
- `effect_uncertainty_sd` is 0.0 across the shortlist because every grounded
  component there is a measured value, not a model estimate. The genuine
  uncertainty lies in the additivity assumption, the unmeasured activation arm
  and the pooled 4-day batch format of the screen — none of which that column
  captures.

## 12. Reproducibility

```bash
pip install -r requirements.txt
python scripts/01_download_data.py
python scripts/02_preprocess_data.py
python scripts/03_train_models.py
python scripts/04_combinatorial_search.py
python scripts/05_rank_candidates.py
python scripts/06_validate_models.py
python scripts/07_generate_figures.py
python scripts/08_diagnose_generalization.py
python scripts/09_evidence_tiers.py
python scripts/10_gene_count_audit.py
python scripts/11_perturbation_signal_test.py
python scripts/14_specification_diagnosis.py
python scripts/12_train_perturbation_model.py
python scripts/13_figure_perturbation_model.py
python scripts/15_provenance_audit.py
```

A single seed (`src/paths.py:SEED = 20260101`) governs every stochastic step.
All paths are relative to the repository root.

**Not tracked in this repository.** `data/raw/` holds third-party data and is
fetched by script 01 rather than redistributed here, since the Bauer et al.
supplementary tables are released under CC BY-NC-ND. Four large regenerable
outputs are also excluded: the bootstrap ensemble and the full programme,
pair-scoring and triple-gene tables, all rebuilt by scripts 04 and 05. The
ranked shortlists, evidence tables, validation results and figures they
produce are tracked.

## 13. Outputs

| File | Contents |
|---|---|
| `results/candidates/all_candidate_programs.csv` | all 230,520 programmes with every value used in ranking |
| `results/candidates/top20_candidates.csv` | shortlist with all quantitative values and evidence tiers |
| `results/candidates/candidate_evidence_table.csv` | per-gene evidence, dataset, accession, DOI, evidence type |
| `results/candidates/top20_{repress_repress,mixed,activate_activate}.csv` | per-stratum shortlists |
| `results/candidates/top20_candidates_tier_labelled.csv` | the same shortlist with tier and per-component evidence columns added |
| `results/candidates/tier1_evidence_supported_genes.csv` | 163 genes with a measured CHO knockout, ranked |
| `results/candidates/tier2_model_predicted_genes.csv` | 177 untested genes, model ranking, **labelled unvalidated** |
| `results/candidates/tier3_combinatorial_*.csv` | programmes per tier, each component labelled measured or extrapolated |
| `results/candidates/candidate_tiers_summary.json` | tier counts and the extrapolation-defensibility verdict |
| `results/models/` | model selection tables, fitted models, bootstrap ensemble |
| `results/validation/` | cross-molecule, retrospective, baseline and sensitivity results |
| `results/validation/generalization_diagnosis.json` | predicted vs measured across all genes, precision@k, Myc in context |
| `results/validation/generalization_by_effect_size.csv` | where the model fails, by measured effect size |
| `results/validation/feature_vs_perturbation_effect.csv` | each feature vs measured knockout effect (0/22 significant) |
| `figures/fig01…fig09` | PNG (300 dpi) and PDF |
| `data/metadata/gene_count_audit.csv` | provenance of every gene count, dataset by dataset |
| `results/models/perturbation_model_selection.json` | the perturbation-aware model, its validation and why simpler won |
| `results/validation/specification_diagnosis.json` | where the signal survives along the model chain |
| `results/validation/perturbation_signal_test.json` | the leakage-controlled k scan |
| `results/validation/provenance_audit.json` | proof the ranking uses the perturbation-aware model, not the retired one |

## 14. Future experimental validation

The candidates are **hypotheses**, not discoveries. The strongest basis for
bench testing is the measured evidence, not the model:

1. **Myc repression** — measured, reproducible across two complex formats, with
   measured product quality preserved. Already validated in bioreactors by the
   original authors in a different context; the contribution here is placing it
   inside a multi-objective, product-aware framework.
2. **Myc repression combined with a secretory/folding support arm** — the
   programme class the search favours once the GDPa4 thermostability penalty is
   taken into account. This is the natural experimental successor to the Week 2
   construct: repress the growth programme, support the folding programme.
3. Any activation arm must be treated as the weakest tier and tested with an
   explicit viability readout, because no dataset used here measures the cost of
   forcing a gene up.

## 15. Distinguishing claim types

Throughout this repository:
**observed data** (screen titres, GDPa4 assays, RNA-seq counts) ·
**derived quantities** (log fold changes, module correlations, pooled-SD
penalties) · **model predictions** (expected titre for unperturbed genes,
collapse probability) · **interpretation** (why a programme is plausible).
Every results table carries `evidence_tier`, `effect_source` and
`product_support_source` so the category of any number can be read directly.
