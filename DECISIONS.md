# Decision log

Every major methodological decision taken in this project, why it was taken,
what else was considered, and what it leaves unresolved. The log reflects the
analysis as it was actually performed, including two decisions that were made
only after an initial approach was found to be wrong.

---

## 1. Which dataset supplies the supervised labels

**Decision.** Bauer et al. 2022 arrayed CRISPR knockout screen
(`10.1093/synbio/ysac026`, PMC9700384), Supplementary Table S1: normalised
titre for 186 knocked-out genes in two CHO clones expressing two different
complex (difficult-to-express) antibody formats.

**Options considered.**
- *Shin et al. 2025 genome-scale CHO CRISPR screen* (`10.1038/s41597-025-04438-6`,
  SRP509673). Genome-wide (111,651 gRNAs, 21,585 genes) and it includes
  productivity-sorted populations, which would have been a far larger label set.
- *Genome-wide screens for other phenotypes* (fucosylation, hyperosmotic stress).
- *Transcriptomic datasets alone*, with no perturbation.

**Why selected.** It is the only public dataset found that measures, per gene,
the effect of a defined perturbation on the titre of a *complex antibody
format* in CHO, which is exactly the quantity this project wants to predict.
It also measures two different products, which allows product-context
dependence to be examined rather than assumed.

**Why alternatives were rejected.** Shin et al. deposit raw gRNA FASTQ only.
Their analysis repository (`github.com/Su-hyun-Kim/CHO_CRISPR_Screen`) contains
figure notebooks that read local files (`Alldata.txt`,
`rra_*.sgrna_summary.txt`) and a gRNA library design CSV
(`20190901_Final_CRISPRKO_Library_CHOK1_CHOS_corrected.csv`) that are **not** in
the repository. Without the library design file the FASTQ cannot be mapped to
genes, so no gene-level table could be reconstructed from the public release.
This is recorded as a limitation, not worked around. The other screens measure
phenotypes that are not product titre.

**Evidence.** Abstract and Methods of Bauer et al.; Table S1 contents verified
directly (187 rows = 186 target genes + one control row at exactly 100.0%).

**Limitations.** 186 genes is a small supervised set. The screen used *pooled*
single-gene knockout populations in a 4-day batch process, so values are
population averages, not clonal measurements.

---

## 2. What the screen's numbers mean, and the context they belong to

**Decision.** Table S1 values are treated as **percent of control titre**
(control = 100.0) for a knockout (loss-of-function) perturbation, measured in a
4-day batch screen. They are used only as the effect of a *down* perturbation,
and only against the matching molecule.

**Why this had to be checked.** The paper's abstract reports that Myc depletion
increased product expression ">40%", whereas Table S1 records 172.8% (molecule
1) and 214.5% (molecule 2). These are **not the same measurement**: the ">40%"
figure refers to validation in ambr15/ambr250 bioreactors, a different
experimental context from the screen. Conflating them would misstate both.

**Evidence.** Table S1 column headers read "molecule 1 [normalized titer, %]"
and "molecule 2 [normalized titer, %]"; the control row is exactly 100.0. The
Methods state 187 target genes screened in "a 4-day batch production process,
which mimics the conditions used in state-of-the-art bioprocesses", with titre
variation under 3% SD.

**Limitations.** Screen-scale effects need not reproduce at bioreactor scale;
the two Myc numbers above are a concrete illustration that they can differ.

---

## 3. Measured values take precedence over model predictions

**Decision.** For a gene-direction-molecule combination, the pipeline uses the
**measured** screen titre where one exists, and a model prediction only where
no appropriate measurement exists. The source is recorded per row
(`effect_source`, `evidence_tier`).

**The comparability test applied.** A measurement replaces a prediction only
when it matches on all of: *gene* (same Chinese hamster gene), *perturbation*
(knockout, i.e. the down direction), *phenotype* (normalised titre), and
*context* (CHO clone producing a complex antibody format, same molecule index).
If any of these differ, the measurement and the prediction are kept as separate
quantities rather than one overwriting the other.

**Worked example of keeping them separate.** The bioreactor ">40%" Myc result
is a measured value for the same gene and perturbation, but a different context
and process scale. It is therefore cited as supporting literature evidence and
is *not* substituted into the search.

**Why.** An experimental measurement of the quantity being modelled is stronger
evidence than a prediction of it. The model's purpose is to extend the search
to the ~16,500 CHO genes nobody has perturbed, not to re-estimate the 186 that
were measured.

**Why this was a correction.** The first implementation used model predictions
for every gene, including genes whose knockout had actually been measured. That
discarded real data in favour of a weaker estimate and was wrong.

**Limitations.** Measured and predicted effects are on the same nominal scale
but do not carry the same confidence; `evidence_tier` must be read alongside any
effect value. Screen values come from pooled populations and one batch format.

---

## 4. Missing evidence is never scored as favourable evidence

**Decision.** Where a quantity was not measured, it is left empty and flagged
(`risk_estimable`, `has_measured_product_quality`,
`n_directions_with_estimable_risk`). It is never filled with zero, and never
with an imputed value that would read as "safe" or "good".

**Why this was a correction.** In the first ranking, the collapse-risk term was
set to zero for activation (up) perturbations, because a knockout screen cannot
measure the risk of forcing a gene up. The composite multiplied by
`(1 - risk)`, so every activation programme scored a perfect viability of 1.0
and **all top 20 candidates were up/up pairs**. The least-evidenced tier won
purely because less was known about it. That is an artefact of what was
measured, not a biological result.

**How it was fixed.** Three changes: (a) objectives are ranked *within*
direction strata, never across them; (b) each stratum is reported separately
(`top20_repress_repress.csv`, `top20_mixed.csv`,
`top20_activate_activate.csv`); (c) the headline shortlist requires at least one
component whose direction was actually perturbed in CHO, so no candidate rests
on association alone. The Pareto front is likewise computed within stratum.

**Limitations.** Overexpression toxicity remains genuinely unmeasured for every
up direction. The activation stratum is reported for completeness and is the
weakest evidence in the project.

---

## 5. Evidence tiers, and why activation and repression are never averaged

**Decision.** Three ordered tiers, carried into every output table:

| Tier | Meaning | Source |
|---|---|---|
| `measured_knockout_in_cho_screen` | the perturbation was performed and titre measured | Bauer Table S1 |
| `model_prediction_from_knockout_screen` | model estimate for an unperturbed gene | this project |
| `observational_transcriptomic_association` | gene is associated with the productive state | GSE217637, GSE326386 |

Effects are converted to a rank **within** their tier before any combination.
They are never averaged on one physical scale.

**Why.** The down direction rests on measured or model-estimated knockouts. The
up direction rests only on the observation that a gene is higher in
high-producing clones and in the production phase. These are different kinds of
claim and combining them numerically would hide that.

**Evidence that this separation is necessary.** See decision 7: in this dataset
observational association carries essentially no information about the measured
perturbation effect.

---

## 6. Model choice, validation design, and uncertainty

**Decision.** A two-part (hurdle) model: a random-forest classifier for
production collapse, and an elastic-net regressor for titre among
non-collapsing knockouts. Expected titre is
`(1 - P(collapse)) * titre_if_no_collapse`. Cross-validation is `GroupKFold`
grouped by gene. Uncertainty is a 200-member bootstrap ensemble over genes.

**Options considered.** Single regressor on all rows; ridge, elastic net,
random forest, gradient boosting; ordinary k-fold; deep learning.

**Why selected.** The labels are strongly bimodal: a tight mode near the control
plus a small group of knockouts that abolish production. Across both molecules
only one gene each falls in the 25–50% band, so a 50% collapse threshold sits in
an almost empty region of the distribution rather than being imposed on a
continuum. Modelling the two regimes separately follows the data. Among the
regressors compared on identical folds, elastic net gave the best out-of-fold
rank correlation (ρ = +0.238) and the lowest MAE (9.63 vs 9.89 baseline).
Grouping by gene is required because each gene contributes one row per molecule.

**Why alternatives were rejected.** Ungrouped k-fold would place the two rows of
one gene on both sides of a split, leaking the label. Deep learning is not
defensible at n = 352 rows and 12 features. Gradient boosting was worse on the
same folds (ρ = +0.198, R² = −0.277).

**Metric choice.** Spearman ρ is the headline metric because the model is used
to *prioritise* genes. R² is reported alongside and is near zero: absolute titre
is not predictable here, and that is stated rather than omitted.

**Limitations.** The honest summary is a weak but statistically significant
ranking signal (ρ = +0.238, p = 1.7 × 10⁻⁵) and no ability to predict absolute
titre (R² = +0.008). The baseline's own rank correlation is a fold-wise
artefact of predicting each training fold's mean; MAE is the meaningful
comparison against it.

---

## 7. Diagnosis of the Myc leave-one-gene-out result

Under leave-one-gene-out, with every Myc row removed from both model parts,
Myc is ranked **27/176** (molecule 1) and **128/176** (molecule 2), while its
observed rank is **1/176** in both. This was examined before being labelled.

**What the model sees.** Twelve features, all transcriptional descriptors of the
gene in *unperturbed* CHO cells: mean and SD of expression, producer-vs-host
log fold change, late-vs-early fed-batch log fold change, correlation with the
secretory/UPR and proliferation modules, high-vs-low producer log fold changes
for three molecules plus their mean and sign consistency, and a molecule
indicator. **The target** is the normalised titre after knocking that gene out.
For a held-out gene the prediction therefore comes only from that gene's
expression behaviour; nothing about its own knockout is available.

**What the ranks mean.** Of the 176 screened genes, the position of Myc when
the model's expected titre is sorted from highest to lowest, with Myc excluded
from training.

**Is the test appropriate?** Yes. The model exists in this pipeline precisely to
estimate knockout effects for genes that were never perturbed, so holding a gene
out reproduces the intended use exactly. It is a strict form of that test
because Myc is the single most extreme positive in the dataset, so the overall
rank correlation across all held-out genes is reported alongside it rather than
the Myc result being treated as the only verdict.

**Which explanation the evidence supports.**

- *Not simply poor model performance.* The same held-out protocol gives a
  significant aggregate ranking signal (ρ = +0.238, p = 1.7 × 10⁻⁵).
- *Not an invisible gene.* Myc is not buried in the feature space: it sits at
  the 98.3rd percentile for producer-vs-host log fold change, 94.3rd for mean
  high-vs-low producer log fold change and 93.8th for mean expression.
- *The actual cause is a direction mismatch between association and
  perturbation.* The features place Myc among the genes that are **high in
  high-producing clones and high in producers**, which in this feature space is
  the signature of a gene whose removal should not help. The measured truth is
  the opposite: removing Myc **raises** titre to 214.5% of control. The feature
  class is not merely weak for this gene, it points the wrong way.
- *This generalises beyond Myc.* Across all 176 screened genes, no single
  observational feature predicts the measured knockout effect: mean high-vs-low
  producer log fold change gives ρ = +0.072 (p = 0.34) for molecule 1 and
  ρ = +0.127 (p = 0.09) for molecule 2, and producer-vs-host, module
  correlations and expression level are all non-significant (|ρ| < 0.13).
- *Limited biological transferability is a separate, also-real finding.*
  Cross-molecule transfer is non-significant (ρ = +0.145, p = 0.067 for
  M1→M2; ρ = +0.076, p = 0.34 for M2→M1), consistent with Myc's own rank
  differing sharply between molecules (27 vs 128).

**Conclusion.** The limitation is one of **feature representation, not of the
validation design and not of model fitting**: abundance and co-expression
features describe how a gene behaves in a productive cell, which is not the same
quantity as what happens when that gene is removed. The test is kept as it
stands and the model was **not** retuned to improve the Myc result, because
tuning against a known answer would destroy the only retrospective check
available. Decision 7a quantifies this across all genes. Figure 7 shows the
relationship directly.

---

## 7a. Quantitative diagnosis: what the model can and cannot generalise to

Myc alone cannot settle whether the problem is Myc-specific. The full
comparison (`scripts/08_diagnose_generalization.py`, outputs in
`results/validation/generalization_diagnosis.json`,
`generalization_by_effect_size.csv`, `feature_vs_perturbation_effect.csv`)
compares predicted with measured effects for **all 176 genes that have both**,
using out-of-fold predictions from both model parts combined.

**Predicted vs measured, all genes.**

| Molecule | n | Spearman ρ | p | MAE | precision@10 (random) | precision@20 | median rank shift |
|---|---|---|---|---|---|---|---|
| 1 | 176 | **+0.054** | 0.48 | 26.6 | 0.10 (0.057) | 0.20 | 48 |
| 2 | 176 | **+0.012** | 0.87 | 26.8 | 0.00 (0.057) | 0.20 | 50 |

On the full task the combined predictor has **no significant rank correlation**
with measured titre, and a median rank shift of ~48–50 positions out of 176,
i.e. close to random re-ordering. The earlier ρ = +0.238 (decision 6) was
measured on the *non-collapsed subset only*, i.e. the narrow central band of
the distribution; it does not survive being asked to rank all genes including
both tails. Both numbers are reported, and this is the more complete one.

**Performance depends systematically on effect size — the model predicts the
mean.** Predicted values sit in a narrow 71–84% band regardless of truth:

| Molecule | Effect bin | n | Mean observed | Mean predicted | MAE |
|---|---|---|---|---|---|
| 2 | collapsed <50 | 17 | 4.3 | 71.9 | 67.6 |
| 2 | reduced 50–90 | 35 | 82.2 | 75.2 | 15.6 |
| 2 | neutral 90–110 | 108 | 98.2 | 79.1 | 19.5 |
| 2 | increased ≥110 | 16 | 129.2 | 71.4 | 57.8 |

Error is smallest in the neutral band and largest at both tails. The model is
regressing to the mean: it cannot identify either the knockouts that abolish
production or the knockouts that improve it — and the improving tail is exactly
what a prioritisation tool must find.

**Myc is not an outlier among the failures.** Myc's rank shift (107 and 109
positions) sits at the **86th and 85th percentile** of all genes. Roughly one
gene in seven is mis-ranked by more than Myc. Myc is a conspicuous case because
it is the known top hit, not a uniquely mishandled one.

**The features carry no marginal signal about perturbation effects.** Across
22 feature-by-molecule tests, **zero are significant at p < 0.05**. The largest
association is `lfc_late_vs_early` at ρ = +0.131 (p = 0.084).

**Classification of the limitation**, against the four candidate explanations:

1. *A Myc-specific failure* — **rejected.** Myc's error is inside the
   distribution of all genes (85th–86th percentile), and the model fails
   equally on both tails generally.
2. *A general limitation in mapping observational cell-state features to
   perturbation effects* — **supported, and this is the primary cause.**
   ρ ≈ 0 across all genes, 0/22 features significant, tail performance at or
   below chance.
3. *A limitation of the available training data* — **contributing, but
   secondary.** 186 labelled genes is small. However, if the features carried
   signal that only needed more rows, the individual feature-effect
   associations would at least trend; they do not (all p > 0.08). More rows of
   the *same* feature class would therefore be unlikely to fix this.
4. *A limitation of model or feature design* — **supported, specifically the
   feature design.** Five model families were compared on identical folds and
   performed similarly, so the model family is not the binding constraint. The
   feature class is: transcript abundance and co-expression describe the state
   of a gene in a producing cell, not the consequence of removing it.

**Consequence for how the model is used.** Model-extrapolated effects for
genes that were never perturbed are retained in the search, because they are
the only way to reach beyond the 186 measured genes, but they are **flagged as
having no demonstrated predictive skill** and are never presented as validated
predictions. The headline shortlist requires a perturbation-grounded component
and reports how many candidates rest on a *measured* one. The project's
defensible contribution is therefore the framework, the evidence tiering and
the product-aware objective — **not** a demonstrated ability to predict the
effect of knocking out an untested gene.

---

## 7b. Is the modelling formulation itself right for the question?

**The question that forced this check.** The project aims to learn
`genetic perturbation → manufacturing phenotype`. Before concluding that the
weak performance in decisions 7 and 7a is a *biological* limit, it had to be
established whether the model is actually learning that relationship at all.

**What the model is actually learning.** The *target* is a perturbation
response (titre after knockout), but **every input feature is observational**:
transcript abundance and co-expression measured in *unperturbed* cells. The
formulation is therefore

> observational molecular state of gene X → response to perturbing gene X

which is a perturbation-response target reached through an observational
representation. It is not a perturbation-to-perturbation model.

**The alternative formulation the data do support.** The screen measured every
gene in **two** product contexts. That allows a genuinely perturbation-aware
question: does a *measured* perturbation effect in one product context predict
the effect in another? Both formulations are evaluated on the same genes and
the same outcome, so the comparison isolates the input representation.

| Input representation | Spearman | p | precision@10 (random 0.054) | Myc rank |
|---|---|---|---|---|
| Observational CHO state features | **+0.012** | 0.87 | **0.00** | 110 of 176 |
| **Measured perturbation (molecule 1)** | **+0.348** | 1.2 × 10⁻⁶ | **0.50** | **1 of 185** (true rank 1) |

**Myc as a positive control, not a discovery target.** Myc is the hit the
original authors carried into bioreactors, so it is the natural benchmark for
whether a formulation is fit for prioritisation. The perturbation-aware
formulation ranks Myc **1st**, exactly matching its true rank in the second
product context. The observational formulation ranks it 110th. Treating Myc as
a benchmark rather than as something to be rediscovered from expression alone
is the correct use of it.

**Conclusion, and what it changes.** The earlier interpretation was incomplete:
the failure is not primarily biological and not primarily a shortage of rows —
it is that **the observational representation is the wrong formulation for this
question**. Perturbation data transfer across product contexts; expression
state does not substitute for them.

A fully perturbation-aware model for *untested genes* would need
perturbation-derived features for genes outside the screen. The only public
resource that could supply them is the genome-scale CHO screen of decision 1,
which is unusable because its gRNA library design file is not released. **No
new model was forced**, because the data cannot support one.

**What the available perturbation data therefore allow, stated precisely:**

| Task | Supported? | Evidence |
|---|---|---|
| Prioritise a **new product context** for genes already perturbed | **Yes** | ρ = +0.348, precision@10 = 0.50, Myc recovered at rank 1 |
| Predict the effect of perturbing an **untested gene** | **No** | ρ ≈ 0, precision@10 ≈ 0, 0/22 features significant |
| Predict **combinations** | **No** | only single-gene knockouts were measured; no epistasis exists in the data |

This is why the ranking is anchored on measured effects (decision 3), why
model extrapolation is flagged as having no demonstrated skill (decision 7a),
and why the shortlist requires a perturbation-grounded component (decision 12).
Reported in `results/validation/formulation_comparison.json`.

---

## 8. Candidate pool

**Decision.** 340 protein-coding genes, each expressed in at least 30 of the 35
fed-batch samples and supported by at least one of: inclusion in the CRISPR
screen; a consistent high-vs-low producer difference agreeing across all three
independent molecules; a strong fed-batch growth-to-production shift; or strong
membership of the secretory/UPR or proliferation module.

**Options considered.** All 16,743 genes with features (would give ~1.4 million
programmes and a ~250 MB table, with most pairs having no supporting rationale);
only the 186 screened genes (would make the search no larger than what has
already been measured).

**Why selected.** It keeps every proposal traceable to a stated reason
(`selection_reasons`), while still searching well beyond what has been tested:
340 genes give 230,520 two-gene programmes against 186 single genes measured.

**Limitations.** The thresholds are quantile cut-offs (top 0.5%), so the pool
boundary is a modelling choice; genes just outside it are not considered.

---

## 9. How two-gene programmes are combined

**Decision.** Single-gene effects are combined **additively** in rank space,
with a redundancy term proportional to the absolute co-expression of the two
genes across the fed-batch time course, and collapse risks combined as
independent events.

**Why.** The screen perturbed one gene at a time. It therefore contains **no
measured epistasis**, and no interaction coefficient can be fitted from it. An
additive baseline is the only combination rule the data support. The redundancy
term encodes the expectation that two genes moving together across the whole
time course act on overlapping processes; it is declared a prior, not a fitted
interaction.

**Why alternatives were rejected.** Fitting `β3(A×B)` was considered and
rejected: with only single-gene labels, any interaction coefficient would be
unidentifiable and its value invented.

**Nothing is described as synergistic.** The word is not used for any candidate,
because the data cannot establish synergy.

**A note on the uncertainty column in the shortlist.** `effect_uncertainty_sd`
is 0.0 for every shortlisted candidate. This is not a missing value: the
bootstrap spread quantifies uncertainty in a *model* estimate, and after the
sign filter every grounded component of the top 20 is a **measured** screen
value, which carries no model uncertainty. The real uncertainty in these
candidates is not captured by that column: it lies in the combination
assumption (additivity), in the unmeasured activation arm, and in the fact that
screen values come from pooled populations in a 4-day batch.

**Limitations.** Real genetic interactions, buffering and non-additivity are not
captured. The independence assumption for collapse risk is almost certainly
wrong for genes in the same pathway, which would make combined risk
underestimated. The redundancy penalty is varied from 0 to 1.0 in the
sensitivity sweep.

---

## 10. Product-quality objective from GDPa4

**Decision.** GDPa4 is used to determine **which product axis is limiting for
bispecifics**, and that measured effect size sets the trade-off weight λ in the
composite. GDPa4 is never joined to the CHO data at sample level.

**Why.** GDPa4 contains no CHO genetic perturbation, so there are no matched
samples. Asserting a per-sample link between 160 bispecifics and 186 CHO gene
knockouts would be fabricating a relationship. What the data *can* answer is
which attributes degrade when a molecule is built as a bispecific.

**What was measured.** Comparing 160 bispecifics with 71 monospecific parents:
thermostability degrades most (Tm1 by 1.53 pooled SD, Tonset by 1.24), and
hydrophobicity worsens slightly (0.35), while monomer purity, SEC purity and
self-association are **not** worse in bispecifics. The mean positive penalty,
0.519 SD, becomes λ. This independently reproduces the conclusion of the GDPa4
preprint itself, that thermostability is the bispecific-specific liability.

**A comparison that was deliberately excluded.** `production_amount_mg` is ~4×
higher in bispecifics (11.16 mg vs 2.56 mg). Every monospecific was produced at
a fixed 10 mL scale and the bispecific scale is not recorded per antibody, so
this difference reflects expression volume, not host productivity. Using it as a
yield penalty would have asserted something the data do not support, so it is
excluded from the format comparison and used only within the bispecific cohort.

**Limitations.** The coupling from "bispecifics are thermostability-limited" to
"favour host programmes that support folding and secretion" is a reasoned design
choice, not a measured host-product relationship. λ is swept from 0 to 1.

---

## 11. Measured product quality overrides the transcriptional proxy

**Decision.** The product-support objective uses a **measured** product-quality
result where one exists for that gene and perturbation, and the transcriptional
proxy otherwise. The source is recorded in `product_support_source`.

**What exists.** Bauer Table S5 pairs control and Myc-knockout material across 7
molecules and 12 attributes (glycoforms, oxidation, deamidation, C-terminal
lysine loss, prolinamidation), 66 paired measurements. Myc is the only gene in
the candidate pool with such data.

**How the shift is quantified.** Each attribute's control-vs-knockout difference
is divided by the spread of that attribute **across the control molecules**,
giving a scale-free measure; the median is 0.39 SD, i.e. well within the normal
variation between molecules.

**Why not relative change.** Relative change is unusable for attributes whose
control value is near zero: `N-Gly_deamidated` moves from 0.0107% to 0.00129%,
a 100% "change" that is assay noise on a negligible signal, and it alone
dominated the median. This was found and corrected during the analysis.

**Scope limitation.** These are chemical and glycan attributes measured on the
same molecules in the same CHO clones. They do **not** measure bispecific chain
pairing or aggregation, so they support "this knockout does not degrade product
quality" only for the attributes listed.

---

## 12. Multi-objective analysis and the shortlist

**Decision.** The three objectives (host effect, product support, viability) are
written out individually before any combination. Pareto fronts are computed
within stratum. The composite is
`((1-λ)·pct(host) + λ·pct(product support)) · (1 − collapse risk)`, with λ from
decision 10 and then swept.

**Why viability enters multiplicatively.** A programme that stops the cell
producing cannot be traded off against product quality; it simply fails.

**Shortlist diversity.** No gene may appear more than three times in the top 20.
Without this cap a single strong gene paired with nineteen partners filled the
list, which is useless as an experimental plan. The cap changes which
programmes are listed, never their scores.

**Honest statement on stability.** Across the full sweep of λ (0 to 1) and
redundancy penalty (0 to 1.0), overlap with the reference top 20 ranges from 0
to 20 of 20. The shortlist is therefore **sensitive to the weighting**, and the
Pareto front, which does not depend on λ at all, is the more robust object. This
is reported rather than concealed by quoting only a favourable setting.

---

## 12a. Three candidate tiers, and whether extrapolation is defensible

**The problem this solves.** Decisions 3 to 5 make the ranking evidence-first,
and they succeed: every programme in `top20_candidates.csv` rests on a measured
CHO perturbation. That is the right outcome for a shortlist, but taken alone it
would hide the predictive question the project exists to ask, which is whether
genes that nobody has perturbed can be prioritised at all. A shortlist that is
100% measured is not evidence that extrapolation works; it is evidence that the
ranking refused to guess.

**Decision.** `scripts/09_evidence_tiers.py` reads the finished analysis and
splits the proposals into three tiers that are never merged into one list:

| Tier | What it is | Status |
|---|---|---|
| 1 evidence-supported | 163 genes with a measured knockout in the CHO screen | measured |
| 2 model-predicted | 177 genes never perturbed; score extrapolated | **unvalidated** |
| 3 combinatorial | gene × gene programmes, each component labelled | mixed, per component |

Every tier-3 row carries `component_A_support` and `component_B_support`
(`measured_perturbation`, `model_extrapolation`, `observational_only`) and a
`validation_status`. A programme with any extrapolated component is labelled
`partly_or_wholly_unvalidated_extrapolation`, whatever its other component
rests on. No extrapolated candidate is described as experimentally validated
anywhere in the outputs.

**Is extrapolation to untested genes defensible? No, and this is reported
rather than worked around.** Two independent lines of evidence:

1. *The formulation that works cannot be applied.* The perturbation-aware
   formulation transfers across product contexts (Spearman +0.348, p=1.2×10⁻⁶,
   precision@10 = 0.50, Myc recovered at rank 1 of 185). Its input is a
   **measured** knockout effect in molecule 1. For a gene nobody has perturbed
   that input does not exist, so this model structurally cannot score it. The
   only formulation that *can* score an untested gene is the observational one,
   and it does not predict measured perturbation effects (Spearman +0.012,
   p=0.87, precision@10 = 0.00; decision 7b).
2. *The extrapolations are compressed towards the mean.* Of the 177 untested
   genes, the point estimate exceeds the control titre for **2**, and the 95%
   bootstrap interval clears the control for **0**. The predicted distribution
   sits in a narrow band below control (median 77.4%) while the measured
   distribution spans 0–215% (figure 8A).

`candidate_tiers_summary.json` records
`"extrapolation_to_untested_genes_defensible": false` with this reasoning.

**Consequence for the shortlist.** `top20_candidates.csv` is kept exactly as
validated. It is **not** padded with tier-2 genes to make it look predictive,
because doing so would present extrapolations with no interval clear of control
as if they were discoveries. The tier-2 ranking is published in full
(`tier2_model_predicted_genes.csv`, all 177 genes, ordered) so the model's
predictive output is inspectable, and it is labelled
`unvalidated_model_extrapolation` in every row.

**The distinction this enforces.** Validation on known perturbations is not
discovery of untested perturbations. The Myc positive control demonstrates the
first and says nothing about the second. Both results are kept, side by side,
in figure 8.

---

## 12b. Rebuilding the model to be perturbation-aware

**Why this was necessary.** Decision 7b established that the model had a
perturbation-response *target* but purely observational *inputs*, and that this
representation carries no signal (Spearman +0.012, p=0.87). Documenting that
limitation was not enough: predicting the effect of a genetic intervention is
the project's scientific objective, so the modelling formulation had to match
it or be shown to be impossible.

**The question that had to be answered first.** Is there a representation of an
intervention that is (a) built from *measured* perturbation outcomes rather
than from expression level, and (b) still computable for a gene that nobody has
perturbed? Without (b) no model can serve the discovery objective, whatever its
accuracy on measured genes.

**The representation.** Network propagation. For a gene *g*, the measured
knockout outcomes of the *k* genes most co-expressed with *g* are aggregated.
These features describe what happened when genes functionally similar to *g*
were perturbed. They require only *g*'s own expression profile, which exists
for any expressed gene, so condition (b) holds.

**Leakage control, enforced in code.** A gene is never its own neighbour, and
each cross-validation fold rebuilds every neighbourhood from that fold's
training genes alone — training rows included. An earlier version filled each
row once, in the fold where it was tested, which let a training row carry
information about a gene held out in a *different* fold. That is indirect but
real leakage, and it was removed before any number below was recorded.

**Does the signal exist?** Yes (`scripts/11_perturbation_signal_test.py`). The
neighbourhood size was scanned before anything downstream was built:

| k | Spearman | p |
|---|---|---|
| 10 | +0.093 | 0.22 |
| **25** | **+0.203** | **0.0069** |
| 50 | +0.190 | 0.011 |
| 100 | +0.158 | 0.036 |

k = 25 was selected on out-of-fold Spearman. Myc was not consulted.

**Where the signal was being lost** (`scripts/14_specification_diagnosis.py`).
Feeding the propagated features into the existing hurdle architecture did not
help, which at first looked like a contradiction. Scoring the same genes on the
same folds at four points along the chain located the problem:

| Specification | Spearman | precision@10 |
|---|---|---|
| **propagated quantity alone, no learner** | **+0.186** | **0.20** |
| ridge on augmented features | −0.006 | 0.00 |
| elastic net on augmented features | +0.040 | 0.00 |
| random forest on augmented features | +0.068 | 0.00 |
| hurdle composite, augmented | +0.017 | 0.00 |
| hurdle composite, observational only | +0.012 | 0.00 |

The learners were not failing to find signal; they were drowning it. With 176
labelled genes and twelve observational features that are individually
uninformative (0 of 22 tests significant, decision 7a), a flexible model cannot
identify the one input that matters. **The parsimonious estimator is the
defensible choice, not the convenient one.**

**Decision.** The down-direction estimate now comes from a k-nearest-neighbour
regression over measured knockout outcomes (`src/propagation.py`):

* *predicted titre* = correlation-weighted mean of the k = 25 neighbours'
  measured titres, already on the screen's "% of control" scale;
* *collapse risk* = weighted fraction of those neighbours whose knockout
  abolished production, so risk is estimated from measurements rather than
  from a classifier trained on expression;
* *uncertainty* = bootstrap over each gene's own neighbourhood.

**Validation** (`scripts/12_train_perturbation_model.py`, molecule 2, 176
genes, GroupKFold by gene):

| Metric | Value |
|---|---|
| Spearman, expected titre | **+0.185** (p = 0.014) |
| MAE | 24.4 percentage points |
| precision@10 | **0.20** (random 0.057) |
| Myc rank | 120 of 176 |

**Myc, and what it says.** Myc was used to choose nothing: not k, not the
similarity measure, not the model, not a threshold. It is recovered poorly, and
that is reported rather than removed. The honest reading is that the model
captures a general ranking tendency but not this extreme outlier: Myc's
knockout raises titre to 214% of control, and its co-expression neighbours do
not behave that way. **A model tuned until it recovered Myc would no longer be
a test of anything.** The strongest Myc evidence in the project remains the
measured transfer from molecule 1 to molecule 2 (Spearman +0.348, rank 1 of
185) — and that is a measurement, not a prediction.

**What this changed downstream, and what it did not.** Tier 2 is now produced
by a validated model instead of an unvalidated one. Its conclusion is
unchanged: of 177 untested genes, 2 have a point estimate above the control
titre and **0** have a 95% interval clear of it. That conclusion is now much
stronger, because it comes from a model with demonstrated out-of-fold skill
rather than from one with none. The evidence tiers of decision 12a stand, and
no extrapolated candidate is presented as validated.

**Provenance, verified rather than assumed** (`scripts/15_provenance_audit.py`).
Rewiring a pipeline is not evidence that the rewiring took effect, so the claim
is checked against the artefacts instead of the source:

| Check | Result |
|---|---|
| Extrapolated titres equal the k-NN model, recomputed from the raw screen | **max difference 0.0** across all 177 genes |
| Falsification: do they equal the *old* observational model? | **No** — differs by up to 48.8 points |
| Shortlist effect values match the current effects table | 0 mismatches in 20 programmes |
| Any ranking output older than the effects table | none |

The second row is the one that matters: had the pipeline silently kept the
observational predictions, that difference would have been zero. Figure 2 is
labelled on its face as the superseded observational model, so it cannot be
mistaken for the deployed one.

---

## 12c. Measured evidence must govern risk, not only effect

**Found by audit, not by a failing test.** Decision 3 says a measured value
outranks a model prediction. The code applied that to the *effect* — a measured
titre replaced the model's — but not to the *risk*. For all 163 genes with a
measured knockout, the collapse probability entering the final ranking was
still the model's neighbourhood estimate.

**Why that was not harmless.** Checked against the measurements themselves:

| Evidence | Value |
|---|---|
| Correlation, model risk vs observed collapse (163 measured genes) | **0.141** |
| Non-collapsed knockouts carrying model risk > 0.1 | **59 of 146** |
| Knockouts that *did* collapse, given model risk < 0.3 | **17 of 17** |

Because the composite multiplies by `(1 − collapse risk)`, every one of those
59 genes was penalised against its own measurement, and all 17 genuine
production failures were excused. Myc, measured at 214.5% of control, carried a
model risk of 0.134 — a 13% penalty on a knockout observed to be safe.

**Decision.** For a gene whose knockout was performed, collapse is an
observation: risk is 1 if the measured titre fell below the 50% threshold and 0
otherwise. Model risk is used only where no measurement exists. This is one
line in `src/search.py` and it brings risk under the same rule as effect.

**Scope, stated honestly.** This correction was motivated by the
principle violation and by the three numbers above, which concern all 163
measured genes. Myc benefits from it, but Myc did not motivate it and no
threshold was chosen with reference to Myc. The fix would have been made in
exactly the same form if Myc were absent from the screen.

---

## 13. Baselines

**Decision.** The selected top 20 is compared with random gene pairs, with
pairing of the best single genes, and with the full set of grounded programmes.

**Result and its honest interpretation.** The top 20 scores far above random
pairs (Mann-Whitney one-sided p = 4.9 × 10⁻¹⁵) and contains a much higher
fraction of Pareto-optimal programmes (0.50 vs 0.002). This confirms the
selection is *internally consistent*, but it is **partly circular**: the top 20
is chosen by the same composite score the comparison uses. The informative
contrast is against single-gene pairing, which achieves a slightly higher mean
host effect (0.995 vs 0.967) but much lower product support (0.443 vs 0.827)
and viability (0.878 vs 0.959) — i.e. the combinatorial multi-objective search
buys product-quality support and viability, not raw predicted titre.

**Limitations.** No baseline here is an external validation. The only
non-circular retrospective check is decision 7, and the model fails it.

---

## 14. What was not done

- No new laboratory experiment was performed. Every candidate is a hypothesis.
- No causal claim is made from feature importance.
- The genome-scale CHO screen could not be used (decision 1).
- Up-direction (activation) effects were never measured by any dataset used.
- No model was tuned against the Myc retrospective result.

---

## 15. The bispecific product layer: what GDPa4 actually measures

A focused check was made for public data on bispecific assembly, correct
pairing, mispairing, aggregation, purity, glycosylation, charge variants,
stability, self-association or polyreactivity, with a view to integrating a
dataset the same day. The outcome is recorded in
`data/metadata/bispecific_product_data_check.csv` and
`results/validation/bispecific_assembly_check.json`.

**Nothing new was integrated, and that is the right answer rather than a
shortfall.** The release already in this project is the relevant one. What the
check did find is that the project was underusing it.

GDPa4 carries an **intact mass-spectrometry purity** measurement: the
percentage of expressed material that is the intended bispecific species
rather than a mispaired or partially assembled one. It exists for the 160
bispecifics and for **none** of the 71 monospecific parents, which is not a
gap in the data — a monospecific IgG has no wrong pairing available to it.

Two consequences follow, and both are now enforced in code.

**It cannot enter the format comparison.** The trade-off weight λ comes from
how much worse each attribute is in the bispecific format than in its
monospecific parents. An attribute with zero monospecific measurements has
nothing to be worse *than*. Including it would have manufactured a comparison.
`results/validation/gdpa4_attribute_cohort_coverage.csv` now records, per
attribute, how many molecules of each format carry it, and the attribute is
excluded from λ on that basis rather than by hand.

**It should be used within the bispecific cohort**, which is the cohort this
project is about. Across the 136 bispecifics with the measurement:

| | |
|---|---|
| median intended species | **60.8%** |
| median misassembled | **39.2%** of expressed material |
| range | 4.5% – 88.9% |
| below 50% correct | **55 of 136 molecules** |

This is the strongest quantitative statement the project can make about why a
bispecific host-engineering objective is worth having at all. It is not a
modelling result; it is what the assay says.

**Is assembly already captured by what the ranking carried?** It is not. The
strongest absolute Spearman correlation between measured assembly and any
attribute already in the objective is **0.342** (SDS-PAGE purity), at most
11.7% shared variance. Against SEC %monomer it is 0.110, against AC-SINS
self-association −0.070, against Tm1 +0.021. Aggregation, self-association and
thermostability therefore do not see mispairing. The project had been ranking
on axes blind to the one failure mode most specific to the format it targets.

**What is still missing, and cannot be fixed with public data.** No dataset
anywhere in this project measures a bispecific product-quality attribute as a
function of a CHO host-gene perturbation. The single exception is the Myc
knockout, whose measured quality attributes are on different molecules. The
product layer is therefore a **preference over product properties**, never a
predicted consequence of a genetic change, and that is how it enters the
ranking. Glycosylation profile, charge-variant distribution and per-species
pairing stoichiometry are absent entirely.

---

## 16. Component C: a validated state-to-phenotype model, and why it is not chained

GSE30321 is 295 Affymetrix arrays from 121 CHO production cultures with nine
bioprocess variables measured on the same material as the transcriptome. It
makes a state → manufacturing-phenotype relationship trainable, and it closes
the gaps decision 9a had to report as absent: growth was descriptive only,
viability came from the knockout screen alone, and metabolism did not exist.

**Why it is a separate component and not a second stage of the existing model.**
The intended chain was perturbation → cell state → manufacturing phenotype.
The middle link is not trainable from anything public: GSE221308 perturbs one
gene (Xbp1, 3 control vs 3 knockdown), and GSE144624 has thirteen knockout
genes but only two genotypes with RNA-seq, so gene effects are not separable
from each other. Component A and Component C therefore cannot be chained.
Chaining them anyway would mean asserting an untrained link, so they stand as
two objectives over the same candidates instead.

**Why it is observational, and what that costs.** No gene is perturbed
anywhere in GSE30321. The component says that cultures in which a gene sits
high are cultures that manufacture well. It does not say that raising the gene
makes a culture manufacture well. Decision 7 is the standing warning: Myc is
high in high producers and knocking it *out* raises titre. Association and
perturbation point opposite ways for the project's own best-known gene. So the
component is carried as its own objective, at its own evidence tier, and a
measured perturbation always outranks it.

**The validation split, and why it is contiguous.** GEO deposits no culture
identifier for this series, so the 121 cultures cannot be recovered exactly.
Replicate arrays of one culture are adjacent in the deposited order — visible
directly in the phenotype table, where samples run in blocks of two or three
with near-identical titre, growth rate and temperature — so folds are
contiguous segments of that order and whole segments are held out together. At
most seven of the 121 cultures can straddle a boundary. I attempted to recover
the culture blocks by grouping consecutive samples on their phenotype vectors
and did not use the result: no threshold reproduced the depositors' count of
121, and tuning one until it did would have been fitting the grouping to a
number. The random split, which does split replicates, is reported alongside
every model as the optimistic bound, so the cost of getting this wrong is
visible rather than assumed away.

**Model choice was empirical, not assumed.** Five estimators compete for every
phenotype — ridge, elastic net, random forest, histogram gradient boosting and
k-NN — against two baselines: predicting the mean, and predicting from culture
temperature alone. The temperature baseline matters because this series mixes
37 °C growth with 31 °C production holds; a transcriptome that only recovered
the temperature shift would look predictive and teach nothing. Winners and
scores are in `results/validation/gse30321_model_comparison.csv`.

**Why the signature comes from a linear model even where a non-linear one
predicts better.** The ranking needs a *signed* statement per gene: does more
of this gene accompany better manufacturing, or worse? A permutation
importance has no sign and would have to be given one. So the coefficients are
taken from the best-performing linear model, the better non-linear score is
reported rather than hidden, and the gap is a stated limitation.

**Phenotypes that failed validation contribute nothing.** A phenotype enters
the objective only if its linear model beat both baselines, and it then
contributes in proportion to its held-out Spearman. A phenotype the model
could not predict is dropped rather than contributing noise with a confident
sign.

**Genes off the array get no score, not an average one.** GPL13791 carries
1775 genes after probe collapse, so most of the candidate pool has no score on
this axis. Those candidates are ranked on the perturbation estimate alone —
μ is set to zero for them. A mid-range placeholder would read as neutral
evidence where there is none, and would shift them against candidates that
really were measured as mid-range.

**Why μ is a declared cap and not a calibration.** It was tempting to set the
weight from the ratio of the two components' held-out correlations. That would
be wrong: Component A predicts a gene's knockout outcome and is scored per
gene; Component C predicts a culture's phenotype and is scored per culture.
The two numbers are not on one scale and their ratio means nothing. μ is
therefore a declared preference — observational evidence may refine the order
of candidates that perturbation data already support, and may not outvote it —
set to 0.25 and swept from 0 to 1 alongside λ and the redundancy penalty, with
the shortlist's stability across the sweep reported.

**MYC** is present on this array. It was neither weighted, excluded nor
consulted at any point in model selection.

**One runtime compromise, recorded because it is not free.** Elastic-net
coordinate descent on 1775 correlated predictors spends almost all of its time
at the near-unpenalised end of the penalty grid. With `alpha` down to 0.01, one
phenotype took longer to fit than the other five together, so that end of the
grid was dropped and the convergence tolerance loosened. The cost is
measurable: on specific productivity elastic net reaches ρ = +0.759 with the
full grid and +0.618 without it. Ridge reaches +0.777 either way and is the
selected model either way, so **the choice between model families is
unchanged** — but elastic net is handicapped by this and its reported score
should be read as a lower bound, not as its best achievable performance.

---

## 17. What adding Component C did to MYC, reported rather than tuned away

Before Component C, programmes containing a Myc knockout sat at ranks 3, 7 and
8 of the shortlist. After it, the best Myc-knockout programme is at rank
**2,099** of 26,016 eligible programmes, and the best programme containing
Myc at all is **Mcm7 down + Myc up** at rank 708 — the *opposite* direction
from the one that was measured.

Nothing was changed to produce this and nothing was changed to undo it.

**Why it happens.** The validated state model gives Myc a manufacturing-state
score of **+0.942**, among the highest in the pool: cultures in which Myc sits
high are cultures that produce well, grow fast and stay viable. Knocking Myc
out therefore scores **0.029** on that axis — the worst band — while scoring
**0.985** on the measured host-effect axis, because its knockout raises titre
to 214.5% of control, the strongest measured effect in the screen. At μ = 0.25
the state term outweighs the difference.

**Is the measurement being overwritten?** No, and this was checked rather than
asserted. Provenance check 3b confirms all 326 measured gene-direction rows
carry the screen's own titre and a collapse flag that matches it, with zero
discrepancies. Myc's measured single-gene rank is still **1 of 340** on the
perturbational axis. What changed is that a second, different objective —
growth, viability and metabolic state — now disagrees with the first, and the
composite reports the disagreement instead of hiding it.

**Is the disagreement biologically sensible?** It is. Myc drives
proliferation, so removing it is expected to cost growth, and the state model
says exactly that from data in which Myc was never perturbed. This is the
project's recurring lesson from decision 7, now in a third form: association
and perturbation point in opposite directions for this gene, and a
multi-objective ranking that weighs both will demote it.

**One thing that is not defensible, and is flagged as such.** The programmes
containing Myc *up* outrank those containing Myc *down*, even though the up
direction has no measurement anywhere and the down direction has the best one
in the project. The ranking does not claim the up direction is measured — it
carries `min_evidence_grade` 1 and the observational tier label throughout,
and the shortlist filter still requires a measured or model-grounded
component. But a reader scanning by rank alone would draw the wrong
conclusion.

Two things were done about it, and one deliberately was not:

- The manufacturing-state axis is now ranked within evidence grade as well as
  within stratum, so an observational candidate is ordered against other
  observational candidates. **This did not reverse the Myc ordering** — it
  moves composite scores by less than 0.001 and changes no shortlist member.
  It is kept because the normalisation is right, not because it fixed this.
- Whether the two axes were double-counting the same observational signal was
  tested: the state score correlates with the existing producer-state score at
  ρ = +0.213 (p = 0.056), so they are largely independent and the up direction
  is not being scored twice for the same reason.
- **μ was not retuned, and no Myc-specific rule was added.** Lowering μ until
  Myc came back would have been fitting the objective weight to one gene,
  which is the one thing this project has refused to do throughout.

**How to read it.** Myc remains the positive control for the perturbational
layer, where it ranks 1 of 340. It is not a recommended programme under the
four-objective composite, and the reason is stated: its knockout buys titre at
a predicted cost to growth and viability that the project can now, for the
first time, quantify.

---

## 18. What the bispecific assembly measurement does and does not enter

The intact-MS purity measurement does **not** enter the per-gene objective,
and could not be made to without inventing something.

It is a per-antibody measurement. Nothing in it, or anywhere else in the
public record, links an antibody's assembly fidelity to a CHO host gene. To
put it into the gene ranking, a mapping from "this bispecific assembles badly"
to "this CHO gene should be perturbed" would have to be asserted. There is no
dataset supporting such a mapping, so none is asserted.
`results/validation/gdpa4_attribute_cohort_coverage.csv` records that the
attribute has 136 bispecific and **zero** monospecific measurements, and the
format-penalty table shows its penalty as empty rather than as a number.

Where it does enter is the interpretation of λ, and the effect is not
cosmetic.

λ is the mean positive format penalty over attributes measurable in **both**
formats. On the assembly axis those are SEC %monomer (−0.128 SD) and SEC-HPLC
purity (−0.107 SD) — both of which say bispecifics are *not* worse. Yet intact
MS says 39.2% of expressed bispecific material is misassembled at the median.
There is no contradiction: **SEC measures aggregation, and a mispaired species
is still a monomer.** No attribute that can be compared across formats can see
mispairing at all.

So λ = 0.519 is driven almost entirely by thermostability (Tm1, 1.53 SD) and
should be read as a **lower bound** on the bispecific product burden: the
single largest format-specific liability is invisible to every attribute that
enters it. The λ sweep is therefore not a formality — the shortlist changes
substantially between λ = 0.25 and λ = 0.75, and the measured assembly burden
is an argument for the upper part of that range rather than the lower.

One further measured point, within the bispecific cohort: correct assembly
correlates **positively** with production yield (ρ = +0.234, p = 0.006 against
mass produced; +0.200, p = 0.019 against concentration). Pushing yield does
not appear to cost correct assembly in this library, which supports rather
than undermines the project's premise that raising host productivity is worth
pursuing for a difficult format.

---

## 19. Pair-scoring formulation: absolute co-expression is kept

Three alternatives to the redundancy term were computed in full and compared
against the shipped ranking (`scripts/22_compare_pair_scoring.py`). The
decision is to **keep formulation A**: the penalty stays proportional to
`|corr(A, B)|`. Nothing in the pipeline changed as a result, because A is what
was already running; the comparison exists so that the choice is a decision on
the record rather than an unexamined default.

Formulation A was first made to reproduce the shipped `redundancy_adjustment`
exactly, asserted in code to within 1e-6. Without that the comparison would
have been measuring a reimplementation rather than the pipeline.

| | Shortlist overlap | Composite rho vs A | Myc KO best rank | Mean abs corr in shortlist |
|---|---|---|---|---|
| **A**, penalty on `abs(corr)` | 20/20 | +1.0000 | 2,100 of 26,016 | 0.100 |
| B1, penalty on `max(corr, 0)` | 8/20 | +0.9992 | 2,233 | 0.254 |
| B2, penalty on `max(coherence, 0)` | 10/20 | +0.9981 | 1,766 | 0.124 |
| C, A plus a module prior | 20/20 | +0.9991 | 2,103 | 0.100 |

where `coherence = corr(A, B) * sign(direction A) * sign(direction B)`.

**Why the signed formulation was rejected.** Not because it changes little --
it changes 10 to 12 of 20 shortlist members -- but because nothing supports
the change. There are no measured double perturbations anywhere in this
project, so no formulation can be preferred on evidence; all of them are
priors, and the choice has to rest on biological reasoning.

That reasoning goes against the signed version:

- B1 reads the sign off the raw correlation, which ignores the directions the
  programme imposes. For a repress/repress pair, `corr > 0` is redundancy. For
  a mixed pair -- one gene down, one up -- `corr > 0` means the programme is
  pulling a co-regulated pair apart, which is antagonism, not redundancy. B1
  penalises that as redundant while exempting the anti-correlated case, which
  is the coherent one. The effect is visibly circular: B1 raises the
  shortlist's mean absolute co-expression from 0.100 to 0.254 and its mean
  signed correlation to -0.163, filling the list with the anti-correlated
  pairs it stopped penalising.
- B2 uses the quantity that does carry meaning, the direction-aware
  coherence. But penalising only its positive part exempts the 50.0% of pairs
  with negative coherence, and those are the programmes that oppose
  themselves on a shared axis.

So `abs(corr)` is defensible, though by accident rather than by design: both
redundancy (`coherence > 0`) and antagonism (`coherence < 0`) warrant a
discount, and the absolute value applies one coefficient to both. That
conflation of two distinct biological situations is a real weakness of the
formulation and is recorded as such. It is not fixed by changing a sign; it
would need two separate terms, which is a change in model structure. That
extension was offered and not taken, so the single term stands.

**Why the module prior was rejected: it is structurally inert.** Of the
26,016 programmes eligible for the shortlist, **0** are complementary (one
secretory/UPR gene and one proliferation gene) and **0** are same-module. All
26,016 fall in `no_clear_relationship`. The shortlist is therefore identical
at every gamma from 0 to 0.5.

The cause is not the scoring design. All 7,500 complementary non-activation
pairs have a negative predicted down-component effect, from -1.1 to -100.0,
and fail the eligibility rule that the grounded component must not be
predicted to lose titre. And the root cause is that only **7 of the 100**
module genes were ever CRISPR-screened: those genes entered the candidate pool
*because* of their module membership, which is a criterion for genes the
screen did not touch, so their knockout effects are k-NN predictions rather
than measurements.

**The complementarity idea is blocked by missing perturbation data on exactly
the genes the modules name, not by where the term sits in the score.** Adding
it would be a declared preference over a region of the search the eligibility
rules already exclude. Weakening that filter to make room for it was
considered and refused: the filter is what keeps unmeasured, near-neutral
predictions out of the shortlist, and loosening it to let a prior take effect
would be arranging the evidence around the method.

One narrower option is recorded as available and not taken: 7,836 of the
26,016 eligible pairs contain exactly **one** module gene, and five module
genes do reach the shortlist (Arrdc3, Dram1, LOC100751044, Mtrfr, Septin10),
all as activation components. A one-sided term -- does this programme touch
the secretory axis at all -- would have real coverage, unlike the two-sided
complementarity term.

**What remains interpretation rather than quantification.** Pathway and
network relationships stay an interpretation layer. No pathway, network, GO or
protein-interaction resource for *Cricetulus griseus* is used anywhere in this
project, and `data/raw/ncbi/` holds only symbols, synonyms, descriptions and
gene types. Co-expression is currently serving as the single proxy for pathway
relationship, functional similarity and redundancy at once. That is the
weakest joint in the pairwise design, it is documented here, and no pathway
claim is made from it.

The comparison outputs are kept alongside the shipped results rather than
replacing them: `results/validation/pair_scoring_formulation_comparison.json`,
`results/validation/pair_scoring_stability.csv`,
`results/candidates/pair_scoring_shortlist_{A,B1,B2,C}.csv` and
`results/candidates/pair_scoring_relationship_terms.csv`.

---

## §20 — Biological circuit interpretation kept as a separate layer (2026-12-06)

**Decision.** The biological annotation of candidate programmes is an
interpretation layer written to new files. It does not enter the objective, the
composite score, the Pareto fronts or the ranking, and the validated pipeline
was not rerun.

**Why it is a layer and not a term in the score.** §19 recorded that no curated
pathway, network or interaction resource exists for *Cricetulus griseus*, and
that the one module annotation the project does have is structurally inert in
the eligible pool (item 6.17). Nothing has changed about that. The annotation
here is established gene function entered by hand — 39 of the 43 candidate
genes, with a confidence grade each. Hand-entered knowledge can legitimately
decide what to present and what mechanism to propose. It cannot legitimately
move a candidate up a ranking, because there is no held-out quantity against
which the move could be checked.

**How the three levels are kept apart.** The column prefix is the contract, in
every file `scripts/23_biological_circuit_interpretation.py` writes:
`measured_*` experimental perturbation outcome, `pred_*` model prediction,
`data_*` computed from transcriptomic data in this project (observational),
`bio_*` hand-assigned literature interpretation. A reader can delete every
`bio_*` column and be left with exactly the validated numbers.

**Proof that nothing moved.** All 70 rows across the four source candidate
files were relocated in the interpretation output and compared on
`composite_score`: maximum difference **0.0**.

**Classification rules are declared, not fitted.** Six rules in a fixed order
(unannotated component → declared known molecular link → shared declared
pathway axis → shared module → declared complementary module pairing → none),
over 23 declared links and 9 declared complementary module pairings, each with
its mechanism and a confidence grade. A different declaration would give
different classes, and the script says so.

**A bias that is recorded rather than removed.** The known-link table was
written while inspecting which pairs appear at the top of the candidate
reports, so pairs near the top received more attention than pairs further
down. The relationship-class counts are therefore **not** an unbiased
enrichment statistic, and the summary JSON, the checklist (item 9.9) and this
entry all state that they must not be read as evidence that high-ranking
programmes are more biologically coherent than low-ranking ones. Removing the
bias would require annotating all 26,016 eligible pairs blind, which the
hand-entry method cannot deliver.

**Still no interaction claim.** `interaction_tested: false`. The project holds
no combinatorial perturbation measurement, so no pair is described as
synergistic or epistatic. "Functionally connected at different nodes" is a
statement about two genes' known roles, not a prediction about a double
knockout.

**Three-gene search deliberately not started** (user instruction, same date).

---

## §21 — Three-gene exploration kept off the validated scale (2026-12-06)

**Decision.** A three-gene design-space exploration was run as a new layer
(`scripts/24_three_gene_exploration.py`, four new `triple_*` files). No model
was trained. The validated two-gene outputs are byte-identical after the run,
and all six provenance checks still pass.

**No triple-outcome model, and why that is not a shortcoming.** The project
holds no experimental three-way perturbation label. A model of triple outcomes
could therefore be neither fitted nor validated, so one was not built.
Components A and C were reused through their written per-gene outputs, and the
two-gene combination rule was extended by one component instead.

**Triple scores are not on the two-gene scale.** The composite ranks each
objective as a percentile within the search population. The triple population
(39 genes, 8 direction combinations, 73,112 programmes) is a different
population from the two-gene search, so a triple composite of 0.975 and a pair
composite of 0.975 do not mean the same thing. Every row written carries
`comparable_to_two_gene_composite = false`, and the two rankings are never
merged.

**The gene set was chosen by rule, not by score.** All 39 annotated genes from
the two-gene candidate reports were used. Picking the highest-scoring genes and
then reporting that the resulting triples score highly would have been
circular. The four unannotated LOC loci were excluded, because a locus with no
module cannot be assessed on module composition — which is the whole purpose
of the triple layer.

**The extension has one free choice, and it matters.** The pairwise redundancy
term can be averaged over the three constituent pairs or summed. Mean is
primary: it reduces exactly to the validated pair formula at two components,
and it keeps the penalty from growing with set size (summing would make part of
the penalty a measure of how many components a programme has rather than how
redundant they are). This is not a cosmetic choice — only **11 of the top 20**
triples are shared between the two settings — so every selected circuit is
reported with its rank under both.

**Eligibility was tightened on purpose.** The two-gene code tested only the
first down component for a non-negative effect. With up to three down
components that shortcut is not well defined, so here every grounded down
component must be non-negative: 73,112 → 63,973 → 23,863. The difference from
the two-gene code is recorded rather than silently reproduced.

**An error corrected during the run.** The first draft of the circuit-intent
text read "knock out Akt1 to raise biosynthetic drive and growth capacity".
That asserts the knockout moves the module favourably, which no dataset here
supports — the project measures a gene's effect on titre, never the
module-level consequence of perturbing it. The text now names the lever each
component acts on and states explicitly that the module-level consequence was
not measured.

**What the proxy does to the top of this search.** At λ = 0.519 over half the
weight sits on product support, which for most genes is a transcriptional
proxy. `Serpine1 up` is observational only with proxy support 0.92, and it
appears in 5 of the 11 selected circuits. Rather than suppress it, the
selection includes a fully measured category (1,140 of 23,863 eligible triples
have all three components measured) and a measured-plus-predicted category so
the ranking can be seen with the proxy-carried candidates excluded.

**Still no interaction claim.** `interaction_tested: false`. Every file is
labelled EXPLORATORY / DESIGN HYPOTHESIS. The validated two-gene analysis
remains the primary result.
