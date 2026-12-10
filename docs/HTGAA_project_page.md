# Programming the CHO Production State

### AI-guided discovery of combinatorial genetic programs for bispecific-antibody manufacturing

**Jennifer Zayetsy Almeyda Tejada**
Bioinformatics Group in Multiomics and Immunology, NY
How To Grow Almost Anything 2026 — Final Project

---

> **In one sentence.** I use computational analysis to identify CHO genetic
> programs associated with desirable production states, then propose an
> inducible genetic switch that could move the cell from growth into a
> programmable recombinant-protein production state.

**The logic of the project runs in one direction**, and it is worth stating
before anything else, because the chronology of the coursework could suggest
the opposite:

```
biomanufacturing problem
   → define the desirable production state
      → use CHO data + computational analysis to identify candidate genetic programs
         → translate the desired state into an inducible circuit
            → future experimental validation
```

This is **not** a project that built a circuit and then looked for genes to
justify it. The Homework 2 construct exists and is preserved, but its role here
is as the *implementation layer* for a state defined by the data — and where
the data cannot speak to a choice in that construct, §7 says so plainly rather
than claiming retrospective support.

**This project is entirely computational.** No laboratory experiment was
performed for it. Every candidate program on this page is a hypothesis for
future testing, and the page is written so that a reader can tell, line by
line, which numbers are measurements, which are model outputs, which are
observational associations, and which are biological interpretation.

---

## 1. The problem

Complex antibody formats — bispecifics, multispecifics, fusion proteins — are
the growth area of the biologic pipeline and the hardest things to make. They
are routinely described as *difficult-to-express* (DTE): the same CHO host that
produces several grams per litre of a conventional IgG1 may produce a small
fraction of that for a bispecific built from the same arms.

The reason is not one bottleneck. A bispecific asks the cell to do several
things it was never selected to do at once: transcribe and translate more
distinct chains, fold and disulfide-bond them correctly, assemble the *intended*
pairing rather than one of the mispaired alternatives, and secrete the result
without triggering a terminal stress response.

The scale of the assembly problem is measurable. In the GDPa4 bispecific
developability release, across the 136 bispecifics that carry an intact-mass
purity measurement:

| | |
|---|---|
| median intended bispecific species | **60.8%** of expressed material |
| median misassembled species | **39.2%** |
| range | 4.5% – 88.9% |
| molecules below 50% correct | **55 of 136** |

So roughly two-fifths of what the cell makes, in a typical case, is not the
product. That burden is created inside the host cell, which is where this
project intervenes.

## 2. Why CHO

Chinese hamster ovary cells are the industry's default mammalian host: they
perform human-compatible glycosylation, grow in suspension in chemically
defined medium, scale to production bioreactors, and have a long regulatory
track record. They are also unusually well served by public data — arrayed
CRISPR screens, fed-batch transcriptomic time courses, clone panels, and
production-culture arrays with measured bioprocess variables all exist in the
public archives. That combination is what makes a *data-driven* host-engineering
question answerable at all.

## 3. The desired production cell state

The engineering target of this project is not a gene. It is a **cell state**.

A CHO cell making a bispecific antibody has to satisfy five demands
simultaneously:

| Dimension | What it means for manufacturing |
|---|---|
| **Host fitness** | The cell must still divide well enough to reach and hold a high viable-cell density. |
| **Metabolic state** | Nutrient and energy handling must support biosynthesis without accumulating ammonia and lactate. |
| **Secretory capacity** | ER folding, chaperone availability and vesicular trafficking must keep up with the secretory load. |
| **Proteostasis** | Misfolded and mispaired species must be cleared, and the stress response kept below the point where it shuts the cell down. |
| **Product quality** | The material that leaves the cell must be the intended species: correctly assembled, monomeric, thermostable. |

**These demands trade off against each other.** Pushing any single one as hard
as possible costs another. More growth competes with biosynthetic capacity for
production; more secretory flux raises folding stress; more aggressive
stress-response induction eventually arrests the cell. The engineering target
is therefore a **balanced production state**, not a maximised one, and the whole
scoring framework in this project is multi-objective for that reason.

A note on wording that applies throughout this page: the goal on the
proteostasis axis is **sufficient proteostasis capacity to support the
secretory load without excessive cellular stress**. Where a gene or a module is
nominated on this axis, the correct statement is that it **represents a
proteostasis-related engineering lever**, not that it "will improve protein
folding". Nothing in the data used here measures folding efficiency directly.

## 4. Growth versus production

The second premise is temporal. The state that builds biomass and the state
that makes protein are not the same state, and a cell held permanently in
either one is suboptimal.

Industrial fed-batch practice already exploits this implicitly: cultures are
grown to density and then shifted — commonly by lowering temperature — into a
slower-growing, more productive phase. That shift is a *process* intervention
applied to the whole bioreactor.

The proposal here is to make the same transition a **genetic** one, under
explicit control:

```
GROW                      INDUCE                    PRODUCE
expansion phase           +doxycycline              production phase
---------------------->   ---------------------->   --------------------
biomass accumulation      the switch flips          secretory and
viability, proliferation                            biosynthetic capacity
production-state module                             engaged; growth
is OFF                                              demands relaxed
```

This is an **engineering hypothesis**, not a demonstrated mechanism. No
experiment in this project, and none in the public data it uses, measures a
genetically induced growth→production transition in CHO. What the data do
support is that the growth-phase→production-phase axis is a real, measurable
transcriptomic axis (the late-versus-early fed-batch log fold change is one of
the cell-state features used), and that repressing a core growth driver can
raise titre (see §6).

---

## 5. The computational framework

The framework has four separable components, deliberately kept apart so that
no weak evidence is laundered into a strong claim.

```
+-----------------------+   +-----------------------+   +-----------------------+
|  A. PERTURBATION      |   |  C. CELL STATE ->     |   |  D. PRODUCT           |
|     EVIDENCE          |   |     MANUFACTURING     |   |     OBJECTIVE         |
|  measured CHO         |   |     PHENOTYPE         |   |  bispecific-specific  |
|  knockout outcomes    |   |  GSE30321 cultures    |   |  developability       |
+-----------------------+   +-----------------------+   +-----------------------+
            |                           |                           |
            +---------------------------+---------------------------+
            |
            v
+---------------------------+       +---------------------------+
|  B. COMBINATORIAL SEARCH  |       |  E. BIOLOGICAL            |
|  230,520 two-gene         |  -->  |     INTERPRETATION        |
|  programs, ranked         |       |  modules, relationships   |
+---------------------------+       +---------------------------+
```

### 5.1 Input datasets

| Role | Dataset | Accession / identifier | Scale |
|---|---|---|---|
| Supervised perturbation labels | Bauer et al. 2022 arrayed CRISPR knockout screen | PMC9700384, `10.1093/synbio/ysac026` | 186 genes × 2 complex antibody formats |
| Measured product quality under perturbation | Bauer et al. 2022 Table S5 | PMC9700384 | 66 paired control/Myc-KO measurements, 7 molecules, 12 attributes |
| Cell-state features | CHO fed-batch time course (host, IgG1, EPO-Fc) | GSE217637 | 35 RNA-seq samples |
| Cell-state features | High- vs low-producing CHO clones | GSE326386 | 3 independent molecules, H/L clones |
| Manufacturing phenotypes | CHO production cultures with measured bioprocess variables | GSE30321 (platform GPL13791) | 295 arrays, 121 cultures, 1,775 genes, 9 measured variables |
| Product objective | GDPa4 bispecific developability | `10.64898/2026.06.15.732449` | 160 bispecifics + 71 monospecifics, 14,329 measurements |
| Gene annotation | NCBI Gene, *Cricetulus griseus* | taxid 10029 | 34,825 genes |

Every file is downloaded from its original public archive by
`scripts/01_download_data.py`; nothing is mirrored or re-hosted. Full
provenance, including access dates and the exact variables used, is in
`data/metadata/data_sources.csv`.

**One dataset was sought and could not be used.** The genome-scale CHO CRISPR
screen of Shin et al. 2025 (`10.1038/s41597-025-04438-6`, SRP509673) deposits
raw gRNA FASTQ only, and the library design file needed to map reads to genes
is absent from the public release. No gene-level table could be reconstructed,
so it is reported as a limitation rather than approximated.

**A critical structural point: the layers are never joined at sample level.**
The antibodies measured in GDPa4 were not produced in the CHO clones of the
screen or the transcriptomic datasets. Any sample-level pairing between them
would be fabricated, so GDPa4 enters only as a product-level objective weight.

### 5.2 Component A — single-gene perturbation evidence

The screen gives a measured normalised titre, as a percentage of
non-targeting control, for each of 186 knocked-out genes in two complex
antibody formats. 185 of 186 gene labels resolved to CHO symbols.

A first attempt to learn *perturbation effect from observational expression*
failed, and this is the project's central empirical finding rather than a
footnote. Across all 176 screened genes with features, **0 of 22** tests of an
observational feature against the measured knockout effect were significant
(all |ρ| < 0.13, all p > 0.09). The resulting predictor had no significant
ranking ability on the full task (ρ = +0.054, p = 0.48; ρ = +0.012, p = 0.87).

Myc is the clearest illustration of why. Myc is *high* in high-producing clones
(94th percentile of expression), yet **removing** it raises titre — the highest
of all 186 genes in both formats (172.8% and 214.5% of control). Association and
perturbation point in opposite directions.

What does transfer is perturbation data itself. Using a measured knockout effect
in one molecule to rank the other gives ρ = **+0.348** (p = 1.2 × 10⁻⁶),
precision@10 = 0.50, with Myc recovered at rank 1 of 185.

The estimator the search actually uses is built on that principle: a
**k-nearest-neighbour regression over measured knockout outcomes**, with
similarity defined as expression correlation across the 35 fed-batch samples
and k = 25. Predicted titre is the correlation-weighted mean of the neighbours'
*measured* titres; collapse risk is the weighted fraction of neighbours whose
knockout abolished production.

| Out-of-fold (molecule 2, 176 genes, GroupKFold by gene) | Value |
|---|---|
| Spearman | +0.185 (p = 0.014) |
| MAE | 24.4 points |
| precision@10 | 0.20 (random 0.057) |
| Myc rank | 120 of 176 |

Adding the twelve observational features and any flexible model drove
performance back to zero (ridge −0.006, elastic net +0.040, random forest
+0.068). The parsimonious estimator was selected on out-of-fold Spearman.
**Myc was used to select nothing**, and is recovered poorly — which is reported
rather than tuned away.

### 5.3 Component C — cell state to measured manufacturing phenotype

GSE30321 is 295 Affymetrix arrays from 121 CHO production cultures, with nine
bioprocess variables measured on the same material as the transcriptome. This
is the only dataset in the project where a molecular state and a manufacturing
phenotype are paired *at sample level*.

Five estimators competed for each phenotype against two baselines, evaluated on
contiguous-block cross-validation:

| Phenotype | n arrays | Best model | Held-out ρ | Temperature-only baseline |
|---|---|---|---|---|
| specific productivity | 169 | ridge | **+0.777** | −0.206 |
| titre | 169 | elastic net | **+0.725** | +0.066 |
| growth rate | 225 | random forest | **+0.822** | +0.552 |
| cell viability | 237 | random forest | **+0.631** | +0.080 |
| specific ammonia | 145 | random forest | **+0.784** | +0.389 |
| specific lactate | 129 | random forest | **+0.783** | +0.594 |

All six beat both the mean and the temperature-only baseline, so this is not the
37 °C/31 °C process shift being rediscovered.

**It is observational.** No gene is perturbed anywhere in GSE30321, so it enters
as its own objective at its own evidence tier, never as a predicted consequence
of a perturbation. Its coverage is the real limitation: GPL13791 carries 1,775
genes after probe collapse, of which only **81 of the 340 candidate-pool genes**
are present. Programs without a score on this axis are ranked on the
perturbation estimate alone rather than given a placeholder.

### 5.4 The candidate pool and the combinatorial search

**340 protein-coding genes** qualify for the pool. Each must be expressed in
≥30 of the 35 fed-batch samples *and* carry at least one recorded reason: it was
in the screen; it separates high- from low-producing clones consistently across
all three independent molecules; it moves strongly across the fed-batch
growth-to-production shift; or it is strongly tied to the secretory/UPR or the
proliferation module.

All unordered gene pairs are enumerated in all four direction combinations
(A↑B↑, A↑B↓, A↓B↑, A↓B↓), giving **230,520 programs**, all of which are saved
with every value used in ranking.

Because the screen perturbed **one gene at a time**, it contains no measured
epistasis. Effects are therefore combined **additively in rank space**, with a
co-expression-based redundancy term declared as a prior — not fitted — and swept
in the sensitivity analysis. **No candidate anywhere in this project is described
as synergistic or epistatic.**

### 5.5 Evidence tiers — the core design principle

Two rules are applied consistently in every table:

> **A measured experimental value outranks a model prediction**, when it matches
> on gene, perturbation, phenotype and biological context.

> **Missing evidence is never scored as zero risk or as positive evidence.**
> It is left empty and flagged.

Three ordered tiers are carried on every gene–direction:

| Grade | Tier | Meaning |
|---|---|---|
| 3 | `measured_knockout_in_cho_screen` | The perturbation was actually performed in CHO and the titre measured |
| 2 | `model_prediction_from_knockout_screen` | Extrapolated to a gene nobody perturbed — **unvalidated** |
| 1 | `observational_transcriptomic_association` | Expression association only; no perturbation anywhere |

Effects are ranked **within** tier and never averaged across them.

**A structural asymmetry that matters for the circuit design.** The screen is a
knockout screen, so it grounds only the **down** direction. Across the 340-gene
pool:

| Direction | measured | model-predicted | observational |
|---|---|---|---|
| **down** | 163 | 177 | 0 |
| **up** | 0 | 0 | **340** |

**There is no measured activation data anywhere in this project.** Every
up-direction rests on observational association, and the cost of forcing a gene
up — overexpression toxicity — is unmeasured. This fact drives §8.

### 5.6 Ranking

Three objectives are written out individually before any combination, and two
Pareto fronts are reported. The composite is

```
((1−λ)·((1−μ)·pct(host effect) + μ·pct(state)) + λ·pct(product support)) · (1 − collapse risk)
```

with **λ = 0.519** taken from the measured GDPa4 format penalty — the mean
positive degradation of a bispecific relative to its monospecific parents, in
pooled standard deviations, driven mainly by thermostability (Tm1 degrades by
1.53 SD) — and **μ = 0.25** as a declared cap, so that observational evidence may
refine the order of candidates that perturbation data already support but may
not outvote it.

**Shortlist stability, stated honestly.** Across the full parameter sweep the
overlap with the shipped top-20 ranges from 0 to 20 of 20. **λ dominates.** At
λ = 0.5–0.75, which brackets the measured 0.519, overlap is 4–20; at λ = 0 or
λ = 1 it collapses to 0–1. That is the real trade-off this project is about, and
the shortlist genuinely depends on it. **The Pareto front is the more robust
object than the shortlist**, and is reported alongside it.

### 5.7 Biological and network interpretation

A separate interpretation layer (`scripts/23_biological_circuit_interpretation.py`)
annotates each gene by manufacturing-relevant module and classifies each pair
into one of four relationship classes. It uses a strict column-prefix contract —
`measured_*`, `pred_*`, `data_*`, `bio_*` — so that interpretation can never be
mistaken for measurement, and **it does not alter the numerical ranking by any
amount**. Of 43 genes appearing in the presentation set, 39 are annotated; 4 are
uncharacterised LOC loci and are left explicitly unannotated rather than guessed.

| Relationship class | Count | Meaning |
|---|---|---|
| no clear relationship | 36 | Both genes annotated, no declared shared axis, module or pairing |
| complementary modules | 15 | Declared design pairing of two different manufacturing levers |
| functionally connected, different nodes | 10 | A declared molecular link between distinct points of one process |
| same or related pathway | 4 | Shared pathway axis |

**A selection bias is recorded rather than hidden.** The declared-link table was
written by hand, so pairs involving well-studied genes are more likely to be
classified as connected than pairs of equally related but less-studied genes.
This is logged as checklist item 9.9 and `DECISIONS.md` §20.

### 5.8 Exploratory three-gene programs

A separate, clearly labelled **EXPLORATORY** layer
(`scripts/24_three_gene_exploration.py`) extends the same scoring framework to
three components. It introduces **no new model** — training one would require
triple-perturbation labels, which do not exist — and it reuses the existing
Component A and Component C gene-level outputs without rebuilding either.

Rather than enumerating the ~52 million possible triples, a focused set of 39
genes was assembled from the strongest existing evidence plus module
representatives: 9,139 triples × 8 direction combinations = 73,112, of which
**23,863** are eligible. 1,140 are fully measured on all three components.

**A stability result worth stating.** The top-20 triples under the two redundancy
normalisations (mean and sum) overlap in only **11 of 20** positions. The
three-gene layer is therefore less stable than the two-gene ranking, which is
one reason it is not promoted to a primary result.

**The validated two-gene analysis remains the primary result.** No three-gene
score is comparable to a two-gene composite, and every row says so.

---

## 6. Candidate genetic programs

### 6.0 How to read the titre numbers

Every titre value from the arrayed screen is a **normalised titre expressed as a
percentage of the non-targeting control**, not a percentage change.

> **"104.1% of control" means the measured titre was 1.041× the control value —
> approximately a 4.1% increase relative to control. It does not mean a 104.1%
> increase.**
>
> Likewise, **"142.5% of control" is approximately a 42.5% increase**, and
> **"64.2% of control" is approximately a 35.8% decrease**. A value of 100%
> means no change; 0% means production was abolished.

The `titer_effect_*` columns in the results tables carry the *change* (value
minus 100), while the `measured_titre_*` columns carry the percentage of control
itself. Both are present so the two can never be confused.

### 6.1 Top-ranked two-gene programs

| Rank | Program | Composite | Evidence A | Evidence B | Collapse risk |
|---|---|---|---|---|---|
| 1 | **Akt1↓ + Stk11↓** | 0.9877 | measured | measured | 0.0 |
| 2 | Akt1↓ + Mtdh↓ | 0.9875 | measured | model-predicted | 0.0 |
| 3 | Akt1↓ + LOC100750381↑ | 0.9840 | measured | observational | 0.0 |
| 4 | LOC100751044↑ + Stk11↓ | 0.9769 | observational | measured | 0.0 |
| 5 | Nfkbia↓ + Serpine1↑ | 0.9734 | measured | observational | 0.0 |
| 7 | Egln2↓ + Mtdh↓ | 0.9733 | measured | model-predicted | 0.0 |
| 9 | Hsp90aa1↓ + Mtdh↓ | 0.9698 | measured | model-predicted | 0.0 |
| 18 | Cdk12↓ + Dram1↑ | 0.9505 | measured | observational | 0.0 |

The full shortlist with every quantitative value is in
`results/candidates/top20_candidates.csv`.

**The strongest fully measured program is Akt1↓ + Stk11↓.** The precise claim is
that it is **the top-ranked experimentally supported two-gene program under this
multi-objective framework** — not that either gene individually produces a large
effect.

Both components were actually knocked out in CHO, and both raised titre, but by
very different amounts: Akt1 to **104.1%** of non-targeting control in molecule 2
(a ~4.1% increase) and Stk11 to **142.5%** (a ~42.5% increase); in molecule 1,
113.1% and 131.9%. Neither knockout collapsed production. **Akt1's individual
measured effect is small**; the pair ranks first because both components carry
grade-3 measured evidence in the same direction, neither carries collapse risk,
and the pair scores well across the other objectives — not because either
knockout is individually dramatic.

Biologically, these are two opposing nodes of one nutrient- and energy-sensing
growth axis: AKT drives mTORC1 activity, while LKB1 (the product of *Stk11*)
activates AMPK under energy stress and thereby restrains mTORC1. The
interpretation layer classifies the pair as **functionally connected, different
nodes**, at high confidence. The combined effect is **additive by assumption**,
because no combinatorial perturbation of these two genes has ever been measured.

**What each component contributes that the other does not.** Three things
separate them, and they are worth stating individually because the pair is
easily misread as one intervention counted twice:

| | *Akt1* | *Stk11* |
|---|---|---|
| Position on the axis | a **driver** of mTORC1 activity | a **brake**: LKB1 activates AMPK, which restrains mTORC1 |
| What the node responds to | growth-factor / PI3K signalling | the cell's **energy state** |
| Measured knockout effect | small — 104.1% (mol 2), 113.1% (mol 1) | large — 142.5% (mol 2), 131.9% (mol 1) |
| Role in the program | a second measured, non-collapsing handle | the component that **carries** the measured effect |

So *Stk11* is where the effect lives, and it is consistent: above 130% of
control in **both** independent antibody formats. *Akt1* contributes something
different in kind — a second point of control on the same axis, grade-3
measured, positive in both molecules, with zero collapse risk — rather than a
second large effect. The axis is also reachable through two different *inputs*,
growth-factor signalling and energy status, which is not nothing in a fed-batch
process where nutrient depletion over the run is itself an energy-state problem.

**An unresolved tension, stated plainly.** Mechanistically these two knockouts
do not obviously point the same way: removing a driver of mTORC1 and removing a
brake on mTORC1 are opposite interventions on that node. A single tidy story —
"growth drive was relieved, so capacity went to product" — therefore does **not**
cleanly explain both measurements. What is established here is empirical: each
knockout, measured separately in CHO, raised titre in both molecules. The
mechanism by which both do so is **not resolved by this project**, and the
additive assumption is a ranking convention, not a mechanistic claim. This is
the most likely point of attack on the result, and the correct answer is to
concede it.

**"Opposite" is about one node, and it is not the whole story: the two genes
are on completely different schedules.** The opposition described above holds
for mTORC1 specifically. It does not make the two knockouts globally opposite,
and the fed-batch expression features show that in the clearest possible way.
Against the 10,092 genes expressed in ≥30 of 35 samples:

| Feature | *Akt1* | *Stk11* |
|---|---|---|
| Correlation with the proliferation module | **+0.679** — 96th percentile | −0.158 — 42nd percentile |
| Late-versus-early fed-batch log fold change | **−0.267** — 4th percentile | +0.113 — 44th percentile |

Both features are computed in `scripts/02_preprocess_data.py` from GSE217637
and describe **what the gene does on its own**, not what its knockout does.
`corr_proliferation` is the Pearson correlation between a gene's expression and
a proliferation module score — the mean log-CPM of that module's marker genes —
across the 35 samples. `lfc_late_vs_early` is the mean log₂-CPM of the day-3
and day-5 samples minus the mean of the day-0 and day-1 samples: positive means
the gene is expressed more as the run proceeds, negative means the culture
turns it down.

The absolute fold changes are small — *Akt1* at −0.267 log₂ is about 0.83× —
and the claim rests on the **percentile**, not the magnitude. Most of the
expressed transcriptome drifts slightly upward late (median +0.148), so a gene
moving down at all is already unusual; *Akt1* is in the bottom 4%.

*Akt1* is an outlier on both axes: it is tightly tied to proliferation, and it
is among the most strongly **down-late** genes in the expressed transcriptome.
In other words, the cell already lowers *Akt1* on its own as it leaves the
growth phase. *Stk11* is unremarkable on both axes — it is **not** a
growth-phase gene, and it is temporally flat across the run.

That reframes what each component is doing:

- **Akt1↓ is a phase-aligned intervention.** It reinforces a shift the culture
  already makes at the growth-to-production transition. Applied early it would
  fight biomass accumulation; applied at the switch point it runs with the
  cell's own trajectory rather than against it.
- **Stk11↓ is a phase-independent one.** Its rationale is not the transition at
  all. Removing the AMPK brake is about sustaining biosynthetic capacity under
  energy stress, which is a *late* fed-batch problem, when nutrients are
  depleted and AMPK would otherwise suppress translation.

**Three caveats, none of them optional.** These are expression associations —
**grade 1, observational** — not measured phase-specific perturbations. The
screen applied a **constitutive knockout across the whole run**, so it cannot
separate an early effect from a late one; both measured titres are whole-run
outcomes. And the proposed circuit puts **both arms under a single inducer**, so
as designed it *cannot* implement different timing for the two genes. Doing so
would require a second, orthogonal inducible system.

This is therefore a **hypothesis the architecture suggests and does not yet
test**: that the two components want different schedules, and that a
single-inducer design is leaving something on the table. It is the most
interesting experiment this project points at, and it is listed as future work,
not as a result.

**Myc appears in the fully measured presentation set, not at the top of the
composite.** Myc↓ + Stk11↓ scores 0.848. Myc knockout is the single largest
measured titre effect in the screen (214.5% of control), but the composite also
weights product support and the state axis, where Myc carries less. This is
reported as it came out; **the model was not tuned to make Myc rank highly**, and
Myc is used throughout as a positive control rather than as something to
rediscover.

### 6.2 Exploratory three-gene circuits (DESIGN HYPOTHESIS)

Eleven circuits were selected for presentation across defined categories.
Representative examples:

| Category | Circuit | Measured components | Modules covered |
|---|---|---|---|
| Fully measured | **Akt1↓ + Cdk12↓ + Stk11↓** | 3 / 3 | growth, metabolism, transcription |
| Fully measured | **Cdk12↓ + Sqstm1↓ + Stk11↓** | 3 / 3 | metabolism, proteostasis, transcription |
| Measured + predicted | Akt1↓ + Rap1gap2↓ + Stk11↓ | 2 measured, 1 predicted | growth, metabolism, trafficking |
| Complementary modules | Dab2↑ + Serpine1↑ + Stk11↓ | 1 measured, 2 observational | ER/secretory, metabolism, trafficking |
| Widest design coverage | Dram1↑ + Serpine1↑ + Stk11↓ | 1 measured, 2 observational | ER/secretory, metabolism, proteostasis |
| **Most compelling overall** | **Akt1↓ + Serpine1↑ + Stk11↓** | 2 measured, 1 observational | ER/secretory, growth, metabolism |

The full set is in `results/candidates/triple_presentation_circuits.csv`.

Every row carries an explicit design-intent statement naming **the lever each
component acts on**, not the outcome it produces — for example, "knock out Akt1,
acting on the biosynthetic-drive and growth lever", never "knock out Akt1 to
raise biosynthetic capacity". The module-level consequence of any of these
knockouts was never measured. An earlier version of this text made the stronger
claim and was corrected; the correction is recorded in `DECISIONS.md` §21.

**None of these triples is synergistic, epistatic or experimentally validated.**
No three-way perturbation data exist in CHO, anywhere in the public record.

---

## 7. Integration with the Homework 2 circuit

Homework 2 built a doxycycline-inducible proof-of-concept construct:

**Cassette 1 (constitutive transactivator)**
`CMV enhancer/promoter → rtTA3G → bGH poly(A)`

**Cassette 2 (inducible production-state module)**
`TRE3G → Extended Kozak → XBP1s → T2A → mScarlet → SV40 poly(A)`

Backbone: pcDNA3.1(+).

**This architecture is preserved.** The computational work did not replace it,
and nothing below redesigns it silently.

### 7.0 The directionality question, asked explicitly

Before finalising the circuit, the obvious engineering question has to be
answered: **can the proposed architecture actually implement the direction the
computation recommends?**

**Which components are ↓ and which are ↑, in the top-20 shortlist:**

| | Count in top-20 (40 components) | Evidence available for that direction |
|---|---|---|
| **↓ (repression)** | **24** components | **measured** (163 genes) or **model-predicted** (177 genes) |
| **↑ (activation)** | **16** components | **observational only** — in all 340 cases, without exception |

By stratum, the top-20 is 4 repress–repress programs and 16 mixed-direction
programs. There are **no activate–activate programs in the top-20 at all** —
which is itself the evidence tiering working as designed, since an
activate–activate program has no component above grade 1.

**Which directions are experimentally supported:** only ↓. The source of all
perturbation evidence in this project is an arrayed CRISPR **knockout** screen,
which by construction can ground only loss of function. There is no activation
perturbation anywhere in the data used here, and therefore no measured
overexpression toxicity either.

**Which are observational:** every ↑ direction, in every program, at every rank.

**Can the inducible architecture implement the desired direction?** The TRE3G
cassette is an **activation-only** device: doxycycline licenses rtTA3G to drive
transcription from TRE3G. It can turn a gene on. It cannot turn one off.

So the answer is: **the current architecture can implement only the ↑ arm, which
is the arm with the weakest evidence; and it cannot implement the top-ranked
program, which is ↓↓.** This is a genuine gap, and it is reported as one rather
than papered over.

**What follows from that.** The gap is closed at the level of *architecture*,
not of parts. The proposed circuit is therefore a **two-arm design under one
inducer**: an activation arm, which is the Homework 2 construct as built, and a
**repression arm**, specified only as an *inducible repression module* acting on
the measured ↓ components.

| | Activation arm | Repression arm |
|---|---|---|
| Status | Designed in Homework 2; **not built or tested** | **Specified at architecture level only** |
| Implementation | rtTA3G → TRE3G → XBP1s↑ | not chosen |
| Component origin | literature / HW2 | the computationally prioritised program (Akt1↓, Stk11↓) |
| Evidence behind the direction | observational | measured knockouts in CHO |

Two things this deliberately does **not** do. It does not name a repression
technology as part of the design: a dCas9-based inducible repression module is
**one possible future implementation**, listed as an option in §12 and nowhere
treated as an existing component. And it does not claim the dual-arm circuit
exists — **nothing in it has been built or tested**, which is why it is labelled
a design hypothesis wherever it appears.

The two arms address **different biological axes and are not substitutes**:
Akt1↓ + Stk11↓ act on growth, energy and biosynthetic regulation, while XBP1s↑
acts on ER, secretory and proteostasis capacity. Neither replaces the other.

### 7.1 Should XBP1s remain the production-state module? An explicit evaluation

> ### XBP1s is a literature- and Homework 2-derived engineering component. It was **not** discovered or selected by the computational model in this project.
>
> No claim is made anywhere in this repository that the machine-learning
> framework nominated XBP1s. It did not, and it could not have — see (a) below.

Two distinct layers must be kept apart, and the rest of this section is
organised around the distinction:

| | |
|---|---|
| **COMPUTATIONAL DESIGN** | *What cellular state and genetic program do we want?* Answered by Components A, C and the combinatorial search. Output: ranked, evidence-tiered gene programs. |
| **ENGINEERING IMPLEMENTATION** | *How do we propose to implement and control that state?* Answered by the inducible switch. Output: a circuit architecture, with a production-state module chosen on biological and literature grounds. |

XBP1s belongs entirely to the **second** layer. It is the ER/secretory and
proteostasis effector of the implementation, chosen because of its established
role as the transcription factor arm of the IRE1–XBP1 branch of the unfolded
protein response — a role established in the literature, not in this dataset.
The computational layer defines the broader cellular state the circuit is meant
to reach; it does not nominate this component.

The question "should it stay?" was then asked of the data directly, and the
answer has four parts.

**(a) The framework neither endorses nor rejects XBP1s.** *Xbp1* is reliably
expressed in the CHO fed-batch data — mean 5.22 log₂CPM, detected in **35 of 35
samples** — so it is not absent from the cell. But it did not enter the 340-gene
candidate pool, because it clears none of the five entry criteria: it was not
among the 186 genes in the arrayed screen, and it is not in the extreme 0.5%
tail on any observational axis (its secretory/UPR module correlation is 0.235
against a pool threshold of 0.809). **An absence from the pool is an absence of
evidence, not evidence against.** XBP1s therefore remains a biologically
motivated hypothesis, exactly as Homework 2 presented it.

**(b) The computational alternatives were examined, by name, and none is
better supported.** It would be wrong to retain XBP1s without looking. The
genes the search actually places in the **↑** direction of top-ranked programs
are the only candidates the computation offers for an activation module, and
they are these:

| Candidate ↑ component | Module assigned | Evidence grade | Why it is not a better production-state module |
|---|---|---|---|
| **Serpine1** (PAI-1) | ER / secretory (TGF-β–SMAD axis) | **1 — observational only** | It is itself an abundantly **secreted** serpin. Driving it adds to the secretory load rather than raising secretory capacity, and it is a canonical senescence marker. Appears in top programs because of an expression association, with no perturbation evidence of any kind. |
| **Dram1** | Proteostasis / degradation | **1 — observational only** | An autophagy–lysosome component; a plausible clearance lever, but with no measured perturbation in CHO and no mechanistic basis for coordinating ER folding capacity. |
| **Dab2** | Trafficking / membrane | **1 — observational only** | Clathrin-adaptor trafficking, not ER folding capacity. Wrong module for this role. |
| **Nnmt** | Metabolism / energy | **1 — observational only** | A methyl-donor sink; a metabolic lever, not a proteostasis one. |
| **Atf4** | ER stress / ISR | in pool, **in the screen** | The one gene here with grade-3 evidence — but the measurement says its knockout **abolished** production in molecule 2 (0.0% of control) while leaving molecule 1 near control (97.5%). That establishes that ATF4 is *required*; it says nothing about whether forcing it up helps, and the molecule-dependence is a warning in itself. |
| **Hsp90b1** (GRP94) | ER chaperone | **in the screen** | Same logic: knockout reduced titre to 64.2% of control, so ER chaperone capacity is *required*. A requirement is not a licence to overexpress. |

**The structural reason none of them wins is that the computation has no
activation evidence at all.** As §5.5 shows, every one of the 340 up-directions
in the pool is grade 1. Replacing a mechanistically motivated, literature-based
component with a correlational one would be a **downgrade in evidence quality**,
not an improvement — and the two genes that *do* carry measured evidence carry
it for the wrong claim (requirement under knockout, not benefit under
activation).

**Conclusion: XBP1s is retained**, on its established biological role as the
IRE1–XBP1 branch effector, explicitly as a literature/HW2-derived engineering
choice. **The current screen did not discover XBP1, and this page does not
pretend otherwise.**

**(c) What the computation *does* say is about the circuit's architecture, not
its payload.** The best-supported programs are **repression** programs. The
top-ranked program, Akt1↓ + Stk11↓, is built from two measured knockouts, and
an activation-only TRE3G cassette **cannot implement it**. This is the real
design tension the computational work surfaced:

> The evidence is strongest in the direction the current circuit cannot act in.

**(d) Retention carries a sequence obligation, and it is not yet discharged.**
Because XBP1s stays in the circuit, its sequence must be retrieved and verified
rather than assumed. What has been verified so far is the *identification*: the
RefSeq protein and transcript records, and the Addgene plasmid used as a
cross-check, are confirmed by direct retrieval and are listed in §8.2. What has
**not** been verified is the CHO-codon-optimised coding sequence that would
actually be synthesised — that remains to be generated and checked against those
records. **No XBP1s nucleotide sequence is reproduced, modified or invented
anywhere in this repository.**

### 7.2 What changes, what stays, what remains hypothetical

| | |
|---|---|
| **What changes** | Nothing in the built circuit. The production-state module stays XBP1s-T2A-mScarlet under TRE3G — **retained after the explicit evaluation in §7.1, not by default**. What changes is the *stated scope*: the construct is now described as implementing the **activation arm only** of a two-arm design, and XBP1s is labelled throughout as a literature/HW2-derived engineering component rather than a computational hit. |
| **Why** | Because the measured evidence lives in the repression direction, and the current architecture has no repression arm. Claiming the construct implements the top-ranked computational program would be false. |
| **Which computational result supports it** | The direction×tier table in §5.5 (0 measured up-directions, 163 measured down-directions) and the composition of the top-20 shortlist, in which every measured component is a knockout. |
| **What remains from Homework 2** | The entire circuit: both cassettes, all BioParts, the backbone, the dox→rtTA3G→TRE3G logic, XBP1s as the production-state module, and mScarlet as the T2A-linked reporter. |
| **What remains hypothetical** | That XBP1s induction produces a favourable production state in this CHO host; that the state is reached on a useful timescale after dox; that it raises bispecific titre or assembly fidelity; that a future repression arm would combine additively with it. **None of this has been measured.** |

**A second-arm extension is named here as future work, not as current
architecture.** A repression arm addressing *Akt1* and *Stk11* would be the
natural experimental successor, and CRISPRi is one plausible way to build it —
but that is a **future validation and implementation strategy**, and it is
deliberately not part of the circuit described on this page.

### 7.3 Biological precision on the proteostasis axis

XBP1s is the spliced form of X-box binding protein 1, an **intracellular
transcription factor** with no signal peptide; it is not itself secreted. Its
role in the circuit is as a transcriptional regulator of ER and secretory
capacity.

The defensible statement is that **XBP1s represents a proteostasis-related
engineering lever** — a way to act on the ER folding and secretory-capacity axis.
It is *not* established here that inducing it "will improve protein folding", and
no dataset in this project measures folding efficiency, chain pairing, or
secretion rate as a function of XBP1s induction in CHO.

One adjacent measured result is worth recording, with its direction stated
carefully: knocking out *Hsp90b1* (GRP94, an ER chaperone whose expression
correlates with the secretory/UPR module at ρ = 0.920) **reduced** titre to
**64.2%** of control. That is evidence that ER chaperone capacity is *required*
for production — not evidence that increasing it raises production. The two are
different claims, and only the first is supported.

### 7.4 Relationship between circuit components

| Component pair | Relationship class | Basis |
|---|---|---|
| rtTA3G ↔ TRE3G | **Direct functional coupling** | The transactivator binds the responsive promoter in a doxycycline-dependent manner; this is the switch |
| Doxycycline ↔ rtTA3G | **Direct ligand–receptor coupling** | Dox is the small-molecule input that licenses rtTA3G binding |
| XBP1s ↔ mScarlet | **Co-translational linkage, not functional interaction** | T2A ribosomal skipping yields stoichiometric co-expression; mScarlet reports induction and does nothing else |
| XBP1s ↔ CHO production state | **Hypothesised regulatory input** | A biologically motivated but unmeasured link, in this host |
| Akt1↓ ↔ Stk11↓ | **Functionally connected, different nodes** | Two opposing regulators of the *same* nutrient- and energy-sensing axis: AKT drives mTORC1, while LKB1 (the product of *Stk11*) activates AMPK and thereby restrains it. Distinct nodes, **not distinct modules** — see the note below |
| Akt1↓/Stk11↓ ↔ XBP1s↑ | **Complementary modules** (not implemented) | Growth/metabolic repression paired with secretory-capacity activation; no combinatorial measurement exists |

**Do the two repression-arm genes do different things?** Only in the narrow
sense. They are different nodes, so knocking out one is not the same
intervention as knocking out the other, and their measured effects differ
substantially (Akt1 to 104.1% of control in molecule 2, Stk11 to 142.5%). But
they act on **one axis**, not two: this program buys a single lever, pulled at
two points, not two independent levers. The search does carry a co-expression
redundancy penalty as a declared prior, and the pair still ranks first — but
that penalty discourages redundancy, it does not certify that two components are
mechanistically independent.

This is precisely why the program is **not sufficient on its own**, and why the
secretory/ER/proteostasis module is still listed as required (§6.1, §7.1). A
reviewer is entitled to read Akt1↓ + Stk11↓ as *one* growth-axis intervention
with two handles, and that reading is correct.

---

## 8. Circuit architecture — the engineering implementation

**This section is the implementation layer, not the computational one.** The
computation (§5–6) defines *what state* is wanted. The circuit below proposes
*how to control when the cell enters it*. The production-state module is chosen
on biological and literature grounds (§7.1), and the whole architecture is a
**proposed engineering design**, not an experimentally validated circuit.

**What the circuit does to each gene, and why.** Three components, three
directions, three different grounds for the decision:

| Component | Direction | When | Why that direction |
|---|---|---|---|
| *Akt1* | **↓ down** | at induction | Measured: knockout raised titre in both molecules, no collapse. It is a proliferation gene (96th percentile) that the culture already turns down late (4th percentile), so repressing it at the switch runs **with** the cell's own trajectory |
| *Stk11* | **↓ down** | at induction, ideally later | Measured: knockout raised titre in both molecules, the larger of the two effects. Temporally flat, so the rationale is not the transition but sustaining biosynthetic capacity once energy runs low |
| *XBP1s* | **↑ up** | at induction | Literature- and HW2-derived; the secretory/ER/proteostasis module. **Not** a model output (§7.1) |

**Neither repression target should ever be raised.** Raising *Akt1* pushes
proliferation at exactly the point the process wants it relaxed; raising *Stk11*
strengthens the AMPK brake and suppresses translation when product is wanted
most. Neither has measured support in the up direction either — **no** up
direction anywhere in this project does (§7.0).

**The repressions must be inducible, not constitutive — and that is a real
departure from the evidence.** The titre gains above were measured under
*constitutive* knockout, across the whole run. A constitutive *Akt1* knockout
would suppress proliferation from day zero and cost biomass, which is precisely
what a production process cannot afford. Putting the repression under
doxycycline is therefore arguably **better aligned with the biology than the
experiment that produced the evidence** — but it is an extrapolation, not the
condition that was measured, and it must be reported as one.

**The honest gap.** A single inducer gives both repressions the same schedule.
The fed-batch features hint that *Akt1* wants the switch point while *Stk11*
wants a later one. Separating them needs a second, orthogonal inducible system,
and that is the next version of this design, not this one.

```
                              doxycycline
                                   |
                                   v
+----------------------------+      +----------------------+
|  rtTA3G                    |      |  TRE3G               |
|  CMV-driven, constitutive  | -->  |  inducible promoter  |
+----------------------------+      +----------------------+
                                   |
                  +----------------+-----------------+
                  |                                  |
                  v                                  v
  +------------------------------+   +------------------------------+
  |  ACTIVATION ARM              |   |  REPRESSION ARM              |
  |  XBP1s - T2A - mScarlet      |   |  Akt1 down + Stk11 down      |
  |  built in Week 2             |   |  architecture level only;    |
  |                              |   |  CRISPRi is one possible     |
  |                              |   |  implementation - NOT built  |
  +------------------------------+   +------------------------------+
                  |                                  |
                  +----------------+-----------------+
                                   |
                                   v
                  CHO production state (hypothesised)
                                   |
                                   v
                          bispecific antibody
```

### 8.1 BioParts

| Part | Role in the circuit |
|---|---|
| CMV enhancer/promoter | Constitutive expression of the transactivator |
| rtTA3G | Doxycycline-dependent transcriptional activator |
| bGH poly(A) | Termination of cassette 1 |
| TRE3G | Doxycycline-inducible promoter; the switch output |
| Extended Kozak | Translation-initiation context for the production-state ORF |
| XBP1s | Production-state module; intracellular transcription factor. **Literature/HW2-derived engineering component, not a computationally discovered gene** (§7.1) |
| T2A | Ribosomal skipping peptide for stoichiometric co-expression |
| mScarlet | Fluorescent reporter of induction |
| SV40 poly(A) | Termination of cassette 2 |
| pcDNA3.1(+) | Mammalian expression backbone |

### 8.2 Sequence provenance

**No nucleotide sequence is reproduced or invented on this page.** Where an exact
sequence has not been retrieved and checked, the table says so and names the
authoritative source to retrieve it from.

| Component | Role | Sequence source | Identifier / accession | Verified? | Reference |
|---|---|---|---|---|---|
| CMV enhancer/promoter | Constitutive promoter, cassette 1 | Commercial vector map | pcDNA3.1(+) (Invitrogen/Thermo Fisher, cat. V79020) | Vector identity verified. **Sequence not yet verified; retrieve from the Thermo Fisher pcDNA3.1(+) vector sequence record.** | Thermo Fisher pcDNA3.1(+) product documentation |
| rtTA3G | Dox-dependent transactivator | Addgene plasmid | Addgene #252544 | Plasmid identity verified at Addgene: *pKG04154_Bxb1-GT_(TRE3G-mScarlet-WPRE)-CAG-rtTA-T2A-mTagBFP2-bGH* (Galloway lab, MIT); the page lists "Tet-On 3G" as an alternate name. **Full sequence not yet verified; retrieve from the Addgene full-sequence record for #252544.** | Addgene #252544 |
| bGH poly(A) | Terminator, cassette 1 | Addgene plasmid | Addgene #252544 | Present in the deposited construct (verified from the plasmid name). **Sequence not yet verified; retrieve from the Addgene full-sequence record for #252544.** | Addgene #252544 |
| TRE3G | Inducible promoter | Addgene plasmid | Addgene #252544 | Present in the deposited construct (verified from the plasmid name). **Sequence not yet verified; retrieve from the Addgene full-sequence record for #252544.** | Addgene #252544 |
| Extended Kozak | Translation-initiation context | Published design element | Li et al. 2024 (extended Kozak element) | **Reference as recorded in Homework 2; full citation and sequence not yet verified; retrieve from the primary publication.** | Li et al. 2024 |
| XBP1s | Production-state module | NCBI RefSeq (human) | **NP_001073007.1** (protein, 376 aa, MANE Select, "X-box-binding protein 1 isoform XBP1(S) [*Homo sapiens*]"); **NM_001079539.2** (transcript variant 2, 1,791 bp) | RefSeq records verified at NCBI by direct retrieval. Cross-checked against Addgene **#63680** (*pCMV5-Flag-XBP1s*, human XBP1, mutation field "spliced"). The 301-aa BLASTP alignment recorded in Homework 2 is consistent with **NP_001380928.1** (isoform 3, 326 aa). **The CHO-codon-optimised coding sequence to be synthesised is not yet verified; it must be generated and checked against these RefSeq records.** | NCBI RefSeq; Addgene #63680 |
| T2A | Ribosomal skipping peptide | Addgene plasmid | Addgene #252544 | Present in the deposited construct (verified from the plasmid name). **Sequence not yet verified; retrieve from the Addgene full-sequence record for #252544.** | Addgene #252544 |
| mScarlet | Fluorescent reporter | iGEM Parts Registry | BBa_K4765022 | Part identifier as recorded in Homework 2. **Sequence not yet verified; retrieve from the iGEM Parts Registry entry BBa_K4765022.** | iGEM Parts Registry |
| SV40 poly(A) | Terminator, cassette 2 | Commercial vector map | pcDNA3.1(+) | Vector identity verified. **Sequence not yet verified; retrieve from the Thermo Fisher pcDNA3.1(+) vector sequence record.** | Thermo Fisher pcDNA3.1(+) product documentation |
| Backbone | Mammalian expression vector | Commercial vector | pcDNA3.1(+) | Vector identity verified. **Sequence not yet verified; retrieve from the Thermo Fisher pcDNA3.1(+) vector sequence record.** | Thermo Fisher pcDNA3.1(+) product documentation |

**A cross-species note.** The XBP1s coding sequence identified in Homework 2 is
human, while the host is Chinese hamster. Human XBP1s is widely used as a
heterologous secretory-capacity effector in CHO, but using it is a design
decision with consequences — a hamster ortholog would be the alternative, and
either choice must be stated rather than assumed. This page states it.

---

## 9. Why this matters for biomanufacturing

Host-cell engineering for difficult-to-express formats is currently
screen-driven: build a library, screen it, keep what works. Arrayed screens of
the kind used here cost months per round and scale linearly in the number of
genes — and they scale *combinatorially worse*, which is why almost no
combinatorial CHO host data exist at all.

**The contribution of this project is to scale the search, not the experiments.**
230,520 two-gene programs were scored against four objectives using only public
data, and the output is a ranked, evidence-tiered, biologically interpreted
shortlist that a wet lab can start from — with every claim labelled by what kind
of evidence supports it.

The inducible-switch proposal adds the temporal dimension that static host
engineering lacks: rather than permanently altering the host and paying the
growth cost through the whole culture, the production state is held off during
expansion and turned on when the culture is dense.

---

## 10. Measured, predicted, observational: a reading guide

Every results table in this repository carries `evidence_tier`, `effect_source`
and `product_support_source`, so the category of any number can be read
directly. On this page:

| Category | Examples on this page |
|---|---|
| **Measured** | Myc KO → 214.5% of control; Akt1 KO → 104.1%; Stk11 KO → 142.5%; Hsp90b1 KO → 64.2%; GDPa4 median intended species 60.8%; Tm1 degrades 1.53 pooled SD |
| **Model prediction** | Component A k-NN titre estimates for the 177 never-perturbed genes; Component C phenotype predictions (held-out ρ = +0.631 to +0.822) |
| **Observational association** | All 340 up-directions; the secretory/UPR and proliferation module correlations; the high-vs-low producer log fold changes |
| **Derived quantity** | λ = 0.519; rank normalisations; the redundancy penalty |
| **Interpretation** | Module assignments, relationship classes, circuit design intent, everything in §7 |

---

## 11. Limitations

These are stated in full because the shape of what is *not* known is the main
scientific content of a computational design project.

1. **186 labelled genes is a small supervised set.** This is the binding
   constraint on everything in Component A.
2. **The model cannot predict the effect of perturbing an untested gene.**
   Across all genes it has no significant ranking ability (ρ = +0.054, p = 0.48;
   ρ = +0.012, p = 0.87), and 0 of 22 observational features predict the measured
   knockout effect.
3. **It does not recover the known top hit when that hit is held out.** In the
   retrospective leave-Myc-out test, Myc's observed rank is 1 of 176 and the
   model's is 27 and 128. This is a general failure, not a Myc-specific one: the
   rank shift sits at the 85th–86th percentile of all genes.
4. **No measured activation data exist anywhere.** Every up-direction is
   observational, and overexpression toxicity is unmeasured. The circuit's only
   implementable direction is the one with the weakest evidence.
5. **No measured epistasis exists.** All combination effects — two-gene and
   three-gene alike — are **additive by assumption**.
6. **No dataset links a CHO genetic perturbation to a bispecific product-quality
   attribute**, with the single exception of the Myc knockout, and that is on
   different molecules. Glycosylation profile, charge-variant distribution and
   per-species pairing stoichiometry are absent entirely.
7. **GDPa4 cannot be linked to CHO genotype at sample level** and enters only as
   an objective weight.
8. **Component C covers only 81 of 340 pool genes**, so the state axis is
   available for a minority of programs.
9. **The shortlist is sensitive to λ**; the Pareto front is the more robust
   object.
10. **The three-gene layer is less stable than the two-gene layer** (11/20
    top-20 overlap between normalisations) and is exploratory throughout.
11. **The biological interpretation layer carries a hand-curation bias** toward
    well-studied genes, recorded explicitly rather than corrected away.
12. **The growth→production switch is an engineering hypothesis.** No data used
    here measure a genetically induced state transition in CHO.

### 11.1 What the available public data do and do not support

| Task | Supported? |
|---|---|
| Prioritise a **new product context** for genes already perturbed | **Yes** (ρ = +0.348, precision@10 = 0.50, Myc at rank 1) |
| Predict the effect of perturbing an **untested gene** | **No** (ρ ≈ 0, 0/22 features significant) |
| Predict **combinations** | **No** (only single knockouts measured; no epistasis in the data) |
| Learn **perturbation → state transition → phenotype** end to end | **No.** A survey of all 108 *Cricetulus griseus* GEO series found **zero** datasets pairing genetic perturbation with both a molecular state measurement and a manufacturing phenotype. The two axes are disjoint: perturbation→phenotype exists at genome scale with no molecular state; state→phenotype exists (GSE30321) with no perturbation. There is no Perturb-seq in CHO. |

**The minimum additional data that would close the gap** is a CHO perturbation
panel — tens to hundreds of single-gene perturbations, ideally including
activation as well as knockout — with a **paired transcriptome and a paired
productivity readout on the same material**. That dataset does not currently
exist in public form.

### 11.2 An external screen assessed and not integrated

A 2025 CRISPR-activation screen for bispecific antibody production was assessed
as a possible additional perturbation-evidence tier. The conclusion was to
**record it as external evidence rather than use it as a machine-learning
target**, for reasons that are structural rather than preferential.

**There is one reason, with one number behind it, and it is definitional rather
than empirical.** Its hit genes overlap the candidate pool in **0 of 340**,
because the pool requires a gene to be expressed in ≥30 of the 35 fed-batch
samples of GSE217637, whereas a CRISPRa screen by design targets genes that are
*silent* in the host. The three of its genes present in the 16,743-gene feature
table are expressed in **0 of 35 samples**. The two universes are complements by
construction, so the overlap could not have been anything but zero.

The overlap is likewise 0 of 185 against the screened set, 0 of 43 against the
two-gene shortlist and 0 of 39 against the three-gene set. **These are not
independent confirmations.** The two shortlists are drawn *from* the 340-gene
pool, so a zero there forces a zero in them; and the screened set is subject to
the same expression constraint, since a knockout screen is no more informative
on a silent gene than an activation screen is on an expressed one. They are
recorded for completeness, not as cumulative evidence.

A second, independent reason stands on its own: the screen's readout is an
enrichment statistic on a FACS proxy, not the titre endpoint Bauer measures, so
**the values must not be merged numerically** even where a gene does appear in
both.

Separately, two genes with independent external corroboration *are* in the pool:
**Pabpc1** (up-direction, observational here; corroborated by GSE326386 across
mono-, bi- and trispecific molecules) and **Atf4** (in the pool, in the screen
and in Component C). Note that *Atf4* knockout **abolished** production in
molecule 2 (0.0% of control) while leaving molecule 1 near control (97.5%) — an
instructive reminder that knockout effects are strongly molecule-dependent.

---

## 12. Future experimental validation

The candidates are **hypotheses**, not discoveries. In order of how much
measured evidence stands behind them:

1. **Myc repression.** Measured, reproducible across two complex formats, with
   measured product quality preserved. Already validated in bioreactors by the
   original authors in a different context; the contribution here is placing it
   inside a multi-objective, product-aware framework.
2. **Akt1↓ + Stk11↓.** Both components measured in CHO, both raising titre,
   neither collapsing production. The additivity of the pair is the untested
   part, and it is exactly the kind of claim a two-gene experiment settles.
3. **Build the repression arm.** The current circuit implements activation only.
   A dox-inducible repression arm — CRISPRi being one plausible implementation —
   would let the switch act in the direction where the evidence actually is.
   **This is future work, not current architecture.**
4. **Characterise the current construct first.** Dox dose–response, induction
   kinetics via the mScarlet reporter, and a viability readout, before any
   titre claim is made.
5. **Any activation arm must be tested with an explicit viability readout**,
   because no dataset used here measures the cost of forcing a gene up.
6. **Generate the missing dataset.** Even a modest CHO perturbation panel with a
   paired transcriptome and paired productivity would convert the central
   unsupported task in §11.1 into a trainable one.

---

## 12a. Q&A backup — anticipated questions

The three-slide presentation carries the story; the numbers live here. These
are the questions most likely to come after it.

**"Akt1 knockout gave 104.1% — is that a doubling?"**
No. It is 1.041× control, a **~4.1% increase**. 142.5% of control is a ~42.5%
increase. See §6.0. Akt1's individual effect is small; the pair ranks first on
the combination of measured evidence in both components, zero collapse risk, and
performance across the other objectives.

**"Is Akt1↓ + Stk11↓ synergistic?"**
No, and nothing in this project claims it is. The screen perturbed one gene at
a time, so it contains **no measured epistasis**. The pair's combined effect is
**additive by assumption**. Testing whether it is actually additive is precisely
what a two-gene experiment would settle.

**"Did the model discover XBP1s?"**
No. XBP1s is a literature- and Homework 2-derived engineering component for the
ER/secretory/proteostasis arm. *Xbp1* is expressed in the CHO data (5.22 log₂CPM,
35/35 samples) but does not enter the 340-gene candidate pool, so the framework
neither endorses nor rejects it. §7.1 evaluates the computational alternatives
by name and explains why none is better supported.

**"Can your model predict a gene nobody has tested?"**
Not defensibly, and this is stated as the project's central empirical finding
rather than buried. Across all genes the predictor has no significant ranking
ability (ρ = +0.054, p = 0.48). What *does* transfer is perturbation data to a
new product context (ρ = +0.348, p = 1.2 × 10⁻⁶, Myc at rank 1).

**"Why is Myc not ranked first, when it is the biggest measured effect?"**
Because the composite is multi-objective. Myc↓ + Stk11↓ scores 0.848 against
0.988 for the top program; Myc carries the largest titre effect but less on
product support and the state axis. The model was **not** tuned to make Myc rank
highly — it is used as a positive control throughout.

**"How sensitive is the shortlist to your weights?"**
Very, to λ. Across the sweep, overlap with the shipped top-20 ranges 0–20 of 20;
at λ = 0.5–0.75 (bracketing the measured 0.519) it is 4–20, collapsing to 0–1 at
the extremes. μ matters much less. **The Pareto front is the more robust object
than the shortlist**, and both are reported.

**"Where do λ = 0.519 and μ = 0.25 come from?"**
λ is measured: the mean positive degradation of a bispecific relative to its
monospecific parents across GDPa4 attributes, in pooled standard deviations.
μ is **declared, not fitted** — a cap chosen so observational evidence can refine
the order of perturbation-supported candidates without outvoting them. Both are
swept.

**"Your circuit activates; your best program represses. Isn't that a
contradiction?"**
It is a real gap, and §7.0 reports it as one. The current construct implements
the activation arm only. The repression arm is named as future work rather than
solved by adding a CRISPRi module to a design that has never been built.

**"How many programs did you actually evaluate?"**
230,520 two-gene programs (all 4 direction combinations over all pairs in the
340-gene pool), all saved. Separately and exploratorily, 73,112 three-gene
combinations were scored, of which 23,863 were eligible.

**"Has any of this been validated experimentally?"**
No. Nothing in this project has been tested at the bench. Myc repression was
independently validated in bioreactors by the authors of the original screen in
a different context; everything else here is a hypothesis.

---

## 13. Repository and code

```
HTGAA-CHO-bispecific/
├── README.md                  full technical write-up
├── DECISIONS.md               every methodological decision, with reasons
├── PROJECT_CHECKLIST.md       validated vs exploratory status, item by item
├── data/
│   ├── raw/                   downloaded from original public archives
│   ├── processed/             feature tables and supervised labels
│   └── metadata/              provenance, dataset audits, gene-count audits
├── scripts/                   01–24, run in order
├── src/                       search, scoring and path modules
├── results/
│   ├── candidates/            programs, shortlists, evidence tables, circuits
│   ├── models/                model selection, fitted models, bootstrap ensemble
│   ├── predictions/           per-gene, per-direction effect estimates
│   └── validation/            cross-molecule, retrospective, sensitivity, provenance
├── figures/                   fig01–fig10, PNG (300 dpi) and PDF
└── docs/                      this page and the presentation
```

Reproduction:

```bash
pip install -r requirements.txt
python scripts/01_download_data.py
python scripts/02_preprocess_data.py
# ... scripts 03–22 in order (see README §12)
python scripts/23_biological_circuit_interpretation.py
python scripts/24_three_gene_exploration.py
```

A single seed (`src/paths.py:SEED = 20260101`) governs every stochastic step,
and all paths are relative to the repository root.

**Provenance is verified, not assumed.** `scripts/15_provenance_audit.py`
recomputes the ranking model from the raw screen and matches it against the
shipped predictions (maximum difference 0.0 across 177 genes). The
interpretation and three-gene layers were confirmed to leave every validated
output byte-identical.

---

## 14. References

**Primary data sources**

1. Bauer N, Oswald B, Eiche M, Schiller L, Langguth E, Schantz C, Osterlehner A,
   Shen A, Misaghi S, Stingele J, Ausländer S. *An arrayed CRISPR screen reveals
   Myc depletion to increase productivity of difficult-to-express complex
   antibodies in CHO cells.* Synthetic Biology 7:ysac026 (2022).
   `10.1093/synbio/ysac026` · PMC9700384
2. Ritter S, Rand L, Karthick S, Bloomingdale T, Smith A, Ao X, Pierre Y,
   Harris B, Moller J, Bhatt A, Bhatt R, Schwartz J, Grippo L, Cohen R,
   Borhani DW, Tessier PM, Arsiwala A. *Decoding Bispecific Antibody
   Developability: Design Rules and Predictive Models from a 160-Member Library.*
   bioRxiv (2026). `10.64898/2026.06.15.732449`
3. NCBI GEO **GSE217637** — Timecourse RNA sequencing of three CHO cell lines:
   non-producing CHOZN GS−/−, an IgG1 producer, and an EPO-Fc producer.
4. NCBI GEO **GSE326386** — Comparative transcriptomics identifies PABPC1 as a
   critical determinant of antibody production in CHO cells.
5. NCBI GEO **GSE30321** (platform GPL13791) — 295 Affymetrix arrays from 121 CHO
   production cultures with measured bioprocess variables.
6. Shin J, et al. *(2025)* `10.1038/s41597-025-04438-6` · SRP509673 — genome-scale
   CHO CRISPR screen; **sought and not usable**, see §5.1.
7. NCBI Gene, *Cricetulus griseus* (taxid 10029), `All_Mammalia.gene_info.gz`.

**Circuit components**

8. Addgene plasmid **#252544** — *pKG04154_Bxb1-GT_(TRE3G-mScarlet-WPRE)-CAG-rtTA-
   T2A-mTagBFP2-bGH* (Galloway lab, MIT). Source of rtTA3G, TRE3G, T2A and
   bGH poly(A).
9. Addgene plasmid **#63680** — *pCMV5-Flag-XBP1s* (human XBP1, spliced form).
   Used as a cross-check on the XBP1s identification.
10. NCBI RefSeq **NP_001073007.1** / **NM_001079539.2** — human XBP1 isoform
    XBP1(S), MANE Select, and transcript variant 2. **NP_001380928.1** — isoform 3.
11. iGEM Parts Registry **BBa_K4765022** — mScarlet.
12. Thermo Fisher **pcDNA3.1(+)** (cat. V79020) — backbone, CMV enhancer/promoter,
    SV40 poly(A).
13. Li et al. 2024 — extended Kozak element. *Full citation as recorded in
    Homework 2; to be completed from the primary publication.*

**Assessed and not integrated**

14. A 2025 CRISPR-activation screen for bispecific antibody production, assessed
    as an additional evidence tier; see §11.2. *Citation to be completed from
    the publication record.*

---

*All candidate genetic programs described on this page are computational
hypotheses. No laboratory experiment was performed for this project, and no
computational prediction here constitutes experimental validation.*
