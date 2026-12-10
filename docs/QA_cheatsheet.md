# Q&A — respuestas cortas

Formato: la pregunta como te la van a hacer, la idea en español, y la frase lista
para decir en inglés. Todas las cifras están verificadas contra el código y los
datos del proyecto.

La regla de oro si te bloqueas: **di qué está medido, qué está predicho, y qué no
se ha hecho.** Nunca inventes un número.

---

## Lo que más te van a preguntar

**"Did you actually build or test this?"**
→ No. Nada se construyó ni se probó.
→ *"No. This is a computational prioritisation and a proposed circuit design. Nothing has been built or tested — that's the next step, not a result."*

**"So is this validated?"**
→ Validación computacional sí; experimental no. Son cosas distintas y no las mezclo.
→ *"Computationally, yes — held-out, retrospective and against random baselines. Experimentally, no. I never treat a prediction as an observation."*

**"What's the single biggest weakness?"**
→ Que el modelo comprime hacia la media y solo propone candidatos seguros.
→ *"My estimator averages neighbours, so it regresses to the mean — it never predicts above 100.8% of control. It can propose safe candidates, not winners. Finding a winner still requires measuring it."*

---

## Sobre el modelo

**"What kind of AI is this? A neural network?"**
→ No. k-vecinos más cercanos, más regresiones regularizadas. ML clásico.
→ *"No — k-nearest neighbours over measured knockout outcomes, plus ridge and elastic net. Classical machine learning. With 176 labelled genes, anything more flexible overfits."*

**"How does the model predict genes nobody tested?"**
→ Busca los 25 genes cuya expresión se mueve igual, y promedia lo que les pasó.
→ *"For an untested gene it finds the 25 genes whose expression tracks it across the 35 fed-batch samples, and averages their measured knockout outcomes, weighted by similarity."*

**"Why 25 neighbours?"**
→ Lo barrí: 10, 25, 50, 100. Ganó 25, antes de construir el ranking.
→ *"I swept k = 10, 25, 50 and 100 on out-of-fold Spearman against the measured effect, before any ranking was built."*

**"How do you know co-expression implies functional similarity?"**
→ No lo sé, lo asumo — pero probé que la suposición transfiere.
→ *"I don't know it, I assume it. What I can show is that it transfers: using the measured effect in one molecule to rank the other gives rho = +0.348, p = 1.2e-6."*

**"Did the model discover anything, or just reorder what you already knew?"**
→ Mtdh y Cavin4 nunca fueron tocados y entran al top 10. Pero los medidos están enriquecidos ~2×.
→ *"Both. Mtdh and Cavin4 were never knocked out in CHO and they reach the top ten purely from their neighbours. But measured genes are about twice enriched at the top, partly by design."*

**"Why not just use expression to predict knockout effect?"**
→ Lo intenté y falló: 0 de 22 pruebas significativas.
→ *"I tried. Across 176 screened genes, 0 of 22 tests of an observational feature against the measured effect were significant. Myc is the clearest case — it's high in good producers, yet removing it raises titre most."*

**"Why such a simple model?"**
→ Porque el complejo destruía la señal.
→ *"The neighbour feature alone gives rho = +0.186, p = 0.014. Feed it into ridge, elastic net or random forest alongside twelve uninformative features and it drops to zero. With 176 labels, a flexible model can't tell the one good input from the twelve bad ones."*

**"Why random forest if you didn't use it?"**
→ Como control. Un random forest no tiene coeficientes, así que no puede dar la firma.
→ *"As a control, to check whether the linear model was leaving structure on the table. A random forest has no coefficients, so it can't produce a signed per-gene signature. The weights come from the linear model that actually supplies them."*

---

## Sobre los genes y el circuito

**"Is Akt1 + Stk11 synergistic?"**
→ No. Nunca se midió una perturbación de dos genes.
→ *"No. Effects combine additively in my scoring. No two-gene perturbation has been measured anywhere in my data, so I can't claim synergy or epistasis."*

**"They're in the same pathway — isn't that redundant?"**
→ Mismo eje, nodos distintos, y en los datos cambian en momentos distintos.
→ *"Related but not the same node. AKT drives mTORC1; LKB1 activates AMPK, which restrains it. In the fed-batch data Akt1 correlates with proliferation at the 96th percentile while Stk11 sits at the 42nd — different schedules, not duplicates."*

**"Why repress growth genes? Won't that kill your yield?"**
→ Por eso el switch es inducible: creces primero, reprimes después.
→ *"That's exactly why the switch is inducible. Without doxycycline the circuit is silent and the culture builds biomass. You only pay the growth cost once you've got the cells."*

**"Why XBP1s? Did the model choose it?"**
→ No. Viene de literatura y de mi HW2.
→ *"No — and I'm explicit about that. XBP1s is a literature and HW2-derived engineering component, not a computationally discovered gene. The model never selected it."*

**"Why only repression? Did you consider activation?"**
→ Sí, las evalué todas. No las descarté, las separé.
→ *"I enumerated both directions for every gene — all 230,520 programs include activation. But no dataset in this project perturbs a gene upward, so every up direction stays observational. I compute the Pareto front within each direction class, because comparing across them would reward the absence of data."*

**"What are Mtdh and Cavin4?"**
→ Metadherina y proteína asociada a caveolas. El modelo no sabe qué hacen.
→ *"Metadherin and caveolae-associated protein 4. But the model didn't pick them for their biology — it picked them purely from expression similarity. Cavin4 I'd treat cautiously: it sits at the 49th percentile of expression, so there isn't much there to repress."*

**"Should the circuit raise or lower these genes?"**
→ Bajarlos, y solo en fase de producción. Nunca subirlos.
→ *"Down, and only in the production phase. Neither repression target should ever be raised — the measured evidence only exists for the knockout direction."*

---

## Sobre los datos

**"Was the CRISPR screen done on bispecifics?"**
→ M1 sí es un bsAb; M2 el paper no lo etiqueta así. Ninguno es monoespecífico.
→ *"Two CHO clones expressing complex difficult-to-express formats — the paper calls M1 a cytokine-fusion bsAb and M2 a 1+1 ligand binder, and reports the screen as bsAb titres. Neither is a monospecific, so the screen can't give me a bispecific-versus-monospecific comparison. That comparison comes from GDPa4."*

**"Did you match CHO samples to antibody samples?"**
→ No, y no se puede. Son datasets independientes.
→ *"No. There is no sample in any dataset that pairs a CHO genetic perturbation with a GDPa4 measurement, so I never join them at sample level. GDPa4 sets a weight, not a prediction."*

**"What is lambda?"**
→ Un peso medido, no elegido a mano. Y reporté el barrido completo.
→ *"lambda = 0.519, computed from the measured effect sizes of how product attributes degrade in the bispecific format versus the monospecific one in GDPa4. And I report results across a sweep of it, so no conclusion rests on the exact value."*

**"Only 81 of your 340 genes have manufacturing data?"**
→ Sí, y por eso no les pongo el promedio a los demás.
→ *"Correct — GPL13791 is a 1990s array carrying 1,775 genes, and only 81 of my 340 candidates are on it. The other 259 get no score rather than the cohort average, because an average would read as neutral evidence where there is none."*

**"Why didn't you use CRISPR-activation data?"**
→ Porque la evalué y no era integrable; está documentado.
→ *"I assessed one and recorded why it couldn't be integrated. It's in the dataset survey, not omitted silently."*

**"What does fed-batch mean?"**
→ No cambias el medio, alimentas durante la corrida. Días 0, 1, 3, 5.
→ *"You feed nutrients during the run instead of exchanging medium. GSE217637 sampled days 0, 1, 3 and 5, which is what lets me compare late versus early expression."*

---

## Si te preguntan por escala o automatización

**"How would you actually test this?"**
→ Inducido vs no inducido, en fed-batch, midiendo manufactura.
→ *"Induced versus uninduced in fed-batch — viability, specific productivity and correct assembly, not just transcript levels. Multiwell first, shake flask next, bench bioreactor only for what survives."*

**"How do you scale that?"**
→ El cuello de botella es medir, no diseñar.
→ *"The bottleneck isn't designing circuits, it's measuring enough variants under manufacturing conditions. That's why I start in an automatable multiwell format — the reference screen was arrayed, one gene per well, which is exactly the regime where a liquid handler stops being optional."*

---

## Frases de rescate

- *"That's measured."* / *"That's predicted."* / *"That hasn't been done."*
- *"I'd have to check the number rather than guess it."*
- *"Good question — that's a limitation I'm aware of, and here's how I handled it."*
