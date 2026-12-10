# Guion de 3 minutos / Three-minute script

**ESPAÑOL primero** (para que entiendas la lógica), **inglés después** (para
presentar). No son traducciones literales: cada una suena natural en su idioma.

**SEÑALA / POINT AT** = dónde miras o apuntas.
**DI / SAY** = las palabras.

---
---

# 🇪🇸 VERSIÓN EN ESPAÑOL

---

## SLIDE 1 — El problema · 0:00 → 0:50

### SEÑALA: nada todavía, mira a la sala

> Las células CHO producen la mayoría de los anticuerpos terapéuticos que
> usamos hoy. Pero la molécula que me interesa acá es un biespecífico — un
> anticuerpo que agarra dos blancos distintos a la vez. Y esos son mucho más
> difíciles de fabricar.

### SEÑALA: el dibujo de la célula, en la tarjeta azul "PROJECT CONCEPT"

> La célula tiene que armar más cadenas, plegarlas, aparearlas correctamente, y
> después sacarlas.

### SEÑALA: la tarjeta de la izquierda, la frase en negrita

> Y acá está la tensión de la que quiero partir. El estado que hace que una
> célula CHO crezca rápido no es el estado que la hace una buena fábrica. El
> crecimiento no es el enemigo — necesitas la biomasa. Simplemente las
> demandas compiten. Entonces lo que quieres no es una célula maximizada, sino
> un estado de producción balanceado.

### SEÑALA: la barra verde "CENTRAL QUESTION"

> Entonces: ¿podemos calcular cómo debería verse ese estado, y después
> controlar cuándo la célula entra en él?

### SEÑALA: recorre las tres tarjetas de AIM, de izquierda a derecha

> Definir el estado. Priorizar los programas genéticos que te llevan ahí.
> Proponer un interruptor.

---

## SLIDE 2 — Calcular el estado · 0:50 → 2:00

### SEÑALA: la primera caja del pipeline, "CHO DATA"

> Yo no corrí un screen. Dejé que los datos públicos de CHO hicieran la
> búsqueda.

### SEÑALA: la caja 2, "PERTURBATION + STATE EVIDENCE"

> Entran dos tipos de evidencia. Qué le hace realmente una perturbación a la
> célula — eso viene de un screen de knockout publicado en CHO. Y qué estados
> celulares acompañan un buen comportamiento de manufactura — eso viene de
> cultivos de producción con variables de bioproceso medidas.

### SEÑALA: las cajas 3 y 4

> Después priorizo combinaciones de dos genes, no genes sueltos, sobre varios
> objetivos a la vez: fitness del hospedero, soporte al producto, viabilidad, y
> el estado de manufactura.

### SEÑALA: la barra verde "EVIDENCE GATE"

> La decisión de diseño que más defendería es esta. Cada afirmación carga su
> propio grado de evidencia. Una perturbación medida le gana a una predicción
> del modelo, que le gana a una asociación de expresión. Nada se disfraza de
> más fuerte de lo que es.

### SEÑALA: la tarjeta naranja — "Akt1 ↓ + Stk11 ↓"

> Lo que sale arriba es reprimir Akt1 junto con Stk11. Los dos fueron
> realmente knockouteados en CHO, y los dos subieron el título.

**— acá bajas el ritmo. Toma los dos nombres uno a la vez. —**

> No son la misma intervención dos veces. Están sobre un mismo eje — el sensado
> de nutrientes y energía de la célula — pero en puntos distintos.
>
> Akt1 es el **acelerador** de ese eje. Su efecto medido es chico, honestamente
> — unos pocos por ciento. Lo que me aporta es una segunda manija medida que
> nunca colapsa la producción.
>
> Stk11 es el **freno** — es el sensor de energía. Ahí es donde vive el efecto
> de verdad: alrededor de cuarenta por ciento sobre el control, y consistente
> en dos formatos de anticuerpo independientes.
>
> Y los datos muestran algo más: Akt1 es un gen de proliferación que la célula
> **ya apaga sola** cuando sale de la fase de crecimiento. Stk11 no — es plano
> en el tiempo. O sea que no solo actúan en puntos distintos del eje, sino
> probablemente en momentos distintos. *(cortar primero)*

### SEÑALA: sigue en la tarjeta naranja, pero mira al público

> Y quiero ser honesta con lo que **no** está resuelto. Bajar un acelerador y
> bajar un freno son intervenciones opuestas sobre el mismo nodo. Así que la
> historia bonita — "relajamos el crecimiento y la capacidad se fue al
> producto" — no explica limpiamente las dos medidas. Lo establecido es
> empírico: cada uno, medido por separado, subió el título. El mecanismo no lo
> resuelve este proyecto, y los combino de forma aditiva porque nadie los ha
> medido juntos nunca. No es sinergia.

### SEÑALA: la tarjeta derecha, punto 02 — "HW2 / LITERATURE-DERIVED"

> Una nota honesta más. XBP1s, el módulo secretor, viene de mi diseño de la
> Semana 2 y de la literatura. El modelo no lo eligió.

---

## SLIDE 3 — Controlar el momento · 2:00 → 2:55

### SEÑALA: los dos paneles de fase

> El cálculo dice qué estado quiero. No dice **cuándo**. Y el momento importa,
> porque quieres biomasa primero y producto después.

### SEÑALA: el panel azul, después el naranja

> Un solo constructo inducible por doxiciclina. Sin doxiciclina el circuito
> está en silencio y las células simplemente crecen. Agregas doxiciclina, un
> solo inductor enciende los dos brazos, y la célula entra al estado de
> producción.

### SEÑALA: ARM 1, después ARM 2

> Dos brazos, porque el programa es mixto en dirección. El brazo de activación
> sube XBP1s, para capacidad secretora — esa es la parte que construí en la
> Semana 2. El brazo de represión baja Akt1 y Stk11. Ese lo especifico solo a
> nivel de arquitectura. CRISPRi es una forma de construirlo; no estoy
> afirmando tenerlo.

### SEÑALA: el paso 03, "Test"

> Nada de esto se ha construido ni probado. Ese es el siguiente paso, y es una
> prueba de manufactura: inducido contra no inducido en fed-batch — viabilidad,
> productividad, título final, y si el producto está correctamente ensamblado.

### SEÑALA: el paso 04, "Learn"

> Y después aprender. Esas mediciones se vuelven nueva evidencia de
> perturbación, y el ranking se actualiza. Eso cierra el ciclo.

### SEÑALA: da un paso atrás

> Calcular el estado, traducirlo a un circuito, controlar cuándo la célula
> entra en él. Gracias.

---
---

# 🇬🇧 ENGLISH VERSION

---

## SLIDE 1 — The problem · 0:00 → 0:50

### POINT AT: nothing yet — look at the room

> Chinese hamster ovary cells make most of the antibody drugs we use. But the
> molecule I care about here is a bispecific — one antibody that grabs two
> different targets at once. Those are much harder to make.

### POINT AT: the cell drawing, inside the blue "PROJECT CONCEPT" card

> The cell has to build more chains, fold them, pair them correctly, and then
> get them out the door.

### POINT AT: the left card — the bold sentence

> And here is the tension. The state that makes a CHO cell grow fast is not the
> state that makes it a good factory. Growth is not the enemy — you need the
> biomass. The demands simply compete. So what you want is not a maximised
> cell, it's a balanced production state.

### POINT AT: the green "CENTRAL QUESTION" bar

> So: can we compute what that state should look like, and then control when
> the cell enters it?

### POINT AT: sweep across the three AIM cards

> Define the state. Rank the programs that get you there. Propose a switch.

---

## SLIDE 2 — Compute the state · 0:50 → 2:00

### POINT AT: the first pipeline box, "CHO DATA"

> I did not run a screen. I let public CHO data do the searching.

### POINT AT: box 2, "PERTURBATION + STATE EVIDENCE"

> Two kinds of evidence go in. What a perturbation actually does to a cell —
> that comes from a published knockout screen in CHO. And which cell states
> track good manufacturing behaviour — that comes from production cultures with
> measured bioprocess variables.

### POINT AT: boxes 3 and 4

> Then I rank combinations of two genes, not single genes, on several
> objectives at once: host fitness, product support, viability, and the
> manufacturing state.

### POINT AT: the green "EVIDENCE GATE" bar

> The design choice I would defend hardest is this one. Every claim carries its
> own evidence grade. A measured perturbation beats a model prediction, which
> beats an expression association. Nothing gets laundered into sounding
> stronger than it is.

### POINT AT: the orange card — "Akt1 ↓ + Stk11 ↓"

> What comes out on top is repressing Akt1 together with Stk11. Both were
> actually knocked out in CHO, and both raised titre.

**— slow down here. Take the two names one at a time. —**

> They are not the same intervention twice. They sit on one axis — the cell's
> nutrient and energy sensing — but at different points on it.
>
> Akt1 is the **driver**. Its measured effect is small, honestly — a few
> percent. What it gives me is a second measured handle that never collapses
> production.
>
> Stk11 is the **brake** — the energy sensor. That is where the effect actually
> lives: around forty percent above control, and consistent across two
> independent antibody formats.
>
> And the data show something else: Akt1 is a proliferation gene the cell
> already shuts down on its own as it leaves the growth phase. Stk11 is not —
> it's flat in time. So they may act not just at different points on the axis,
> but at different moments. *(cut first)*

### POINT AT: stay on the orange card, but look at the audience

> And I want to be honest about what is **not** settled. Knocking down a driver
> and knocking down a brake are opposite interventions on the same node. So the
> tidy story — "we relieved growth drive, capacity went to product" — does not
> cleanly explain both. What is established is empirical: each one, measured
> separately, raised titre. The mechanism is not resolved by this project, and
> I combine them additively because nobody has ever measured them together. Not
> synergy.

### POINT AT: the right card, item 02 — "HW2 / LITERATURE-DERIVED"

> One more honest note. XBP1s, the secretory module, comes from my Week 2
> design and from the literature. The model did not pick it.

---

## SLIDE 3 — Control the timing · 2:00 → 2:55

### POINT AT: the two phase panels

> The computation says what state I want. It does not say **when**. And timing
> matters, because you want biomass first and product second.

### POINT AT: the blue panel, then the orange panel

> One doxycycline-inducible construct. No doxycycline — the circuit is silent
> and the cells just grow. Add doxycycline, one inducer engages both arms, and
> the cell moves into the production state.

### POINT AT: ARM 1, then ARM 2

> Two arms, because the program is mixed in direction. The activation arm turns
> XBP1s up, for secretory capacity — that is the part I built in Week 2. The
> repression arm turns Akt1 and Stk11 down. That one I specify at architecture
> level only. CRISPRi is one way you could build it; I am not claiming to have
> it.

### POINT AT: step 03, "Test"

> Nothing here has been built or tested. That is the next step, and it is a
> manufacturing test: induced versus uninduced in fed-batch — viability,
> productivity, final titre, and whether the product is correctly assembled.

### POINT AT: step 04, "Learn"

> Then learn. Those measurements become new perturbation evidence, and the
> ranking updates. That closes the loop.

### POINT AT: step back from the screen

> Compute the state, translate it into a circuit, control when the cell enters
> it. Thank you.

---
---

# Control de tiempo / Timing control

**Si te alargas, corta en este orden:**

1. La línea del timing de Akt1/Stk11 en la slide 2 *(≈12 s)* — guárdala para
   preguntas
2. La lista de lecturas del fed-batch en la slide 3 — di "viabilidad,
   productividad y ensamblaje correcto" *(≈5 s)*
3. La línea de cierre — la slide 3 ya lo dice *(≈7 s)*

**Si te sobra tiempo,** agrega en la slide 1:

> Cerca de dos quintos del material biespecífico expresado en los datos
> públicos de desarrollabilidad ni siquiera es la especie que se buscaba. Ese
> es el tamaño del problema.

---

# Las preguntas que te van a hacer

**"¿El par es sinérgico?"**
> No. Nadie los ha medido juntos. Los combino de forma aditiva, y eso es una
> convención de ranking, no una afirmación mecanística.

**"Esos dos genes están en la misma vía — ¿no es una sola intervención?"**
Concede y úsalo:
> Sí — un eje, dos puntos sobre él, no dos palancas independientes. Y justo por
> eso el brazo secretor sigue en el diseño. El eje de crecimiento es donde la
> evidencia medida es más fuerte, y aun así es solo la mitad de lo que la
> célula necesita.

**"Si son opuestos, ¿cómo ayuda bajar los dos?"**
Esta es la respuesta fuerte:
> Son opuestos sobre mTORC1 específicamente — pero están en horarios
> completamente distintos, y creo que esa es la historia real. Akt1 está en el
> percentil 96 de correlación con proliferación, y en el percentil 4 de
> expresión tardía contra temprana — la célula ya lo apaga al salir de la fase
> de crecimiento. Stk11 no destaca en ninguno de los dos: no es un gen de fase
> de crecimiento.
>
> Entonces Akt1 abajo va alineado con la fase — refuerza un cambio que el
> cultivo ya hace. Stk11 abajo es independiente de la fase — se trata de
> sostener capacidad biosintética cuando los nutrientes se agotan.
>
> Dos salvedades: son asociaciones de expresión, no timing medido, y el screen
> fue un knockout constitutivo durante toda la corrida, así que no puede
> separar temprano de tardío. Y mi circuito pone los dos brazos en un solo
> inductor, así que como está diseñado no puede darles horarios distintos. Esa
> es la siguiente versión — y honestamente es el experimento que más querría
> correr.

**"¿Por qué represión inducible y no un knockout?"**
> Porque un knockout constitutivo de Akt1 suprimiría la proliferación desde el
> día cero y me costaría biomasa. Ponerlo bajo doxiciclina está, discutiblemente,
> mejor alineado con la biología que el experimento que generó la evidencia —
> pero es una extrapolación, no la condición que se midió.
