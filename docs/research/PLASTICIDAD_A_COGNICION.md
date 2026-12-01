# Revisión: de la sinapsis a la metacognición

Revisión bibliográfica de diciembre de 2026 para las etapas 4 a 7. Estado:
**E** establecida, **B** bien apoyada, **D** discutida, **S** especulativa.
Las DOI marcadas con ✓ se comprobaron en la búsqueda; las demás proceden de
fuentes secundarias y deben verificarse antes de citarlas formalmente.

## Hallazgo que cambia el plan de v0.23

En sinapsis CA3–CA1 a calcio extracelular fisiológico (1,3–1,8 mM), los pares
pre/post aislados no producen plasticidad (o producen depresión a 1,8 mM); las
ráfagas o una frecuencia de emparejamiento mayor restauran la STDP [11 ✓]. Conectar la STDP de pares existente al circuito sería
poco fisiológico. **La plasticidad de Ultron debe derivarse del calcio**
(regla de Graupner-Brunel u Ω de Shouval), no programarse como ventana de
tiempos.

## 1. Biofísica sináptica (E)

- Canales Ca_v2.1/2.2 tipo HH o flujo GHK; liberación por sensor alostérico de
  cinco sitios [3], liberación ∝ [Ca]^4–5 en el nanodominio [1, 2].
  Dodge-Rahamimoff como límite fenomenológico [4].
- Plasticidad a corto plazo (Tsodyks-Markram) [5, 6]: el recurso x se puede
  identificar con el pool de vesículas y su reciclado dependiente de ATP.
- Bloqueo por Mg del receptor NMDA: B(V) = 1/(1 + [Mg]/3,57·e^(−0,062V)), V en mV y [Mg] en mM [7].
- *Criterio:* la pendiente log-log de liberación frente a Ca externo ≈ 4 y la
  facilitación por pares salen de la dinámica del calcio, sin ajustar U. Prueba de
  nanodominio: un tampón rápido (BAPTA) reduce la liberación y uno lento
  (EGTA) apenas la afecta.

## 2. Reglas de plasticidad

- **Por calcio (B):** Shouval [9]; Graupner-Brunel [10] con sinapsis
  biestable; ajuste a neocorteza [12].
- **Triplete y voltaje (B):** [13, 14, 15], como respaldo fenomenológico.
- **Tres factores y trazas de elegibilidad (B):** de/dt = −e/τ + STDP;
  dw/dt = η·M(t)·e [16, 17]; ventana de dopamina de 0,3–2 s en estriado [18].
- **Plasticidad de escala conductual (B):** una meseta dendrítica potencia
  entradas activas en ±2 s [22, 23]; requiere al menos dos compartimentos.
- **Homeostasis (E/B):** escalado multiplicativo con τ de horas a días [24,
  25]; STDP inhibitoria para el equilibrio E/I [26]. D: la homeostasis lenta
  no basta para estabilizar el aprendizaje hebbiano; hacen falta procesos
  compensatorios rápidos [27].
- **Metaplasticidad (B):** umbral deslizante BCM [28].
- **Plasticidad estructural (B):** recambio de espinas [29, 30].
- **Cómputo dendrítico (B):** espigas NMDA y mesetas [31].

## 3. Memoria

Engramas (B) [32, 33], con asignación sesgada por excitabilidad [34];
marcaje y captura sináptica (B) [35, 36]; olvido en ley de potencias por
sinapsis con varias escalas de tiempo (B) [37]; atractores [38]; repetición
durante ondas agudas: interrumpirla empeora el aprendizaje [39] y
prolongarla lo mejora [40].
*Criterios:* completar patrones desde el 30–50 % de la pista por encima de un
control con pesos barajados; retención en ley de potencias con sinapsis en
cascada y exponencial sin ellas; captura sólo dentro de la ventana temporal;
la ablación de la repetición reduce la consolidación.

## 4. Percepción y procesamiento predictivo

Unidades de error de Rao-Ballard (B como modelo) [42]; neuronas de
discrepancia en V1 (B) [43]. Principio de energía libre (D como teoría
empírica; difícil de refutar como principio) [44], con críticas [45, 46].
Implementable de forma local, sin retropropagación: ε = x − Wŷ,
ΔW ∝ εŷᵀ. *Criterio:* respuestas de discrepancia tras exponer una secuencia,
controlando la adaptación simple con un control de muchos estándares.

## 5. Emoción, interocepción y neuromoduladores

Error de predicción de recompensa δ = r + γV′ − V (E) [47]; codificación
distribucional (B) [48]; alternativa causal (D) [49]. Inferencia interoceptiva
y alostasis (S–B) [50–53]. Aprendizaje por refuerzo homeostático (B,
comprobable) [54]: recompensa = reducción del impulso ||h* − h||, que conecta
directamente con el estado de ATP de Ultron.
*Criterio:* la conducta cambia con el estado interno (déficit de energía) sin
cambiar el código de recompensa; control con la variable interoceptiva fijada.

## 6. Metacognición y yo

Confianza como probabilidad posterior de acierto leída del mismo acumulador
de evidencia (B) [55–57]. Teoría del automodelo de Metzinger (S). Sentido de
agencia por comparador y copia eferente (B) [58].
*Criterios:* meta-d′/d′ > 0 [59]; abstención por encima del azar en ensayos
de poca evidencia; distinguir cambios propios de impuestos, que se degrada al
retrasar la copia eferente.

## 7. Restricciones energéticas (E)

En el presupuesto de Attwell y Laughlin, ≈ 47 % de la energía de señalización
va a potenciales de acción y ≈ 34 % a corrientes postsinápticas [60]; la
revisión posterior da más peso a las sinapsis [61]; axones eficientes [62, 63]; disparo escaso óptimo de 1–4 Hz [64]; ATP
presináptico sintetizado a demanda [65]. La memoria a largo plazo cuesta
energía: acorta la supervivencia en ayuno [66] y está regulada por el flujo
de energía en moscas [67]; modelo de plasticidad eficiente [68]. En ratones
con restricción de comida se reducen las corrientes AMPA, se conserva la
frecuencia y la selectividad de orientación se ensancha ≈ 32 %, dependiente
de leptina [69 ✓]: **objetivo directo y refutable para la neurona acoplada a
ATP de Ultron**.

## Hitos propuestos (criterio y control crítico)

1. Canales de Ca y liberación en nanodominio: pendiente 3,5–4,5; BAPTA reduce
   la liberación y EGTA apenas.
2. Depresión dependiente de actividad ligada al ATP; desaparece con ATP fijo.
3. NMDA + Ca en espina + Graupner-Brunel: reproducir Inglebert 2020 [11]; sin
   Mg o con NMDA bloqueado no hay LTP.
4. Red recurrente E/I con STDP inhibitoria y escalado: tasas estables y
   asambleas; quitar la STDP inhibitoria produce actividad desbocada.
5. Tarea medible (separar 2–4 patrones temporales o asociación con retardo)
   con lectura también local; controles: pesos congelados, tiempos barajados
   y reservorio aleatorio.
6. Dos compartimentos + plasticidad de escala conductual: campo de lugar en
   un ensayo; sin meseta no hay campo.
7. Aprendizaje por recompensa de tres factores en un entorno; dopamina
   aleatoria o τ → 0 como controles.
8. Marcaje y captura + repetición: rescate dentro de la ventana; olvido en ley
   de potencias; ablación de la repetición.
9. Impulso interoceptivo de energía: reproducir el compromiso de Padamsey
   [69]; control con el impulso fijado.
10. Confianza y agencia: meta-d′ > 0 y discriminación propia/ajena
    dependiente de la copia eferente.

## Preguntas abiertas donde Ultron puede aportar

- ¿Predice una sinapsis limitada por energía la dependencia de la STDP con el
  calcio externo?
- ¿Cuál es la sinapsis mínima con varias escalas de tiempo que da olvido en
  ley de potencias bajo límites metabólicos?
- ¿Hacen falta neuronas de error explícitas o emergen de la plasticidad E/I?
- ¿Puede surgir la confianza sin un módulo dedicado?
- ¿Es el coste energético de consolidar un límite cuantitativo de cuánto se
  puede recordar?

## Referencias

1. Borst y Sakmann 1996, Nature. 10.1038/383431a0
2. Bollmann, Sakmann y Borst 2000, Science. 10.1126/science.289.5481.953
3. Lou, Scheuss y Schneggenburger 2005, Nature. 10.1038/nature03568
4. Dodge y Rahamimoff 1967, J Physiol. 10.1113/jphysiol.1967.sp008367
5. Tsodyks y Markram 1997, PNAS. 10.1073/pnas.94.2.719
6. Tsodyks, Pawelzik y Markram 1998, Neural Comput. 10.1162/089976698300017502
7. Jahr y Stevens 1990, J Neurosci. 10.1523/JNEUROSCI.10-09-03178.1990
8. Destexhe, Mainen y Sejnowski 1994, J Comput Neurosci. 10.1007/BF00961734
9. Shouval, Bear y Cooper 2002, PNAS. 10.1073/pnas.152343099
10. Graupner y Brunel 2012, PNAS. 10.1073/pnas.1109359109
11. Inglebert et al. 2020, PNAS. 10.1073/pnas.2013663117 ✓
12. Chindemi et al. 2022, Nat Commun. 10.1038/s41467-022-30214-w
13. Pfister y Gerstner 2006, J Neurosci. 10.1523/JNEUROSCI.1425-06.2006
14. Sjöström, Turrigiano y Nelson 2001, Neuron. 10.1016/S0896-6273(01)00542-6
15. Clopath et al. 2010, Nat Neurosci. 10.1038/nn.2479
16. Frémaux y Gerstner 2016, Front Neural Circuits. 10.3389/fncir.2015.00085
17. Gerstner et al. 2018, Front Neural Circuits. 10.3389/fncir.2018.00053
18. Yagishita et al. 2014, Science. 10.1126/science.1255514
19. He et al. 2015, Neuron. 10.1016/j.neuron.2015.09.037
20. Brzosko, Schultz y Paulsen 2015, eLife. 10.7554/eLife.09685
21. Izhikevich 2007, Cereb Cortex. 10.1093/cercor/bhl152
22. Bittner et al. 2017, Science. 10.1126/science.aan3846
23. Milstein et al. 2021, eLife. 10.7554/eLife.73046
24. Turrigiano et al. 1998, Nature. 10.1038/36103
25. Turrigiano 2008, Cell. 10.1016/j.cell.2008.10.008
26. Vogels et al. 2011, Science. 10.1126/science.1211095
27. Zenke, Agnes y Gerstner 2015, Nat Commun. 10.1038/ncomms7922
28. Abraham y Bear 1996, Trends Neurosci. 10.1016/S0166-2236(96)80018-X
29. Holtmaat y Svoboda 2009, Nat Rev Neurosci. 10.1038/nrn2699
30. Butz y van Ooyen 2013, PLoS Comput Biol. 10.1371/journal.pcbi.1003259
31. Poirazi y Papoutsi 2020, Nat Rev Neurosci. 10.1038/s41583-020-0301-7
32. Liu et al. 2012, Nature. 10.1038/nature11028
33. Josselyn y Tonegawa 2020, Science. 10.1126/science.aaw4325
34. Han et al. 2007, Science. 10.1126/science.1139438
35. Frey y Morris 1997, Nature. 10.1038/385533a0
36. Redondo y Morris 2011, Nat Rev Neurosci. 10.1038/nrn2963
37. Benna y Fusi 2016, Nat Neurosci. 10.1038/nn.4401
38. Hopfield 1982, PNAS. 10.1073/pnas.79.8.2554
39. Girardeau et al. 2009, Nat Neurosci. 10.1038/nn.2384
40. Fernández-Ruiz et al. 2019, Science. 10.1126/science.aax0758
41. Ólafsdóttir, Bush y Barry 2018, Curr Biol. 10.1016/j.cub.2017.10.073
42. Rao y Ballard 1999, Nat Neurosci. 10.1038/4580
43. Keller y Mrsic-Flogel 2018, Neuron. 10.1016/j.neuron.2018.10.003
44. Friston 2010, Nat Rev Neurosci. 10.1038/nrn2787
45. Walsh et al. 2020, Ann NY Acad Sci. 10.1111/nyas.14321
46. Bowers y Davis 2012, Psychol Bull. 10.1037/a0026450
47. Schultz, Dayan y Montague 1997, Science. 10.1126/science.275.5306.1593
48. Dabney et al. 2020, Nature. 10.1038/s41586-019-1924-6
49. Jeong et al. 2022, Science. 10.1126/science.abq6740
50. Barrett y Simmons 2015, Nat Rev Neurosci. 10.1038/nrn3950
51. Seth 2013, Trends Cogn Sci. 10.1016/j.tics.2013.09.007
52. Sterling 2012, Physiol Behav. 10.1016/j.physbeh.2011.06.004
53. Petzschner et al. 2021, Trends Neurosci. 10.1016/j.tins.2020.09.012
54. Keramati y Gutkin 2014, eLife. 10.7554/eLife.04811
55. Kiani y Shadlen 2009, Science. 10.1126/science.1169405
56. Fleming y Daw 2017, Psychol Rev. 10.1037/rev0000045
57. Fleming 2024, Annu Rev Psychol. 10.1146/annurev-psych-022423-032425 ✓
58. Haggard 2017, Nat Rev Neurosci. 10.1038/nrn.2017.14
59. Fleming y Lau 2014, Front Hum Neurosci. 10.3389/fnhum.2014.00443
60. Attwell y Laughlin 2001, J Cereb Blood Flow Metab. 10.1097/00004647-200110000-00001
61. Harris, Jolivet y Attwell 2012, Neuron. 10.1016/j.neuron.2012.08.019
62. Alle, Roth y Geiger 2009, Science. 10.1126/science.1174331
63. Sengupta et al. 2010, PLoS Comput Biol. 10.1371/journal.pcbi.1000840
64. Levy y Baxter 1996, Neural Comput. 10.1162/neco.1996.8.3.531
65. Rangaraju, Calloway y Ryan 2014, Cell. 10.1016/j.cell.2013.12.042
66. Mery y Kawecki 2005, Science. 10.1126/science.1111331
67. Plaçais y Preat 2013, Science. 10.1126/science.1226018
68. Li y van Rossum 2020, eLife. 10.7554/eLife.50804
69. Padamsey et al. 2022, Neuron. 10.1016/j.neuron.2021.10.024 ✓
