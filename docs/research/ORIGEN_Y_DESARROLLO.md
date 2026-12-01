# Revisión: autoorganización, origen de la vida, genes, bioelectricidad y neurodesarrollo

Revisión bibliográfica de diciembre de 2026 para orientar las etapas 2 y 3.
Estado de la evidencia: **E** establecida, **B** bien apoyada, **D** discutida,
**S** especulativa. Las DOI marcadas con ✓ se comprobaron en la búsqueda; las
demás proceden de fuentes secundarias y deben verificarse antes de citarlas
formalmente.

## 1. Autoorganización y origen de la vida

**Conjuntos autocatalíticos (teoría RAF).** Un subconjunto de reacciones es
RAF si cada reacción está catalizada por algo producible desde un conjunto
«alimento» y todo reactivo puede construirse desde él. El RAF máximo se
obtiene en tiempo polinómico por poda iterada [1]. Matemática: B; presencia en
metabolismo real: B [2]; vía real hacia la vida: S. Para Ultron: acoplar la
estructura a cinética de acción de masas, porque un RAF estructural puede no
persistir dinámicamente.
*Criterio de emergencia:* el RAF se detecta a posteriori en una red generada
por la química del motor, sin catálisis asignada a mano, persiste sólo con
alimento y colapsa en el orden predicho al quitar un catalizador.
*Pregunta abierta:* estabilidad frente a reacciones parásitas cuando la
catálisis sale de la física y no de asignación aleatoria.

**Teoría de redes de reacción (Feinberg).** E. Deficiencia δ = n − ℓ − s. Una
red débilmente reversible con δ = 0 y cinética de acción de masas tiene un
único equilibrio positivo, localmente asintóticamente estable, por clase de
compatibilidad [3]; la convergencia global es la conjetura del atractor
global, no demostrada en general. Uso inmediato como validador: las
redes de deficiencia cero del motor (con acción de masas) no pueden oscilar
ni ser biestables.

**Termodinámica de no equilibrio.** La mínima producción de entropía de
Prigogine sólo vale cerca del equilibrio (E). La «adaptación disipativa» de
England [4, 5] está demostrada para modelos concretos; como explicación
general de la vida es D/S. Implementable ya: balance detallado local
k₊/k₋ = exp(−ΔG°/RT) y tasa de producción de entropía σ = Σ J·A/T ≥ 0. La
relación de incertidumbre termodinámica, Var(J_τ)/⟨J_τ⟩² · Σ_τ ≥ 2k_B con Σ_τ
la entropía producida en la ventana τ [6], exige dinámica estocástica en
estado estacionario: aplicarla a la sintasa requiere una versión estocástica,
porque el motor actual es determinista y no estacionario.

**Protocélulas (quimiotón de Gánti).** Tres subsistemas autocatalíticos
acoplados: metabolismo, polímero plantilla y membrana [7]. B como modelo
conceptual, sin realización experimental. *Criterio:* división espontánea sin
regla explícita, periodo estable (CV < 20 % en ≥ 10 generaciones) y herencia
de composición. Aportación posible (S, búsqueda de antecedentes pendiente): una
energética como la de Ultron no aparece en los modelos de quimiotón revisados.

**Homoquiralidad.** Amplificación establecida (reacción de Soai [8]); origen
del sesgo inicial D. Modelo de Frank: autocatálisis más inhibición mutua da
una bifurcación de horquilla con el exceso enantiomérico como parámetro de
orden. *Criterio:* desde mezcla racémica, ee → ±1 por encima de una tasa
crítica, con reparto 50/50 entre semillas.

**Teoría del ensamblaje.** Índice de ensamblaje y «Assembly» [9]. D: se
argumenta que no explica la selección [10] y que equivale a medidas de
compresión. Uso sólo descriptivo, junto a complejidad por compresión.

## 2. Genes, epigenética y destino celular

Interruptor biestable [11]: du/dt = α₁/(1 + vⁿ) − u y simétrica. Inhibición
mutua con autoactivación (PU.1–GATA1) [12]. Biestabilidad en redes génicas: E.
Paisaje de Waddington cuantitativo: B como descripción ajustada a datos [13],
no mecanístico; U = −ln P sólo existe para dinámica de gradiente.
Caso neural natural: identidad dorsoventral del tubo neural por Shh con
represión cruzada Pax6/Olig2/Nkx2.2.
*Criterios:* histéresis, memoria de destino tras retirar la señal, número de
atractores obtenido muestreando cuencas (no fijado) y tasa de cambio inducida
por ruido según el número de moléculas.
*Puente propio posible (S, comprobable):* cómo el estado metabólico
(acetil-CoA, NAD+/NADH, SAM) ajusta parámetros de cromatina y de la red
génica. Ultron ya modela esos metabolitos.

## 3. Bioelectricidad y homeostasis más allá de la neurona

Modelo de referencia BETSE [14]: flujos GHK o Nernst-Planck por célula,
uniones gap I = g(Vi − Vj) dependientes de voltaje y realimentación por
canales HCN/Kir que permite Vmem biestable. Prepatrones bioeléctricos en
*Xenopus* y planarias: B [15]; un «código» instructivo general: D/S.
*Criterio:* dominios estables de Vmem desde condiciones uniformes sólo por
uniones gap más realimentación; sobreviven a perturbar una célula; bloquear
uniones gap los elimina.
Alostasis (regulación predictiva de consignas) [16]: conceptual, D como
teoría distinta de la homeostasis.

## 4. Neurodesarrollo

- **Información posicional.** Gradiente c(x) = c₀e^(−x/λ), λ = √(D/k).
  Gradientes opuestos Shh/BMP dan posición con error de ≈ 1 célula [17] (B).
- **Patrones de Turing.** Red Bmp–Sox9–Wnt en los dedos [18] (B). *Criterio:*
  la longitud de onda medida coincide con la del análisis de estabilidad
  lineal (±10 %) y cambia como se predice al escalar la difusión.
- **Guía axonal.** Quimiotaxis del cono de crecimiento con umbral de detección
  de ≈ 1–2 % de diferencia (dato pendiente de verificar).
- **Cableado dependiente de actividad.** Ondas retinianas espontáneas [19] (E)
  más plasticidad hebbiana con competencia generan mapas topográficos.
- **Periodos críticos.** Se abren con la maduración de la inhibición PV [20]
  (B); la inhibición cambia qué se aprende sin cambiar la regla [21].
  *Criterio:* el cambio de dominancia ocular tras privación monocular sólo
  ocurre en una ventana que se desplaza al cambiar la conductancia GABA.

## Hitos propuestos (orden y criterio refutable)

1. Validadores de red de reacción: δ = 0 con acción de masas tiene un
   equilibrio único y localmente estable; Wegscheider y balance detallado;
   TUR en una versión estocástica de la sintasa.
2. Homoquiralidad de Frank con bifurcación y reparto simétrico.
3. Conjunto autocatalítico desde la química del motor.
4. Protocélula tipo quimiotón con división espontánea.
5. Interruptor génico con entradas metabólicas: histéresis y memoria.
6. Tejido bioeléctrico: dominios de Vmem que dependen de uniones gap.
7. Tubo neural: Shh/BMP + red Pax6/Olig2/Nkx2.2 con error ≤ 1–2 células.
8. Reacción-difusión con longitud de onda predicha.
9. Mapa retinotópico por ondas + plasticidad; se pierde con ondas barajadas.
10. Periodo crítico por maduración PV, desplazable con GABA.

## Referencias

1. Hordijk y Steel 2004, J Theor Biol 227:451. 10.1016/j.jtbi.2003.11.020 ✓
2. Xavier, Hordijk, Kauffman, Steel y Martin 2020, Proc R Soc B 287:20192377. 10.1098/rspb.2019.2377 ✓
3. Feinberg 2019, *Foundations of Chemical Reaction Network Theory*, Springer.
4. England 2015, Nat Nanotechnol 10:919. 10.1038/nnano.2015.250 ✓
5. Horowitz y England 2017, PNAS 114:7565. 10.1073/pnas.1700617114 ✓
6. Barato y Seifert 2015, Phys Rev Lett 114:158101. 10.1103/PhysRevLett.114.158101
7. Gánti 2003, *The Principles of Life*, Oxford University Press.
8. Soai et al. 1995, Nature 378:767. 10.1038/378767a0
9. Sharma et al. 2023, Nature. 10.1038/s41586-023-06600-9 ✓
10. Jaeger 2024, J Mol Evol. 10.1007/s00239-024-10163-2 ✓
11. Gardner, Cantor y Collins 2000, Nature 403:339. 10.1038/35002131
12. Huang, Guo, May y Enver 2007, Dev Biol 305:695. 10.1016/j.ydbio.2007.02.036 ✓
13. Sáez et al. 2022, Cell Syst 13:12. 10.1016/j.cels.2021.08.013 ✓
14. Pietak y Levin 2016, Front Bioeng Biotechnol 4:55. 10.3389/fbioe.2016.00055 ✓
15. Levin 2021, Cell 184:1971–1989 (DOI por verificar).
16. Sterling 2012, Physiol Behav (DOI por verificar).
17. Zagorski et al. 2017, Science 356:1379. 10.1126/science.aam5887 ✓
18. Raspopovic, Marcon, Russo y Sharpe 2014, Science 345:566. 10.1126/science.1252960 ✓
19. Ackman, Burbridge y Crair 2012, Nature 490:219. 10.1038/nature11529 ✓
20. Hensch 2005, Nat Rev Neurosci 6:877. 10.1038/nrn1787 ✓
21. Toyoizumi et al. 2013, Neuron 80:51. 10.1016/j.neuron.2013.07.022 ✓
