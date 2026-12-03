# Postsinapsis del soma del MNTB (v0.27)

v0.27 une la liberación del cáliz corregido (estudios E–G) con receptores
glutamatérgicos en el soma de la neurona principal del MNTB. Solo describe la
postsinapsis; la plasticidad derivada del Ca2+ queda para v0.28.

## Temperatura de trabajo

25 °C (`postsynaptic::POSTSYNAPTIC_TEMPERATURE_K`), la del dato primario
(Postlethwaite et al. 2007). Se aparta del plan (24 °C) por esa razón. La
neurona HH presináptica corre a 25 °C con Q10 = 3 (dispara: +12,7 mV, 0,22 ms
por encima de −20 mV; a 28 °C ya no supera 0 mV). El terminal conserva el
conjunto corregido de Nakamura a 24 °C, sin escalar (desfase de 1 °C
declarado). Nada hereda `HH_SQUID_TEMPERATURE_K`.

## Modelo y fuentes

| Pieza | Valor | Fuente | Estado |
|---|---|---|---|
| Glutamato en la hendidura | 0,748 mM · e^(−2471 t) | Kufel y Wojcik 2018, tabla 1 (cáliz) | fuente |
| Glutamato, sensibilidad | 1,1 mM, τ 1,2 ms | Clements et al. 1992 (hipocampo en cultivo) | brazo de sensibilidad |
| AMPA | 4 sitios independientes; kb 1e7 /M/s, ku 8e3, ko 20e3, kc 10e3, kd 4e3, kr 15 /s; subconductancias 0,1/0,4/0,7/1,0 | Postlethwaite 2007 vía Kufel y Wojcik 2018, tabla 1, 25 °C | fuente |
| Q10 AMPA | 2,4 | Postlethwaite 2007 | fuente |
| NMDA | C0–C1–C2–O, C2↔D; 2e7 /M/s, 11, 1e7 /M/s, 22, 93, 183,2, 16,8, 3,6 /s a 34 °C | Bartol et al. 2015 (Vargas-Caballero y Robinson 2004) | fuente; camino de bloqueo atrapado omitido |
| Q10 NMDA | 2,0 | Korinek et al. 2010 (1,7–2,2) | elección dentro del rango |
| Bloqueo por Mg2+ | 1/(1 + [Mg]/3,57 mM · e^(−0,062 V/mV)), instantáneo | Jahr y Stevens 1990 | fuente |
| [Mg2+]o | 1 mM | — | hipótesis |
| Sitios de liberación | 554 independientes, superposición lineal | Sätzler et al. 2002 (P9) | hipótesis para P14 |
| Potencial y reversión | −70 mV; 0 mV | — | hipótesis (texto completo no accesible) |
| Conductancia AMPA por densidad | 3,82 nS: pico cuántico −33 pA a −70 mV | mEPSC de Postlethwaite 2007 a 25 °C | calibración declarada |
| Conductancia NMDA por densidad | 2,98 nS (H) / 3,69 nS (I): pico NMDA evocado sin Mg2+ −0,4 nA | Steinert et al. 2010, P18 (0,3–0,5 nA) | calibración declarada |
| Capa de Ca2+ | 0,1 µm bajo un soma de 20 µm, κ 100, τ 50 ms, reposo 50 nM; fracción de Ca2+ NMDA 6,8 %, AMPA 1 % | Schneggenburger et al. 1993 (NMDA) | hipótesis salvo la fracción NMDA |

EPSC(t) = 554 · Σ_j Δr̄_j · I_q(t − t_j), con Δr̄_j el incremento por paso de la
fracción liberada media por sitio y la liberación de cada paso situada al final
del paso. La τ rápida se ajusta por mínimos cuadrados de ln|I| entre el 80 % y
el 20 % del pico, tras el pico.

## Estudio H (registro `ed59211`): unverified

| Medida | Valor |
|---|---|
| τ rápida de `ampa` (semillas 0–199) | 0,627 ms, dentro de [0,57, 0,93] |
| τ con dt 0,5 µs | 0,661 ms: cambio 5,5 % > 2 % |
| Pico | −0,24 nA, fuera de [−4,32, −1,96] nA |
| Estado primario | **unverified** (regla de convergencia) |

El validador independiente reproduce todos los valores. El cambio con el paso
no es un fallo del integrador. La liberación por semilla tiene cola pesada
(mediana 0,002, máximo 0,41): pocas aperturas cerca del sensor dominan la
media. Con otro dt, la misma semilla produce otra secuencia aleatoria, así que
la comparación no está emparejada. Con 200 semillas, la τ de los bloques varía
entre 0,595 y 0,661 ms, y el bloque 0–199 a 0,5 µs es el extremo. El bootstrap
(IC 0,615–0,643 ms) subestimaba esa variabilidad. Diagnóstico exploratorio con
las semillas 0–1999: τ = 0,6216 ms a 1 µs y 0,6156 ms a 0,5 µs (1 %).

## Estudio I (registro `10cb754`): supported

Réplica de H con 2000 semillas no ejecutadas antes (2000–3999), mismas reglas.

| Medida | Valor |
|---|---|
| τ rápida de `ampa` | **0,623 ms** (bootstrap descriptivo 0,616–0,630), dentro de [0,57, 0,93] |
| τ con dt 0,5 µs | 0,614 ms: cambio 1,4 % ≤ 2 % |
| Pico (I2) | −0,20 nA (−0,23 a −0,18), fuera de [−4,32, −1,96] nA |
| Estado primario | **supported**; I2 not_supported, como se predijo |

Descriptivos de I:

| Brazo | Pico (nA) | τ (ms) | Notas |
|---|---:|---:|---|
| respuesta cuántica | −0,033 (calibrado) | 0,47 | — |
| `full` (1 mM Mg2+) | −0,201 | 0,65 | NMDA/AMPA 0,09 en pico |
| `clements` | −0,31 | 0,81 | cuántica −48 pA, τ 0,66 ms |
| `mean_field` | −0,042 | 0,75 | campo medio: liberación unas 4 veces menor |
| `warm35` | −0,17 | 0,43 | τ35/τ25 = 0,70 frente a 0,75 medido |
| `no_mg` | −0,40 (NMDA calibrado) | — | pico NMDA a ≈ 24 ms; no interpretable |

## Interpretación y límites (corregida tras el red-team)

- **«Compatible» en sentido débil.** La τ del modelo (0,623 ms) cae dentro de
  la ventana registrada, pero 1,4 DE por debajo de 0,75 ms. La ventana es la
  media ± 2 DE entre células, no la incertidumbre de la media. También caerían
  dentro `full`, `mean_field` y `clements`, así que discrimina poco. Con otro
  estimador (tiempo del pico a 1/e, exploratorio) la EPSC tarda 0,82 ms: el
  decaimiento no es monoexponencial. No sabemos qué ajuste usó el artículo (solo
  se leyó el resumen). La predicción de H (0,7–0,9 ms) no se cumplió.
- **La τ evocada mide sobre todo la asincronía de la liberación.** Con
  liberación instantánea, la respuesta cuántica decae con τ 0,47 ms, fuera de la
  ventana. La τ sube a 0,62 ms porque la liberación se reparte en el tiempo. Ese
  reparto lo fija la espiga, un HH de calamar llevado a 25 °C con Q10 = 3, no
  una espiga medida en el cáliz. En campo medio la liberación es más lenta y τ
  vale 0,75 ms.
- **Circularidad parcial.** El esquema, las tasas AMPA y el glutamato vienen del
  modelo del cáliz construido sobre Postlethwaite 2007, la misma fuente que el
  dato diana. La τ cuántica es poco más que la del aclaramiento del glutamato
  (0,405 ms). No es una predicción independiente de los receptores.
- **El control de paso no está emparejado.** Con otro dt la misma semilla
  produce otra secuencia aleatoria. En I la τ de `half` (0,6145 ms) cae justo
  fuera del IC bootstrap de `ampa`, y el pico difiere un 10 %. Con 2000
  semillas, el umbral del 2 % es poco exigente. El integrador sí converge: en
  campo medio, determinista, τ = 0,745155 ms a 1 µs y 0,745103 ms a 0,5 µs
  (exploratorio).
- **I no confirma H1 de forma independiente.** Se registró tras ver H y el
  diagnóstico con las semillas 0–1999. Solo aporta semillas nuevas contra el
  ruido de muestreo. H sigue constando como `unverified`.
- **El validador es independiente solo en parte.** Reintegra 3 semillas, el
  campo medio, todos los núcleos cuánticos, la convolución primaria y la
  calibración NMDA en una muestra cada 100 pasos más el entorno del pico.
  La liberación media de las 2000 semillas, las τ descriptivas, el Ca2+ y el
  bootstrap vienen de Rust. Las tasas del validador se transcribieron de la
  misma tabla, así que un error de transcripción no se detectaría. La figura del
  esquema de Kufel y Wojcik no se pudo leer en el XML. El texto confirma la
  unión independiente y que no hay transiciones entre desensibilizados. Que O_i
  y D_i solo conecten con C_i es una lectura no verificada.
- **La amplitud es unas 15 veces menor que la medida.** Hay unas 10 vesículas
  por espiga, frente a las ≈ 95 que implican −3,14 nA / −33 pA. La causa es la
  baja probabilidad de liberación ya vista en G (≈ 0,02 por sitio frente a 0,19
  medido); la calibración cuántica fija los −33 pA.
- **NMDA y Ca2+, no interpretables.** El núcleo NMDA alcanza su máximo a
  ≈ 18 ms y el evocado a ≈ 24 ms, más lento de lo esperado. La conductancia
  NMDA se calibró sobre una liberación ≈ 10 veces menor que la real y cambia
  entre H e I (+24 %), así que el cociente NMDA/AMPA no se interpreta. El Ca2+
  de la capa sigue subiendo a los 30 ms: su «pico» está truncado.
- **Temperatura.** Terminal a 24 °C; neurona y receptores a 25 °C. `warm35`
  acelera solo los receptores: la liberación y el aclaramiento del glutamato
  siguen a 25 °C, y eso sesga el cociente 0,70 frente a 0,75.
- **Convolución.** Como el núcleo vale 0 en t = 0, cada vesícula entra con un
  retraso de un paso (1 µs). Las dos implementaciones usan la misma convención.
- Es una verificación condicional del modelo, no una validación biológica.

## Reproducir

```powershell
cargo run --release --example postsynaptic_epsc -- output/postsynaptic 200 3
```

```powershell
python reference/validate_postsynaptic.py output/postsynaptic H
```

```powershell
cargo run --release --example postsynaptic_epsc -- output/replication 2000 3 2000
```

```powershell
python reference/validate_postsynaptic.py output/replication I
```
