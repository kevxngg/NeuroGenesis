# Respiración: puerta redox fija y potenciales reales (v0.22)

Dos estudios registrados sobre el fixture `reversible` de v0.20 (supplied_icl
v0.18, bomba reversible basal, borde O2 0,2 mM y glucosa 1 mM, membrana externa
H/K nominal, sintasa R). 10 s, dt 2,5 µs, muestras cada 1 ms; reposo y tren de
cinco pulsos de 0,2 A/m² × 1 ms a 100–300 ms; refinamiento a dt 1,25 µs.
Alcance: verificación condicional del modelo, no validación biológica.

## Modelo de respiración

Tres reacciones agregadas, sólo directas:

| Reacción | H+ bombeados | Puerta legacy |
|---|---:|---|
| NADH_m + H+ + ½ O2 → NAD+_m + H2O (NR) | 10 | drive(220 kJ − 10F·pmf) |
| FADH2 + ½ O2 → FAD + H2O (FR) | 6 | drive(140 kJ − 6F·pmf) |
| QH2 (GPS) + ½ O2 → Q + H2O (Qox) | 6 | drive(140 kJ − 6F·pmf) |

drive(x) = 1 − exp(−x/RT) si x > 0, si no 0. 10/6/6 equivale a complejo I (4)
+ III/IV (6) y complejo II (0) + III/IV (6). La energía de 220 kJ/mol coincide
con ΔG°' estándar NADH → O2 = −2F(0,818 + 0,320) V = −219,6 kJ/mol: la puerta
fija es el valor estándar sin cociente de reacción.

### Modo con potenciales reales (`Mitochondria.respiratory_potentials`)

```text
NR:  A_N = −[ΔG°'_N + RT ln( [NAD+][w]/55 M / ([NADH] ([H+]_m/H_ref) a_O2^½) )] − 10F·pmf
     ΔG°'_N = −2F (E°'O2/H2O − E°'NAD+/NADH)
Qox: A_Q = −[ΔG°'_Q + RT ln( [Q][w]/55 M / ([QH2] a_O2^½) )] − 6F·pmf
     ΔG°'_Q = −2F (E°'O2/H2O − E°'Q/QH2)
a_O2 = [O2] / (H(T)·p0),   H(T) = H298 · exp(1500 K · (1/T − 1/298,15 K))
puerta = 1 − exp(−A/RT) si A > 0; 0 si A ≤ 0
```

| Constante | Valor | Fuente |
|---|---|---|
| E°' NAD+/NADH | −0,320 V | Thauer, Jungermann y Decker 1977, Bacteriol Rev 41:100, tabla 5 |
| E°' O2/H2O (O2 gas) | +0,818 V | Thauer 1977; IUPAC-IUBMB 2010 ec. 9-1: 0,81 V |
| E°' ubiquinona | +0,113 V | Thauer 1977 |
| Henry O2 a 298,15 K | 1,3e-5 mol m⁻³ Pa⁻¹, d ln H/d(1/T) = 1500 K | Sander 2023 (doi 10.5194/acp-23-10901-2023), recomendación Rettich et al. 2000 |
| p0, H_ref | 101325 Pa, 1e-4 mol/m³ (pH 7) | convención |

Reactivos agotados: sin NADH, O2 o H+_m la afinidad es −∞ (puerta cerrada);
sin NAD+ es +∞ (la limita la cinética). Se calcula ln[NAD+] − ln[NADH] para no
perder la razón por subdesbordamiento. El modo exige lanzaderas redox: sin
ellas no hay pools NAD/Q matriciales separados y se rechaza con error. FADH2
conserva 140 kJ/mol porque el potencial de su flavoproteína no está
identificado (nota f de Thauer: puede diferir hasta 200 mV).

## Estudio A: sensibilidad a la puerta fija

Registro congelado `e8706ba`. Brazos: puerta NADH de 210, 220 y 230 kJ/mol.

| Puerta | ATP reposo a t = 10 s (mM) | pmf (V) | techo de la puerta (V) | psi (mV) | nad_drive | NADH_m/total | pH_i |
|---|---:|---:|---:|---:|---:|---:|---:|
| 210 | 1,662693 | 0,217556 | 0,217650 | 253,5 | 0,0382 | 0,856 | 7,676 |
| 220 | 1,665938 | 0,227920 | 0,228014 | 263,9 | 0,0382 | 0,856 | 7,677 |
| 230 | 1,667864 | 0,238284 | 0,238378 | 274,3 | 0,0383 | 0,856 | 7,678 |

- P1 (monotonía creciente): **supported**.
- Magnitud: amplitud 0,31 % frente al umbral registrado de 1 %:
  **gate_insensitive**. La predicción registrada era gate_dependent: refutada.
- P2: los tres brazos quedan limitados por su puerta: nad_drive ≈ 0,038, es
  decir, capacidad respiratoria muy por encima del aporte de NADH (con esa
  puerta, la distancia de 0,094 mV al techo es consecuencia directa y no
  evidencia aparte).
- Control 220 idéntico byte a byte a v0.20 reversible; convergencia aprobada
  (máx. |ΔVm| 3,1e-11 V, pools 3,0e-10).

Interpretación (revisada tras el red-team): la puerta fija marca la fuerza
protón-motriz y psi (≈ 10 mV por cada 10 kJ/mol), pero casi no el ATP. El
flujo respiratorio vn tampoco depende de la puerta (+0,29 % entre 210 y 230,
igual que el ATP) y la tasa de la sintasa es plana aunque su afinidad sube de
10,2 a 15,5 kJ/mol: la síntesis sigue al aporte de protones de la
respiración, fijado por el suministro de NADH matricial. Es una hipótesis
compatible con los datos, no un mecanismo probado; v0.21 mostró además que la
ley cinética de la sintasa modula el nivel de ATP (contraste K).

Advertencias: el ATP a 10 s no es estacionario. En todos los brazos alcanza
≈ 1,886–1,890 mM hacia 1,66 s y a 10 s baja 0,0255 mM/s; la amplitud de 0,31 %
equivale a unos 0,2 s de esa deriva. Además, el brazo de 230 kJ/mol viola los
potenciales reales: su pmf (238,3 mV) supera el techo real (≈ 229 mV) y su
afinidad real final es -8,9 kJ/mol.

## Estudio B: potenciales reales

Registro congelado antes de los endpoints (commit `prereg-freeze:` de
`v0.22-real-potential-respiration.md`). 10 trayectorias completas, sin pasos
rechazados.

| Brazo | ATP reposo a t = 10 s (mM) | pmf (V) | techo real (V) | afinidad real final (kJ/mol) | nad_drive | psi (mV) | pH_i / pH_m |
|---|---:|---:|---:|---:|---:|---:|---:|
| gate220 (control) | 1,665938 | 0,227920 | 0,229052 | +1,09 | 0,0382 | 263,9 | 7,677 / 7,029 |
| real_nadh | 1,666062 | 0,228958 | 0,229052 | +0,09 | 0,0382 | 264,9 | 7,678 / 7,029 |
| real_nadh_q | 1,666062 | 0,228958 | 0,229052 | +0,09 | 0,0382 | 264,9 | 7,678 / 7,029 |
| real_nadh_no_o2 | 0,062786 | 0,053783 | 0,194900 | +136,2 | 1 | 67,5 | 6,932 / 6,685 |

- B1 (primario): diferencia relativa de ATP +7,4e-5 (< 1 %): **supported**,
  pero es una prueba de baja severidad: con la pendiente del estudio A (≈ 0,012 %
  de ATP por kJ/mol) la puerta real equivale a una fija de ≈ 221 kJ/mol y se
  esperaba ≈ 1,2e-4. Para fallar haría falta un desplazamiento de ≈ 80 kJ/mol.
  A ya se conocía al registrar B. La mayor diferencia a lo largo de la
  trayectoria es 0,125 %.
- B2: pmf real 1,04 mV mayor que la del control, nad_drive 0,038 < 0,1:
  **supported con este conjunto de parámetros**. El margen entero es la
  diferencia entre el techo real y 220/(10F), 1 kJ/mol o 5 mV de ΔE°': el
  signo está dentro de la incertidumbre de los parámetros (E°' de 25 °C,
  dispersión bibliográfica). `own_gate_bound` usa la misma ecuación que Rust:
  comprueba coherencia, no física.
- B3: **no evaluable** (la regla devuelve supported de forma vacía). En este
  fixture la lanzadera GPS no lleva flujo (QH2 = 0 y Qox = 0 en todas las
  muestras) y real_nadh_q es idéntico byte a byte a real_nadh. La puerta real
  del quinol sólo está verificada por pruebas unitarias; su efecto dinámico
  queda sin medir. La viabilidad previa al registro no comprobó ese flujo.
- T: ninguna muestra con puerta abierta o flujo positivo (vn, Qox_rate) contra
  la afinidad real recalculada en Python; afinidad mínima con puerta abierta
  82 J/mol. Es una verificación de coherencia de la implementación (misma
  ecuación, muestras de 1 ms, no etapas RK4), no una validación termodinámica
  independiente. La parte del quinol es vacía por lo mismo que B3.
- Control gate220 idéntico byte a byte a v0.20 reversible en reposo y tren;
  convergencia aprobada (máx. |ΔVm| 3,1e-11 V, pools 2,9e-10).

Sin O2 externo (el borde a 0 actúa de sumidero) el O2 cae por debajo de
0,01 mM a 36 ms; el ATP llega a 1,284 mM a 0,56 s por glucólisis y cae a
0,063 mM a 10 s, con NADH_m reducido al 98 % y pmf 54 mV. La puerta
termodinámica sigue abierta (afinidad real +136 kJ/mol, nad_drive 1): el
límite es la cinética del O2, no la puerta, así que este brazo no prueba la
puerta real. La pmf la sostiene la sintasa girando en sentido inverso
(hidrólisis, afinidad -15,6 kJ/mol).

Interpretación: con los potenciales de Thauer a 25 °C, la puerta real se
comporta como una fija de ≈ 221 kJ/mol; la pmf sube ≈ 1 mV y el ATP no cambia
de forma apreciable, como anticipaba el estudio A. En este modelo la energía
de la respiración no limita el ATP a 10 s. El signo de la diferencia de pmf
depende de parámetros inciertos. La puerta real sí actúa: 9989 de 10001
muestras de reposo difieren del control, con diferencias de psi de hasta
10,2 mV en el transitorio.

## Límites

E°' a 25 °C aplicados a 279,45 K sin corrección entálpica; sin Mg, fuerza
iónica ni coeficientes de actividad. El O2 termodinámico usa el volumen
citosólico (el del borde de Fick) y la cinética el matricial; con E°' de 37 °C
o la dispersión bibliográfica de E°' el techo se desplaza 1–3 mV, tanto como
el margen de B2 (el volumen del O2 sólo ≈ 0,2 mV). Sin estado estacionario a
10 s. No se modela respiración inversa ni complejos separados (I, III, IV
comparten una puerta agregada). Lanzaderas, glucólisis y TCA siguen sin cierre
termodinámico global; pH y psi no están validados fisiológicamente.
