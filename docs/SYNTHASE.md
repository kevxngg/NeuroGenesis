# ATP sintasa reversible con potencial de fosforilación matricial (v0.20)

La auditoría de v0.19 ([AUDIT_V020.md](AUDIT_V020.md)) mostró que la sintasa de
carga fija seguía sintetizando ATP cuando la afinidad real, calculada con la
misma química del ATP que usa la bomba Na/K, era negativa. v0.20 añade un modo
opcional que calcula la dirección y la velocidad de la sintasa con el ATP, ADP,
Pi, agua y protones reales de la matriz, y compara ambos modos con un diseño
registrado antes de observar la intervención.

## Reacción, afinidad y ley

```text
ADP3- + HPO4(2-) + H+_m + n H+_IMS  ->  ATP4- + H2O + n H+_m        n = 8/3
Q_h  = ([ADP]/c0)([Pi]/c0)([H+]_m/H_ref) / (([ATP]/c0) a_w)          c0 = 1 M
A    = G0 + RT ln Q_h + n F pmf          pmf = psi + (RT/F) ln(H_IMS/H_m)
s    = (ADP/K_D)(Pi/K_P)(H_m/K_H)(H_IMS/H_m)^n      p = (ATP/K_T) a_w
L    = A/RT - ln s + ln p                (no depende de concentraciones)
J    = V (sigma(L) s - sigma(-L) p)/(1 + s + p)
```

Propiedades comprobadas en Rust (CI Linux) y recalculadas por Python fila a
fila: J+/J- = exp(A/RT), J = 0 en A = 0, J·A >= 0, |J| <= V, sólo síntesis
sin ATP, sólo hidrólisis sin ADP, Pi o H del IMS, punto calculado a mano
J+ = J- = V/6, rechazo atómico de pasos inválidos y convergencia. G0 =
-30,5 kJ/mol es la misma hipótesis condicional de la bomba (sin corrección de
temperatura, Mg ni actividades); K_D = K_P = K_T = 0,1 mM y K_H = H_ref (pH 7)
son escalas no identificadas; V = 5e-15 mol/s y n = 8/3 (anillo c8; Watt et al.
2010). PiC (Pi + 2 H) y ANT (una carga) siguen separados: n no incluye su
coste. La derivación y la ley rígida descartada están en el
[diseño](superpowers/specs/2026-12-02-reversible-synthase-design.md).

Fuentes: [Watt 2010](https://doi.org/10.1073/pnas.1011099107),
[Alberty y Goldberg 1992](https://doi.org/10.1021/bi00158a025),
[Rosing y Slater 1972](https://doi.org/10.1016/0005-2728(72)90116-8),
[Beard 2005](https://doi.org/10.1371/journal.pcbi.0010036).

## Diseño registrado

[Registro](science-superpowers/preregistrations/2026-12-02-reversible-synthase.md)
congelado en `10a9ab7` antes del estudio. Fixture nominal `open` de v0.19;
10 s, dt 2,5 µs, muestras 1 ms; cinco pulsos de 0,2 A/m². Brazos reposo/tren:
fixed, reversible, rev_g0_weak (G0 -27,9), rev_g0_strong (G0 -33,5) y
rev_no_o2; reversible repetido a 1,25 µs.

```sh
cargo run --release --example substrate_supply -- output/synthase --synthase
python reference/validate_synthase.py output/synthase
```

## Resultado registrado

| Componente | Resultado |
|---|---|
| C1: ATP_rest(10 s) >= 0,5 máx (reversible) | Sí: 1,666 frente a máx 1,889 mM |
| C2: \|delta\| Na_i y K_o menor a 10 s que a 0,35 s | Sí, ambos |
| Convergencia (reversible frente a mitad de paso) | Sí: 3,1e-11 V; 3,0e-10 |
| **Estado primario** | **supported** |
| H1: ATP_rest(10 s) reversible < fixed | Sí: 1,666 frente a 2,007 mM (-17 %), con las tres G0 |
| M: alguna tasa de sintasa < 0 sin O2 | Sí, pero la regla no discrimina (ver abajo) |
| T: fixed gira contra su afinidad real (G0 -30,5) | Sí: 94,2 % de las muestras, peor -4,44 kJ/mol |
| T: reversible nunca contra su afinidad | Brazo `reversible`: 0 de 10 000 (garantizado por construcción) |

Todos los criterios se evalúan a 10 s: ningún brazo está en estado
estacionario (el ATP reversible baja ~0,028 mM/s entre 2 y 10 s; una
extrapolación lineal incumpliría C1 hacia 35-40 s). C1 «supported» significa
«dentro de 10 s». C2 tampoco discrimina entre modos: fixed la cumple con cifras
casi iguales (f10 8,05/17,00 % frente a 8,22/17,17 %). La recuperación es lenta
(tau ~110 s) y la deriva de reposo es comparable a la perturbación del tren;
la sintasa no cambia la recuperación iónica.

**M, regla débil.** La tasa mínima registrada (-1,68e-16 mol/s) aparece a 2 ms,
en el transitorio inicial, y es la misma en el brazo nominal con O2: la regla
«alguna muestra < 0» también se cumple con O2. La evidencia sustantiva es
exploratoria: sin O2 hay hidrólisis sostenida desde 0,071 s (9944 muestras) con
pmf que cae a 0,054 V; con O2 no hay ninguna muestra negativa después de 50 ms.

**T depende de G0.** Recalculado sobre `fixed_rest`:

| G0 de la auditoría, kJ/mol | Muestras contra la afinidad | ATP sintetizado contra la afinidad |
|---:|---:|---:|
| -33,5 | 96,2 % | 82,6 % |
| -30,5 | 94,2 % | 76,1 % |
| -29,0 | 49,8 % | 41,2 % |
| -28,6 | 29,5 % | 25,1 % |
| -27,9 | 16,6 % | 14,4 % |
| -26,0 | 0 % | 0 % |

-28,6 es aproximadamente -30,5 a 298 K llevado a 279,45 K con ΔH ≈ 0. La
afirmación robusta es de consistencia interna: con la G0 que usa la bomba de la
misma célula, la sintasa de carga fija sintetiza contra su afinidad; la
magnitud varía de 14 a 83 % del ATP sintetizado dentro del rango registrado y
desaparece por encima de ~-26 kJ/mol. Para los brazos reversibles T es
verificación de código (J·A >= 0 por construcción), no un resultado del modelo.

El indicador agregado de T sobre todos los brazos reversibles es `False`: el
brazo de sensibilidad rev_g0_weak, cuya propia química usa G0 = -27,9, tiene
1 de 10 000 muestras en contra cuando se audita con G0 = -30,5. Es la
discrepancia esperada entre dos valores de G0, no una violación dentro de su
propio modelo (allí J·A >= 0 se exige en cada fila). Se informa sin reetiquetar.

| Brazo | ATP_c reposo 10 s, mM | ATP_m / ADP_m, mM | Pi_m, mM | pH IMS / matriz | psi, mV | A final, kJ/mol | f10 Na / K |
|---|---:|---|---:|---|---:|---:|---|
| fixed | 2,007 | 0,160 / 0,040 | 0,021 | 8,12 / 7,09 | 282,5 | -1,26 | 8,05 % / 17,00 % |
| reversible | 1,666 | 0,019 / 0,181 | 0,159 | 7,68 / 7,03 | 263,9 | +12,84 | 8,22 % / 17,17 % |
| rev_g0_weak | 1,667 | 0,019 / 0,181 | 0,159 | 7,68 / 7,03 | 263,9 | +15,43 | 8,22 % / 17,16 % |
| rev_g0_strong | 1,664 | 0,019 / 0,181 | 0,160 | 7,68 / 7,03 | 263,8 | +9,87 | 8,23 % / 17,17 % |
| rev_no_o2 | 0,063 | 0,0004 / 0,200 | 1,500 | 6,93 / 6,69 | 67,5 | -15,58 | -11,97 % / -1,10 % |

La afinidad final del brazo fixed se calcula con G0 = -30,5 sobre su estado.
Las tres G0 dan prácticamente el mismo ATP: el resultado no depende de esa
incertidumbre en este fixture, porque la sintasa reversible no opera cerca de
su equilibrio sino limitada cinéticamente.

## Interpretación (exploratoria, no registrada; revisada tras revisión crítica)

H1 compara leyes completas, no sólo energéticas: el modo reversible cambia a
la vez el potencial (química real) y la cinética (acción de masas de protones,
pesos de voltaje). Los datos atribuyen la bajada de ATP a la cinética y a la
puerta respiratoria, no al potencial de fosforilación:

- La sintasa reversible opera lejos del equilibrio: A ≈ +11 kJ/mol desde
  0,35 s y +12,8 al final; cambiar G0 en ±3 kJ/mol mueve el ATP sólo 0,2 %.
- En el estado final del brazo reversible, el prefactor de la ley legacy daría
  1,86e-15 mol/s; la ley nueva da 2,0e-16 (unas 10 veces menos) con las mismas
  concentraciones. La diferencia es (H_IMS/H_m)^(8/3) ≈ 0,018 con el IMS
  alcalino (pH 7,68 frente a 7,03), mientras la ley legacy satura sus términos
  de protones a 1e-6 mol/m³. Ese pH invertido procede del fixture H/K de v0.19
  (B3): todo resultado reversible hereda ese artefacto.
- Resultado al filo de la puerta respiratoria fija: la pmf reversible es
  0,22792 V frente al corte 10 F pmf = 220 kJ/mol (0,22801 V); nad_drive 0,038
  frente a 0,683 en fixed, y el NAD matricial está reducido al 86 % (fixed:
  0,6 %). La pmf de fixed (0,2252 V) sigue subiendo hacia el mismo corte. El
  tamaño de H1, y posiblemente su signo a tiempos mayores, depende de
  `nad_redox_j_mol` = 220 kJ/mol, que no es termodinámico y no se varió.
- El NAD citosólico del brazo reversible cae a 0,002 mM (fixed 0,249) y la
  glucólisis casi se detiene. Dos hipótesis compiten, sin comprobar: (a) la
  respiración frenada acumula NADH matricial y paraliza las lanzaderas;
  (b) el cambio de psi y del pH del IMS sobre la AGC electrogénica. La (a)
  es más directa con los datos de nad_drive.
- Sin O2 la sintasa hidroliza ATP para sostener psi (67 mV); el borde O2 = 0
  es un sumidero, no anoxia fisiológica.

Redacción que sí apoyan los datos: sustituir la ley legacy (carga fija más
cinética de protones casi saturada) por la ley reversible acotada baja el ATP
de reposo a 10 s un 17 %; en este fixture la reducción la fijan la acción de
masas de protones con un IMS alcalino y la puerta redox fija de la
respiración, no el potencial de fosforilación (+11 a +13 kJ/mol). El brazo
legacy sintetiza contra la química del ATP de la propia bomba en 17-94 % de
las muestras según G0 dentro del rango registrado.

## Verificación y límites

El brazo fixed reproduce byte a byte las trayectorias `open` de v0.19. Las
salidas locales se generaron con `e5bf0be`; las cifras se repiten exactamente
en CI Linux, y la evidencia citada en la publicación procede del CI del commit
final (incluye la columna `atp_scale` que se añadió después).
Python recalcula ley, afinidad, balance detallado (100 000 filas comprobadas,
10 sin ambas direcciones), disipación, CHNOP, tres reservas de protones,
carga, transporte externo, frontera, bomba, electrodo y convergencia.
Tras observar las salidas se corrigió una comprobación de verificación (no una
regla de decisión): la igualdad del estado inicial excluye ahora las tasas
instantáneas derivadas `synth_rate` y `food_rate`, que difieren en t = 0 entre
modos (1e-24 mol/s frente a 0); todos los estados y extensiones siguen
exigidos iguales. Es verificación del modelo, no validación fisiológica.

No hay cierre termodinámico global: la respiración usa una puerta directa con
energías redox fijas; lanzaderas con ensayos heterogéneos; transporte externo
sólo H/K con K_IMS finito; glucólisis/TCA agregadas; fronteras sin exportación
de productos; G0 sin corrección de temperatura, Mg ni actividades.

## Pendiente para v0.21 (prioridad según esta evidencia)

1. Separar energética y cinética de la sintasa con brazos registrados: ley
   acotada con saturación de protones tipo legacy, y prefactor legacy con la
   afinidad real como puerta. Sin eso H1 no tiene atribución causal.
2. Sensibilidad registrada a `nad_redox_j_mol` (p. ej. 210 y 230 kJ/mol) y,
   después, respiración reversible con potencial redox real de NADH/NAD y Q:
   la puerta fija de 220 kJ/mol es ahora el límite que fija la pmf.
3. pH del IMS: el gradiente invertido del fixture H/K condiciona la cinética
   reversible (B3); transporte externo multiespecie/Donnan y tampón del IMS.
4. Reoxidación del NAD citosólico (hipótesis a/b de la interpretación) con un
   estudio separado, sin cambiar a la vez sintasa, lanzaderas y LDH.
5. Ventanas más largas: ningún brazo está en estado estacionario a 10 s.

