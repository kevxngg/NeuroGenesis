# Separar cinética y energética de la sintasa (candidato v0.21)

v0.20 implementó una sintasa reversible con afinidad matricial real. Su ATP
citosólico a 10 s fue menor que el del control de carga fija, aunque la
afinidad seguía favoreciendo la síntesis. v0.21 introduce dos contrastes
constitutivos registrados para investigar esa diferencia sin cambiar la
respiración, los suministros o las concentraciones iniciales.

El [registro inmutable](science-superpowers/preregistrations/v0.21-synthase-factorization.md)
se congeló en `5bca9b4`, antes de observar los endpoints nuevos de 10 s.
El [diseño](superpowers/specs/v0.21-synthase-factorization-design.md) contiene
la derivación y el diagnóstico de rigidez. Son controles matemáticos del
modelo, con parámetros condicionales; todavía no identifican una cinética
experimental de ATP sintasa neuronal.

## Cuatro leyes y dos contrastes

Se conserva la reacción y afinidad de [SYNTHASE.md](SYNTHASE.md):

```text
ADP + Pi + H_m + n H_IMS -> ATP + agua + n H_m ; n = 8/3
A = deltaG_h + n F pmf
deltaG_h = G0 + RT ln{[ADP][Pi]/(c0[ATP]) * (H_m/H_ref) / a_w}
pmf = psi + (RT/F) ln(H_IMS/H_m)
```

Concentraciones en mol/m³, c0 = 1000 mol/m³, H_ref = 1e-4 mol/m³,
a_w = [agua]/55000 mol/m³; A y G0 en J/mol, psi y pmf en V. G0 = -30500
J/mol es exactamente la hipótesis química de v0.20 y de la bomba Na/K.
No se corrige aquí la incertidumbre de temperatura, Mg o actividades.

| Brazo | Selector | Ley después de 50 ms | Interpretación |
|---|---:|---|---|
| R: mass_action | 0 | Ley reversible de v0.20, aritmética conservada | Referencia |
| S: proton_saturated | 1 | Ley acotada con saturación protónica y balance detallado | Control cinético reversible |
| G: real_gate | 2 | Prefactor legacy, puerta de afinidad real | Diagnóstico sólo hacia síntesis |
| F: fixed_after_warmup | 3 | Prefactor legacy, carga fija de 50 kJ/mol | Diagnóstico de la inconsistencia histórica |

Para S, con sat(c,k) = c/(c+k), k = 1e-6 mol/m³, sigmoide sigma:

```text
s_S = ([ADP]/KD)([Pi]/KP) sat(H_m,k) sat(H_IMS,k)
p = ([ATP]/KT) a_w
L_S = L_R + ln(H_m/KH) + n ln(H_IMS/H_m)
      - ln sat(H_m,k) - ln sat(H_IMS,k)
J+ = V sigma(L_S) s_S/(1+s_S+p)
J- = V sigma(-L_S) p/(1+s_S+p)
```

Así se mantiene ln(J+/J-) = A/RT. Cambiar sólo s sin corregir L cambiaría
la termodinámica: esa modificación se excluye. S cambia dependencia protónica
y pesos cinéticos, con |J| <= V y J*A >= 0. No conserva punto por punto el
prefactor legacy: G es el contraste que sí lo conserva.

```text
P = V sat([ADP],0.1) sat([Pi],0.1) sat(H_m,k) sat(H_IMS,k)
J_G = P max(0,1-exp(-A/RT))
J_F = P max(0,1-exp(-(n F pmf-50000)/RT))
```

G no hidroliza ATP y no representa una sintasa reversible. F puede sintetizar
contra A real; Python audita esa violación sin exigirle disipación positiva.
Los valores 0,1 están en mol/m³. V = 5e-15 mol/s, KD = KP = KT = 0,1 mol/m³;
KH = H_ref; T = 279,45 K. No son nuevas mediciones ni ajustes a resultados.

Los contrastes primarios son E = ATP_F - ATP_G y K = ATP_S - ATP_R,
en reposo a tiempo absoluto 10 s y con el paso fino. Las hipótesis son E>0
y K>0. Se informa cada una, con su resolución numérica y estado registrado.
No son una descomposición aditiva del déficit F-R: existen realimentaciones
metabólicas, eléctricas y de transporte distintas en cada trayectoria.

## Arranque, integración y balances

Todos los brazos utilizan R entre 0 y 50 ms y cambian únicamente el selector
en ese instante. Se conservan concentraciones, tiempo, referencias, cargas y
extensiones firmadas, incluida la hidrólisis anterior. F es una intervención
después de ese arranque; no es el control fixed histórico desde t=0.

La razón es numérica y fue identificada antes del registro: G frío tiene
ATP matricial de equilibrio aproximadamente 7,96e-27 mol y relajación de
unos 4,9 ps. RK4 con pasos de microsegundos no resuelve ese transitorio.
No se introdujo ATP inicial, recorte de flujos ni restauración de reservas.
El smoke de 100 ms comprobó la factibilidad de los 16 brazos antes del registro.

Para G se comprueba en cada etapa RK4 dt*Lambda <= 0,05, una cota local
de relajación a lo largo de la extensión aislada de sintasa, incluyendo
tampones y capacitancia. No modifica las tasas; rechaza atómicamente un
paso no resuelto. No acota todo el Jacobiano acoplado: se exige también
convergencia global por refinamiento. Un fallo tardío conserva su prefijo
y no se interpreta como resultado completo. La capacidad nula da cota cero.

No hay nuevos estados integrados ni cambios de estequiometría. Los balances
anteriores de CHNOP, adenilatos, Pi, tres reservas de protones, K, carga y
capacitores se verifican para cada ley. `reversible_synthase = None` mantiene
el modo histórico; `MassAction` devuelve el cálculo de v0.20 directamente.

## Reproducción y lectura de la evidencia

```sh
cargo run --release --example substrate_supply -- output/factorization --factorization
python reference/validate_factorization.py output/factorization
python -m unittest discover -s reference -p 'test_*.py'
cargo test --all-targets
```

Son 16 trayectorias: cuatro leyes, reposo/tren, pasos 2,5 y 1,25 us,
10 s absolutos, muestras cada 1 ms. Cinco pulsos de 1 ms y 0,2 A/m²
empiezan a 100 ms y se separan 50 ms. La intervención dura 9,95 s.
La energía redox de respiración permanece en 220/140 kJ/mol NAD/FAD.

`factorization.csv` registra selector, cambio, semisaturación y límite de
resolución. `experiments.csv` describe el selector después del cambio; antes
se usa R. `analysis.json` contiene ambos contrastes incluso cuando no son
verificables, completitud de las 16 trayectorias, convergencia, prefijos
rechazados, ATP, recuperación Na/K, deriva de reposo/tren, pH, NAD/NADH y
auditoría termodinámica de F. El refinamiento se exige para todos los brazos.
Los controles sobre estados comunes recalculan las cuatro tasas en cada
estado R postcambio; esas tasas no sustituyen trayectorias alternativas.

La resolución de cada contraste es max(1e-24 mol, dos veces la suma de las
discrepancias ATP grueso/fino de sus dos brazos). La prueba global exige
discrepancia Vm <0,2 mV y máxima discrepancia normalizada de inventarios <0,001
en todas las muestras comunes. Completitud y convergencia son verificaciones
distintas. No hay p-valores, réplicas biológicas ni validación fisiológica.

## Fuentes y límites científicos

La separación de factores cinéticos y termodinámicos se apoya en
[Liebermeister, Uhlendorf y Klipp 2010](https://doi.org/10.1093/bioinformatics/btq141).
[Beard 2005](https://doi.org/10.1371/journal.pcbi.0010036) es un antecedente de
modelado de fosforilación oxidativa con termodinámica explícita. Las leyes S
y G son controles propios derivados arriba; no se atribuyen a esos artículos
ni importan sus parámetros. Las fuentes de n y la química ATP están en
[SYNTHASE.md](SYNTHASE.md).

La respiración conserva una puerta redox de carga fija y no cierra todavía
la termodinámica global. Persisten la reducción H/K de la membrana externa,
K_IMS finito, pH sin validación biológica, escalas cinéticas no identificadas,
mezcla de temperaturas/especies, falta de Mg explícito y volumen extracelular
igual al intracelular. Ningún control demuestra homeostasis sostenida,
una neurona fisiológicamente validada o capacidades cognitivas.

## Resultado registrado de 10 s

Evidencia de código `ef6fdf5`, [CI 46700996918](https://github.com/kevxngg/ultron/actions/runs/46700996918).
Las 16 trayectorias completaron sus pasos y 10001 muestras; los ocho pares
reposo/tren tienen cinco spikes en el tren y cero en reposo. No hubo pasos
rechazados. Ambos contrastes registrados son **supported**, dentro del fixture
condicional y esta ventana. Son diferencias deterministas, no intervalos de
incertidumbre biológica.

| Contraste | Paso fino (mol) | Paso grueso (mol) | Resolución (mol) | Estado |
|---|---:|---:|---:|---|
| E | 1.026290092857e-17 | 1.026290092854e-17 | 1.0e-24 | supported |
| K | 3.284223217620e-16 | 3.284223217621e-16 | 1.0e-24 | supported |

En concentraciones citosólicas: E = 0,010262901 mM y K = 0,328422322 mM.
Estas magnitudes no se suman ni se dividen por F-R para asignar porcentajes
causales de su déficit.

Resultados del paso fino a 10 s; f10 mide reducción de la desviación tren-reposo
entre 0,35 y 10 s, no retorno absoluto a las concentraciones iniciales.
Retención ATP = ATP final / máximo observado de esa misma trayectoria.

| Brazo | ATP reposo (mM) | ATP tren (mM) | Retención reposo | f10 Na_i | f10 K_o | nad_drive reposo |
|---|---:|---:|---:|---:|---:|---:|
| fixed_after_warmup | 2.007253 | 2.006306 | 99.727% | 8.0542% | 17.0048% | 0.683365 |
| mass_action | 1.665938 | 1.640819 | 88.208% | 8.2218% | 17.1661% | 0.038239 |
| proton_saturated | 1.994361 | 1.990550 | 99.370% | 8.0542% | 17.0048% | 0.045628 |
| real_gate | 1.996990 | 1.993420 | 99.423% | 8.0525% | 17.0032% | 0.047119 |

S aumenta ATP respecto a R conservando su afinidad y balance detallado.
G cambia sólo la puerta del prefactor legacy y deja un ATP final ligeramente
menor que F. Ningún resultado identifica parámetros medidos. Los f10 iónicos
son parecidos; R incluso tiene fracciones algo mayores con ATP menor. No se
sostiene que los nuevos controles hayan mejorado la recuperación iónica.

| Brazo | A reposo (kJ/mol) | pH IMS | pH matriz | psi (mV) | NAD_c (mM) | Deriva Na_i reposo (mM) | Deriva K_o reposo (mM) |
|---|---:|---:|---:|---:|---:|---:|---:|
| fixed_after_warmup | -1.262458 | 8.123117 | 7.091097 | 282.468942 | 0.249431 | -0.632485 | -0.551636 |
| mass_action | 12.838195 | 7.677439 | 7.028700 | 263.891867 | 0.002102 | -0.582024 | -0.507118 |
| proton_saturated | 2.102776 | 8.029627 | 7.081005 | 280.501488 | 0.031135 | -0.630933 | -0.550260 |
| real_gate | 1.735196 | 8.041618 | 7.086279 | 280.870205 | 0.039874 | -0.631284 | -0.550563 |

F sintetiza contra la afinidad real en 9403/9950 muestras postcambio con
flujo y afinidad definida de reposo (94,5025 %), y 9402/9950 de tren
(94,4925 %). El peor A de síntesis es -4,4442/-4,4477 kJ/mol. Es un control
inconsistente intencional, nunca una alternativa fisiológica recomendada.

La máxima discrepancia entre pasos es 3,10375e-11 V y 9,83429e-9 de
inventarios normalizados. La cota máxima **muestreada** Lambda de G es
4774,2573 s^-1 (dt grueso * Lambda = 0,011936 < 0,05); todas las etapas
se protegieron, pero ese máximo no es un máximo registrado de todas ellas.
El balance detallado se comprobó en 80392 filas R/S; 79624 filas G/F quedan
fuera de esa comprobación. Los balances de materia, protones, carga, ATP,
suministro, bomba y ambos capacitores pasan con el validador independiente.

### Diagnóstico sobre estados comunes y límites de interpretación

Sobre todas las 9951 muestras de R reposo entre 50 ms y 10 s, las tasas medias
contrafactuales F/R/S/G son 1,77453e-15 / 2,35813e-16 / 3,09177e-15 /
1,83831e-15 mol/s. F y G difieren en el 100 % de las muestras con afinidad
definida. **G tiene mayor tasa media que F sobre esos estados R, aunque
ATP_F > ATP_G en sus trayectorias reales.** Las realimentaciones cambian el
estado, por lo que el contraste final no admite una explicación como diferencia
directa de producción instantánea. Las integrales y resultados tren/refinamientos
están en analysis.json; no son ATP producido en trayectorias alternativas.

El nad_drive sigue muy próximo a su corte en R/S/G. La respiración fija es
una limitación heredada que este experimento conserva, no una causalidad nueva
identificada aquí. NAD_c sigue bajo, especialmente en R. Los tres pH y psi
siguen sin validación fisiológica. Hay deriva iónica de reposo en todos los
brazos y déficit ATP tren-reposo residual (R: 0,025120 mM; S: 0,003811 mM;
G: 0,003570 mM; F: 0,000947 mM a 10 s). No se acredita estado estacionario
ni recuperación metabólica completa.

Las tau informadas son resúmenes efectivos de dos puntos, no ajustes de
exponenciales ni tiempos de recuperación observados. Para Na_i son
112,48-114,95 s y para K_o 51,24-51,78 s: exceden ampliamente esta ventana.
Se requiere un estudio más largo registrado antes de afirmar sostenibilidad.

El siguiente estudio prioritario es sensibilidad registrada a la puerta redox
210/230 kJ/mol y después respiración reversible con potencial real NADH/NAD/Q.
La reoxidación de NAD citosólico y el transporte externo multiespecie/Donnan
con tampón IMS necesitan estudios separados. No se modificaron aquí por
los resultados de ATP.
