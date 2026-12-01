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
