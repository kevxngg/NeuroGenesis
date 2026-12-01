# Diseño: ATP sintasa reversible con potencial de fosforilación matricial (v0.20)

## Reacción y convención de protonación

Misma convención de especies representativas que la bomba Na/K reversible
(v0.17), para que bomba y sintasa compartan una única química del ATP:

```text
Hidrólisis química (matriz):   ATP4- + H2O -> ADP3- + HPO4(2-) + H+
Síntesis con translocación:    ADP3- + HPO4(2-) + H+_m + n H+_IMS
                               -> ATP4- + H2O + n H+_m
```

Carga química: -3 -2 +1 = -4 (balanceada). La translocación mueve n cargas
positivas IMS -> matriz por el capacitor interno. Cambio neto de H: matriz
+(n-1), IMS -n. Es exactamente el ledger existente (`raw_h ... - s` y
`- protons_per_atp * s` en la transferencia), ahora con s firmado.

n = `protons_per_atp`: 8/3 en modo transporte (anillo c8 bovino, Watt et al.
2010). PiC (Pi + 2 equivalentes H) y ANT (una carga) siguen siendo procesos
separados con sus propias afinidades: n NO incluye su coste. En el modo
mitocondrial sin transporte explícito (n=4 «motor + transporte») el modo
reversible se rechaza para no mezclar ese coste efectivo con química real.

## Termodinámica

Estado estándar c0 = 1000 mol/m³ (1 M); actividad del agua aw = [H2O]/55000
mol/m³; H_ref = 1e-4 mol/m³ (pH 7). Concentraciones en la matriz:

```text
Q_h   = ([ADP]/c0)([Pi]/c0)([H+]_m/H_ref) / (([ATP]/c0) aw)
ΔG_h  = G0_ref + RT ln Q_h                      (hidrólisis, J/mol)
pmf   = psi + (RT/F) ln([H+]_IMS/[H+]_m)          (psi = V_IMS - V_m)
ΔG_s  = -ΔG_h - n F pmf                           (síntesis total)
A     = -ΔG_s = ΔG_h + n F pmf                    (afinidad de síntesis)
```

A > 0: síntesis favorecida; A < 0: hidrólisis acoplada a bombeo de H+ hacia el
IMS. El H químico de la matriz aparece una vez en Q_h; los n H translocados
aparecen sólo en pmf. El modo de carga fija equivale a sustituir ΔG_h por
-L con L = 50 kJ/mol: A_legacy = n F pmf - L, sólo directa.

G0_ref = -30,5 kJ/mol es la misma hipótesis condicional usada por la bomba
(v0.17): valor transformado a pH 7 de la literatura (Rosing y Slater 1972;
convención de Alberty y Goldberg 1992 a 298,15 K, pMg 3, I = 0,25 M), aplicado
a 279,45 K sin corrección entálpica, sin especiación de Mg ni coeficientes de
actividad. La pendiente explícita de un H es la de la especie representativa,
no la suma de especies protonadas. Sensibilidades registradas: -27,9 y -33,5
kJ/mol, las mismas que en v0.17. No se ajustan por resultado.

## Cinética (ley reducida, no el mecanismo rotatorio)

```text
s = (ADP/K_D)(Pi/K_P)(H_m/K_H)(H_IMS/H_m)^n        (acción de masas de síntesis)
p = (ATP/K_T) a_w                                  (acción de masas de hidrólisis)
L = A/RT - ln s + ln p
  = G0/RT - ln c0 + ln K_D + ln K_P - ln K_T + ln(K_H/H_ref) + n F psi/RT
J+ = V sigma(L) s/(1+s+p)     J- = V sigma(-L) p/(1+s+p)     sigma(x)=1/(1+e^-x)
```

L no depende de ninguna concentración (se cancelan en la derivación), y es el
mismo patrón acotado por voltaje que usa ANT en este repositorio. Propiedades:
J+/J- = exp(A/RT) (balance detallado local); J = 0 en A = 0; J·A >= 0;
|J| <= V; ATP = 0 permite sólo síntesis; ADP, Pi o H_IMS = 0 permiten sólo
hidrólisis; H_m = 0 con n > 1 satura la síntesis. K_D = K_P = K_T = 0,1
mol/m³ y K_H = H_ref = 1e-4 mol/m³ son escalas condicionales no identificadas;
V = `synthase_max_mol_s`. Con estos valores el cambio de dirección a pH igual
ocurre hacia psi ≈ 0,20 V; a psi = 0 la síntesis queda suprimida (sigma ≈ e^-22).

### Revisión de la primera ley (detectada por TDD en CI)

La primera versión usaba J = V (u - v)/(Df + v) con toda la termodinámica en v.
Equivale a una afinidad efectiva por ATP del orden de 1e-11 mM a psi bajo: con
ATP matricial inicial cero el equilibrio se alcanza con ~1e-29 mol y la tasa de
relajación (~1e15 s^-1) desborda el RK4 explícito (ATP matricial negativo en la
primera etapa). Era termodinámicamente correcta pero cinéticamente patológica.
La ley acotada conserva la misma afinidad y da tasas de relajación del orden de
V/(K_T V_m) ≈ 250 s^-1. No se añadieron recortes ni reinicios.

Precedente de una sintasa reversible termodinámicamente consistente con psi en
un modelo de fosforilación oxidativa: Beard 2005. No se importan sus parámetros.

## Integración y compatibilidad

- `Mitochondria.reversible_synthase: Option<ReversibleSynthase>`, None por
  defecto: todos los experimentos históricos usan la carga fija sin cambios.
- Sólo en modo reversible se admite extensión de sintasa negativa en
  `coupled::pools_at`, `matrix_at_reactions` y `measure_transfers`.
- `Mitochondria::measure` (sin transporte) rechaza el modo reversible.
- Respiración, fuga, PiC, ANT, AGC y bomba no cambian. La respiración sigue
  con puerta directa y energía redox fija: NO hay cierre termodinámico global.
- Metadatos exportan modo, G0, H_ref y escalas; Python recalcula todo.

## Fuera del cierre (explícito)

Respiración (energías redox fijas, sólo directa), lanzaderas con parámetros de
ensayo heterogéneos, transporte externo H/K con K_IMS finito sin retorno,
glucólisis/TCA agregadas, adenilato quinasa, fronteras O2/glucosa sin
exportación de productos, ausencia de Mg/actividades y temperaturas mezcladas.
