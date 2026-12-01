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
u  = (ADP/K_D)(Pi/K_P)(H_m/K_H)(H_IMS/K_H)^n       (sustratos de síntesis)
ln v = ln u - A/RT                                 (calculado por su propia
       = ln ATP + ln aw + n ln H_m - nFpsi/RT - G0/RT + constantes)
Df = (1+ADP/K_D)(1+Pi/K_P)(1+H_m/K_H)(1+H_IMS/K_H)^n
J+ = V u/(Df+v)     J- = V v/(Df+v)     J = J+ - J-
```

K_D = K_P = 0,1 mol/m³ y K_H = 1e-6 mol/m³ son las semisaturaciones del modo
legacy; V = `synthase_max_mol_s`. Propiedades: J+/J- = exp(A/RT) (balance
detallado local); J = 0 en A = 0; J·A >= 0; |J| <= V; ATP = 0 permite sólo
síntesis; ADP = 0 o Pi = 0 permiten sólo hidrólisis; H_IMS -> 0 deja hidrólisis.
ln v se calcula con su expresión propia (sin ADP, Pi ni H_IMS) para evitar
∞ - ∞ cuando un sustrato es cero. Cerca del equilibrio se usa expm1.
En el límite muy favorable a síntesis se recupera una ley de saturación
similar a la legacy, con (H_IMS)^n en lugar de H_IMS^1: no se afirma igualdad.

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
