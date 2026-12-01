# Auditoría de v0.21.0 y desarrollo de v0.22.0

Base: `8d119d9305aac3e6f93771bd325691971744661f` (main = commit resuelto del
tag anotado v0.21.0; objeto tag distinto del commit). Sin PRs abiertos ni
cambios locales ajenos. Se leyeron AUDIT_V021, SYNTHASE_FACTORIZATION, notas
y registro v0.21 (`5bca9b4`), su diseño, los activos de la Release (informe,
resultados, procedencia, SHA256SUMS y ZIP de CSV) y el código.

## Auditoría de v0.21 desde datos y código

Los activos de la Release verifican contra `Ultron_v0.21_SHA256SUMS.txt`.
Recalculado de forma independiente desde los CSV publicados:

| Cantidad | v0.21 informa | Recalculado |
|---|---:|---:|
| ATP reposo 10 s R / S / G / F (mM) | 1,665938 / 1,994361 / 1,996990 / 2,007253 | idéntico |
| E = F - G | +1,026290093e-17 mol | +1,026290093e-17 mol |
| K = S - R | +3,284223218e-16 mol | +3,284223218e-16 mol |
| F contra su afinidad real (reposo tras el cambio) | 94,5025 %, peor -4,4442 kJ/mol | 9403/9950 = 94,5025 %, peor -4,4442 |

No se encontraron errores numéricos. Hallazgos:

| # | Tipo | Hallazgo |
|---|---|---|
| C1 | Cuantificación | La no aditividad declarada vale F - R = 0,341315 mM frente a E + K = 0,338685 mM: interacción de 0,00263 mM (0,8 % del déficit). |
| C2 | Procedencia | La puerta fija de 220 kJ/mol coincide con ΔG°' estándar NADH -> O2 = -2F(0,818 + 0,320) = -219,6 kJ/mol (Thauer 1977): ignora NADH/NAD+, O2 y pH reales. |
| C3 | Contexto termodinámico | La tabla III de IUPAC-IUBMB (298,15 K, pH 7, pMg 3, I = 0,25 M) da ΔrG'° de hidrólisis de ATP = -1231,48 - 1059,55 + 2102,88 + 155,66 = -32,49 kJ/mol; el modelo usa -30,5 condicional, dentro de la sensibilidad registrada -27,9 a -33,5. |
| C4 | Alcance | Los contrastes v0.21 eran condicionales a la puerta fija; el estudio A de v0.22 muestra que el ATP casi no depende de ella (0,31 % entre 210 y 230 kJ/mol), lo que refuerza que E y K no son artefactos de la puerta. |
| C5 | Menor | El mensaje de uso del ejecutor no listaba `--factorization`; corregido con los modos nuevos. |
| C6 | Documentación | El README acumulaba un párrafo por versión y no mostraba en qué etapa está el proyecto; rediseñado. |

Limitaciones de v0.21 confirmadas sin cambio: S no identifica una cinética
experimental; G>F en tasas sobre estados comunes coexiste con ATP_F>ATP_G;
recuperación emparejada no es retorno al inicio; tau de dos puntos; sin
estado estacionario; puerta redox fija, NAD citosólico bajo, pH/psi no
validados y K_IMS finito.

## Estudio A: sensibilidad a la puerta redox fija

Registro congelado `e8706ba` antes de los endpoints. ATP de reposo a 10 s
1,662693 / 1,665938 / 1,667864 mM con 210 / 220 / 230 kJ/mol: monótono, pero
la amplitud (0,31 %) queda bajo el umbral registrado de 1 %. La predicción
registrada (gate_dependent) queda **refutada**: el ATP es insensible a la
puerta. Los tres brazos están limitados por su puerta. Detalle en
[RESPIRATION.md](RESPIRATION.md).

## Estudio B y mecanismo nuevo

Registro congelado `50d60e2` antes de los endpoints. Nuevo módulo
`respiration_thermodynamics` con afinidad real de NADH -> O2 y del quinol GPS
(potenciales de Thauer et al. 1977, Henry de Sander 2023). B1 supported
(baja severidad); B2 supported con este conjunto de parámetros; B3 no
evaluable (sin flujo GPS en el fixture); T sin violaciones; control idéntico a
v0.20; convergencia aprobada.

## Habilidades usadas

framing-research-questions, surveying-prior-work, designing-the-analysis,
preregistering-analysis, test-driven-development, requesting-code-review y
receiving-code-review, requesting-red-team-review y receiving-critical-review,
verification-before-completion.

## Revisión de código independiente (aplicada antes de leer B)

| # | Hallazgo | Corrección |
|---|---|---|
| R1 | La auditoría T del quinol repetía la fórmula de la puerta (tautológica) | T audita también los flujos exportados vn y Qox_rate contra la afinidad recalculada |
| R2 | Un control no ejecutado (None) podía dar supported | None deja el estado en unverified en los dos estudios |
| R3 | Con transporte y sin lanzaderas el modo real leía el NAD celular como matricial | Se rechaza con error; prueba nueva que primero falló |
| R4 | Faltaba exigir filas con balance detallado en el validador B | `checked > 0` obligatorio |
| R5 | ln(NAD/NADH) podía perder la razón por subdesbordamiento | ln[NAD] - ln[NADH] |

Como R5 puede cambiar los últimos bits, la corrida de B que estaba en curso
se detuvo y se repitió entera con el código final; los CSV publicados son
los de esa repetición.

## Red-team de resultados

Un revisor independiente recalculó todo desde los CSV con scripts propios.
Los números se reproducen; las correcciones aceptadas (verificadas por mí
contra los datos) cambian la interpretación, no las reglas:

| # | Hallazgo | Verificación | Cambio |
|---|---|---|---|
| X1 | La explicación de A por cinética de protones de la sintasa no está probada | vn +0,29 % (igual que ATP); tasa de sintasa plana con afinidad 10,2 -> 15,5 kJ/mol | El ATP sigue al aporte de NADH; queda como hipótesis |
| X2 | ATP a 10 s no estacionario | pico ≈ 1,886–1,890 mM a 1,66 s; -0,0255 mM/s a 10 s | «ATP a t = 10 s», advertencia explícita |
| X3 | El brazo de 230 kJ/mol viola los potenciales reales | pmf 238,3 mV frente a techo real ≈ 229 mV | Declarado |
| X4 | La distancia al techo en P2/B2 se deduce de nad_drive | 0,094 mV = RT/(10F)·(-ln(1-0,038)) | Sólo se cuenta nad_drive |
| X5 | B1 casi no podía fallar | A predice ≈ 1,2e-4; fallar exigiría ≈ 80 kJ/mol | «Baja severidad» |
| X6 | El signo de B2 depende de parámetros | margen 1 kJ/mol frente a 1–3 kJ/mol de incertidumbre | «Con los potenciales de Thauer a 25 °C» |
| X7 | B3 vacío | CSV idénticos, gps_max = 0 | «No evaluable» |
| X8 | T comprueba coherencia, no física | misma ecuación en Rust y Python | Redactado así |
| X9 | El brazo sin O2 no prueba la puerta | nad_drive 1, afinidad +136 kJ/mol | «Límite cinético del O2» |

Sin errores en la afinidad de Rust (signos, orden ½ del O2, un H+ químico,
agua, 10F·pmf). La puerta real actúa: 9989 de 10001 muestras de reposo difieren
del control.

## Desviaciones declaradas

1. Estudio A: el validador comparaba el fixture v0.18 incluyendo
   `nad_energy`, que los brazos cambian por diseño. Se compara con
   `nad_energy` = 220000. Corrección de verificación, no de regla.
2. Estudio B: la comprobación de estado inicial común incluía la columna
   derivada `nad_drive`. A t = 0 NADH_m = 0, la puerta real es 0 y la fija 1,
   con flujo nulo en ambas. Se excluye sólo esa columna; todo el estado se
   sigue comparando exactamente. Encontrado al validar, sin cambiar reglas.
3. Control de plataforma: en Linux se usan los hashes de v0.20; en Windows,
   la salida local de v0.20 (libm distinta). Ambos se informan.
4. Durante la corrida inicial de B (luego descartada) se vio en el registro
   el ATP final de real_nadh antes de terminar el validador. Las reglas ya
   estaban congeladas y no se tocaron.
5. B3 y la parte del quinol de T no se pudieron ejercer: el fixture no tiene
   flujo GPS. Se informa como no informativo; no se cambia la regla ni el
   fixture después de verlo.

## Verificación local

Windows 11, App Control desactivado por el propietario (no eludido por el
agente): 258 pruebas Rust (`cargo test --release --all-targets`) y 72 Python
aprobadas; `cargo fmt --check` y `clippy -D warnings` limpios. Validadores A y
B aprobados con control idéntico byte a byte a la salida local de v0.20
reversible. CI de Linux en el PR es la referencia.

## Prioridades para v0.23

Decisión de rumbo: la etapa de energía celular (filas 17–20) queda como base
validada. v0.23 debe pasar a la neurona y la sinapsis:

1. Canales de calcio y liberación de transmisor dependiente de calcio, con
   prerregistro y controles de bloqueo.
2. STDP conectada al motor de circuitos (retardos y eventos simultáneos).
3. Un microcircuito con una tarea medible y su control sin plasticidad.
4. Un modelo efectivo de ATP derivado del detallado para escalar circuitos,
   con su error frente al modelo completo documentado.

Pendientes que quedan abiertos en metabolismo (no prioritarios):
- Puerta real del quinol sin ejercer: hace falta un fixture con flujo GPS.
- ATP sin estado estacionario a 10 s; deriva de reposo.
- E°' de 25 °C sin corrección de temperatura ni actividades; FADH2 a 140 kJ/mol.
- Sin respiración inversa ni complejos I/III/IV separados.
- pH y psi sin validación fisiológica; sin cierre termodinámico global.

### Adenda tras la publicación: horizonte ampliado

La revisión de literatura posterior ([research/](research/)) cambia el punto 2
de las prioridades: en sinapsis CA3–CA1 a calcio extracelular fisiológico, los pares
pre/post aislados no producen plasticidad (Inglebert et al. 2020). La
plasticidad de v0.23 debe derivarse del calcio (Graupner-Brunel) en vez de
conectar la STDP de pares. Propósito, criterios sin techo y registro de
descubrimientos en [VISION.md](VISION.md) y [DISCOVERIES.md](DISCOVERIES.md).
