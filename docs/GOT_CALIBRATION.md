# GOT1/GOT2 y flujo de MAS (v0.14.0)

`EnzymeCalibration::human_liver().with_mitochondrial_mdh2().with_human_got()`
activa restricciones de ensayo de GOT1 y GOT2 humanas en citosol y matriz.
Los perfiles v0.12/v0.13 se conservan cuando no se usa la nueva opción.
Es una **calibración parcial condicionada por hipótesis explícitas**, no un ajuste
a observaciones crudas ni una validación neuronal. GOT2 en dirección MAS sigue
especialmente dependiente de parámetros sin medir.

## Datos, procedencia y condiciones

Los valores y su clasificación están en [got_calibration.json](../data/got_calibration.json).

- [Molecules 2022, 27, 1398, tabla 1 y métodos 4.3](https://www.mdpi.com/1420-3049/27/4/1398):
  GOT1 humana recombinante, pH 7,4, 37 °C, Hepes 50 mM y NaCl 50 mM.
  Con AKG 0,25 mM, Km aparente Asp 2,1 ± 0,5 mM y eficiencia
  63000 ± 12000 M⁻¹s⁻¹. Con OAA 0,2 mM, Km aparente Glu 8,5 ± 1,0 mM
  y eficiencia 27000 ± 4000 M⁻¹s⁻¹. Los productos de las medias dan capacidades
  aparentes 132,3 y 229,5 s⁻¹; no son mediciones adicionales de kcat intrínseco.
  No se inventan incertidumbres conjuntas sin covarianzas del ajuste.
- [Mellis et al., Redox Biology 2021, 38, 101800, figura 1B y métodos 2.8](https://pmc.ncbi.nlm.nih.gov/articles/PMC7711302/):
  GOT2 humana recombinante, pH 8,0, 37 °C, AKG 20 mM: Km aparente Asp
  0,41 ± 0,05 mM y capacidad aparente 46,46 ± 1,72 s⁻¹. La dirección medida
  produce OAA y Glu; MAS utiliza la dirección inversa dentro de matriz.
  La publicación discrepa entre concentración de enzima 0,015 µM en métodos
  y 1,5 µM en el pie de figura; métodos también indican PLP 20 mM. Se registra
  literalmente, sin corregir unidades o resolver la normalización en silencio.
  Las barras de datos son desviaciones estándar n=3; no se interpretan los ±
  de los parámetros como intervalos de confianza neuronal.
- [Kishore, Tewari y Goldberg 1998, NIST](https://www.nist.gov/publications/investigation-equilibrium-reaction-l-aspartateaq-2-oxoglutarate-aq-oxaloacetate-aq-l):
  cociente de equilibrio aparente OAA·Glu/(Asp·AKG) = 0,147, calculado bajo
  311,15 K, pH 7,0 e intensidad iónica 0,25 mol/kg. Se toma como restricción
  común aproximada; **no** fue medido en las condiciones de los ensayos GOT1/2.

Otra medida de GOT1 en Mellis (pH 8, AKG 20 mM) informa 55,92 ± 4,82 s⁻¹
con Km Asp 1,77 ± 0,30 mM. El perfil de pH 7,4, extrapolado sin corrección de pH,
predice allí 184,299 s⁻¹ y Km 2,925 mM: diferencia de capacidad **3,296 veces**.
Se informa como discrepancia entre preparaciones/condiciones; no se combinan
los estudios como un mismo ajuste ni se afirma concordancia independiente.

## Modelo reversible y parámetros no identificados

A=Asp, B=AKG, P=OAA, Q=Glu; todas las concentraciones en mol/m³ (=mM).
La reacción Asp + AKG ⇌ OAA + Glu transfiere N sin liberar amonio ni consumir
NADH/ATP directamente. El acoplamiento energético se produce mediante los
intermediarios, MDH2, NADH matricial, respiración y fuerza protón-motriz.

Se utiliza un cierre reducido reversible ping-pong:

```text
a=A/Ka; b=B/Kb; p=P/Kp; q=Q/Kq
v/E = (kf*a*b - kr*p*q) / (a+b+a*b+p+q+p*q)
Keq = kf*Kp*Kq / (kr*Ka*Kb)
```

La ausencia de un término constante distingue esta reducción ping-pong de
una ley secuencial simple. Es un límite sin complejos abortivos ni inhibición
cruzada de productos, relacionado con la ley `ppbr` de la
[especificación SBML Level 1 v2, tabla 7](https://www.cds.caltech.edu/~mhucka/publications/Hucka:Level1StructuresAndFacilitiesForBasic:2003.pdf).
El cierre simétrico de términos normalizados es una hipótesis, no la
identificación de todos los estados microscópicos de GOT humana.
No se integran PLP/PMP ligados como nuevos pools dinámicos.

A B fijo y sin productos:

```text
kcat_aparente = kf*B/(Kb+B)
KmA_aparente = Ka*B/(Kb+B)
```

Para GOT1 se supone Kb(AKG)=0,1 mM. Se recuperan las dos curvas aparentes con
Ka=2,94 mM, kf=185,22 s⁻¹, Kp(OAA)=0,0063 mM, Kq(Glu)=8,76775 mM
y kr=236,72925 s⁻¹. Kp se deduce condicionalmente del equilibrio y de ambas
eficiencias; no es una afinidad medida. Otros Kb darían cierres distintos.

Para GOT2 se supone Kb=0,1 mM, Kp=0,01 mM y Kq=10 mM. El ensayo directo
impone Ka=0,41205 mM y kf=46,6923 s⁻¹. La capacidad inversa se **infiere** por
Haldane y esas hipótesis; no es un kcat inverso experimental. Cambiar Kp a
0,001 o 0,1 mM y recalcular kr conserva exactamente el ensayo directo y Keq,
pero cambia el flujo inverso. Esto demuestra falta de identificación, no un
intervalo de confianza. El informe muestra las capacidades resultantes.

`apply` conserva las cantidades activas sintéticas, asigna kf como turnover de
GOT1 y kr como turnover de GOT2 en su dirección MAS. GOT2 usa el signo inverso
de la reacción de ensayo. Las constantes genéricas de equilibrio dejan de
intervenir en esas dos reacciones cuando sus perfiles están activos.
Rust evalúa tasas con log-sum-exp; Python reconstruye la ecuación dimensional
con 40 dígitos para comprobar cancelaciones cerca del equilibrio.

## Reproducción y controles

```sh
cargo test --test got
cargo run --example got_assays -- output/got_assays
cargo run --release --example got_diagnosis -- output/got_diagnosis
python reference/validate_got.py output/got_assays output/got_diagnosis
```

Sesenta predicciones de cinco curvas verifican la ecuación. Tres curvas
recuperan seis restricciones aparentes publicadas; la curva inversa GOT2 es
solo predicción condicionada, y la comparación alternativa GOT1 registra su
discrepancia. Ajustar estas curvas generadas no es ajustar datos de laboratorio.

Doce experimentos duran 200 ms, con estímulo 5–6 ms, paso 2,5 µs y muestras cada
100 µs. El control de alta capacidad con ANT bloqueada rechazaba un paso de
10 µs hacia 186 ms. Se reduce el paso; no se recortan concentraciones ni se
cambian reservas para ocultarlo. Una prueba hasta 200 ms compara 2,5 y 1,25 µs,
incluyendo el estímulo y el tramo tardío con ATP matricial acumulado.

| Perfil/intervención | PMF máximo, mV | ATP sintetizado, mol |
|---|---:|---:|
| GOT sintéticas, MDH2 específica v0.13 | 73,113 | 0 |
| Solo GOT1 del ensayo | 77,364 | 0 |
| Solo GOT2 del ensayo/cierre inverso | 194,505 | 3,451e−19 |
| GOT1 y GOT2 juntas | 99,787 | 0 |
| GOT2 Kp supuesto 0,001 mM | 99,487 | 0 |
| GOT2 Kp supuesto 0,1 mM | 99,817 | 0 |
| Cantidades de las seis etapas MAS ×10 | 195,916 | 4,327e−17 |
| Capacitancia interna ×0,1 | 194,427 | 3,299e−18 |

Los cuatro controles restantes bloquean GOT1, GOT2, oxígeno o ANT sobre MAS ×10.
Sin GOT1, la extensión MDH1 queda limitada por OAA citosólico inicial; sin GOT2,
OGC queda limitada por AKG matricial inicial. Puede existir flujo respiratorio
transitorio al consumir reservas, por lo que no se exige respiración cero al
bloquear una transaminasa. Sí es cero sin oxígeno en este experimento aislado.
ANT bloqueada permite acumular ATP matricial, pero no exportarlo a la bomba.

Con ambas GOT, GOT1 acumula 3,631e−17 mol frente a 1,197e−16 del control
sintético y disminuye el reciclaje de OAA citosólico. GOT2 retira más OAA
matricial y aumenta NADH respirado de 4,121e−19 a 5,685e−19 mol, pero PMF
sigue por debajo del umbral configurado de 194,330 mV. El pequeño ATP de
GOT2 sola depende de mantener GOT1 sintética; no valida el ciclo completo.

La sensibilidad conjunta ×10 inicia síntesis hacia 86,1 ms, exporta ATP por ANT,
sostiene más ciclos Na/K y lleva el voltaje final a −69,576 mV frente a −64,896 mV.
Bloquear GOT1 o GOT2 elimina la síntesis en ese control. Estas capacidades y la
capacitancia reducida son intervenciones sintéticas, no valores biológicos
validados ni cambios predeterminados para forzar ATP.

Se verifican átomos, N, carga, pares reductores, doce intermediarios, NAD/Q
locales, ATP/ADP/Pi, tres reservas de H, dos capacitores, tasas y potenciales Nernst.
Faltan afinidades inversas GOT2 medidas, abundancias, disponibilidad de PLP,
regulación e inhibición, conciliación entre ensayos y temperatura/pH comunes.
MDH2 sigue siendo porcina a 25 °C y HH de calamar a 6,3 °C. El perfil compuesto
no sustituye una calibración termodinámica y fisiológica neuronal conjunta.

## Ampliación GOT2 inversa y horizonte temporal v0.15.0

El resultado anterior se refiere al control de 200 ms. Una restricción humana
de Km inverso a OAA finito y controles hasta 1 s permiten distinguir arranque
y flujo: el perfil produce ATP después de esa ventana corta, hacia 383 ms.
Capacidad inversa y afinidad por OAA aún no quedan identificadas. Ver
[GOT2_REVERSE_CALIBRATION.md](GOT2_REVERSE_CALIBRATION.md).
