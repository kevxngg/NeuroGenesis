# Calibración parcial de las lanzaderas (v0.12.0)

El perfil opcional `EnzymeCalibration::human_liver().apply(model)` sustituye
la cinética sintética de MDH1 y GPD1 por restricciones de ensayos humanos de
hígado. MDH2 utiliza la forma inversa de MDH1 como **proxy explícito**;
no está calibrada experimentalmente. GOT1/2, GPD2, OGC y AGC siguen sintéticos.
Los modos anteriores siguen disponibles con `calibration: None`.

## Evidencia y unidades

Los datos numéricos, condiciones y procedencia están en
[`data/enzyme_calibration.json`](../data/enzyme_calibration.json).
Las concentraciones internas son mol/m³: 1 mM = 1 mol/m³ y 1 µM = 0,001 mol/m³.

- [Crow, Braggins y Hardman (1983), DOI 10.1016/0003-9861(83)90073-5](https://eurekamag.com/research/005/593/005593039.pdf):
  MDH1 humana, 37 °C, pH 7,4, fosfato 0,1 M. Tabla III: medias Ka=16,8,
  Kb=51, Kp=770, Kq=42, Kia=3,6, Kib=68, Kip=10700 y Kiq=500 µM.
  Capacidades tisulares directa/inversa 102/11,2 µmol/min/g de hígado húmedo.
  Su cociente determina la asimetría; **no** permite deducir kcat intrínseco
  ni abundancia enzimática neuronal. Ambas capacidades MDH del circuito conservan
  sus escalas sintéticas. La tabla IV contiene predicciones del modelo de los
  autores, no un conjunto experimental independiente.
- [Mydy et al. (2019), tabla 3, DOI 10.1021/acs.biochem.8b01103](https://pmc.ncbi.nlm.nih.gov/articles/PMC6450551/):
  GPD1 humana a 25 °C, pH 7,5, I=0,12 M; valores WT citados del estudio previo:
  kcat aparente 240 ± 10 s⁻¹ y Km de DHAP carbonilo 52 ± 3 µM con NADH 0,2 mM.
  El carbonilo reactivo es 55 % del DHAP total. La abundancia activa es por
  subunidad. El modelo no integra por separado la hidratación del DHAP.
- [Cristobal, Hegazy y Richard (2024), DOI 10.1021/acs.biochem.3c00702](https://pmc.ncbi.nlm.nih.gov/articles/PMC11025551/):
  GPD1 inversa, kcat aparente 16,9 ± 0,4 s⁻¹ y Km G3P 0,190 ± 0,010 mM
  con NAD 2 mM. El barrido de NAD a G3P 0,8 mM informa 15 s⁻¹ y Km 0,21 mM.
  Las constantes de disociación binarias NADH 0,0067 mM y NAD 0,190 mM
  no son constantes de Michaelis intercambiables. Por inhibición a G3P alto,
  el experimento inverso implementado se limita a 0,8 mM.

## Ley ordenada reversible y parámetros inferidos

A=NADH, B=OAA (MDH) o DHAP carbonilo (GPD1), P=malato o G3P, Q=NAD.
Se implementa la ley ordenada Bi Bi `ordbbr` de la
[especificación SBML Level 1 v2](https://www.cds.caltech.edu/~mhucka/publications/Hucka:Level1StructuresAndFacilitiesForBasic:2003.pdf):

```text
r = capacidad inversa / capacidad directa
Keq = Kiq Kp / (r Kia Kb)
D = AB(1+P/Kip) + Kb(A+Kia) + Ka B
  + Kia Kb/(Kiq Kp) {Kq P(1+A/Kia)
                     + Q[Kp(1+Ka B/(Kia Kb)) + P(1+B/Kib)]}
v / Vf = (AB - PQ/Keq) / D
```

Rust evalúa los productos con logaritmos y log-sum-exp para incluir ceros sin
desbordamiento. Python reconstruye independientemente la ecuación dimensional.
La extensión de pH `Aefectiva=A*H/Hreferencia` es una hipótesis fuera del ensayo.

Para GPD1, Ka=Kia=0,0067 y Kq=0,210, Kiq=0,190 mol/m³.
La igualdad Ka=Kia es una hipótesis de cierre; Kib=Kip=0,1 siguen sin medir.
Para recuperar los valores aparentes a cofactor finito se calculan:

```text
kf = 240 (0,2+Ka)/0,2 = 248,04 s⁻¹
kr = 16,9 (2+Kq)/2 = 18,6745 s⁻¹
Kb = 0,052 mol/m³ de carbonilo
Kp = 0,190 (2+Kq)/(2+Kiq) mol/m³
r = kr/kf
```

Son parámetros inferidos bajo esa ley y cierre, no nuevas mediciones.
La constante de equilibrio se obtiene por Haldane; cualquier comparación con
un equilibrio de DHAP libre debe convertir primero la base carbonilo/total.
MDH2 usa `-E2*kcat2*fracción_MDH1(matriz)/r_MDH1`, para invertir la reacción y
mantener su propia capacidad sintética. Esto conserva el equilibrio recíproco,
pero transferir afinidades entre isoenzimas no valida MDH2.
Los campos genéricos de equilibrio dejan de intervenir en estas tres reacciones
cuando se activa el perfil; cantidad activa y turnover siguen escalando capacidad.

## Reproducción y alcance de las pruebas

```sh
cargo test --test enzyme_calibration
cargo run --example enzyme_assays -- output/enzyme_assays
python reference/calibrate_enzymes.py output/enzyme_assays
cargo run --example calibrated_shuttles -- output/calibrated_shuttles
python reference/validate_shuttle_enzymes.py output/calibrated_shuttles --calibration
```

El primer experimento reproduce 15 predicciones publicadas de MDH1 (error máximo
0,009025 µmol/min/g, tolerancia 0,012 por redondeo de tablas). Ajustar curvas
**generadas por Rust** recupera las restricciones aparentes de GPD1 directa e
inversa, y el segundo barrido de NAD concuerda dentro del 3 %. Esto comprueba
la implementación y restricciones publicadas; no es ajuste a observaciones
crudas ni validación experimental independiente. El informe JSON indica esa distinción.

Nueve controles de 200 ms, dt=10 µs, con estímulo 5–6 ms, comparan MAS/GPS
sintéticas y perfil parcial, media capacidad MDH1, bloqueo MDH2, variación
GPD1 230/240/250 s⁻¹ y bloqueo ANT en GPS. La variación publicada ±10 no es un
intervalo de confianza; media capacidad MDH1 es una hipótesis de sensibilidad.
Se comprueban convergencia a medio paso, rollback, ausencia de identificación
separada de E y kcat, reacciones, balances atómicos y reductores, NAD local,
Q, ATP/ADP/Pi, tres reservas de protones, dos capacitores y potenciales Nernst.

## Resultado que limita la interpretación

En el control MAS con este perfil, la respiración es positiva pero el gradiente
no alcanza el umbral de síntesis: ATP oxidativo acumulado cero durante 200 ms.
El ATP citosólico se agota y cae la corriente de bomba; el voltaje final ronda
−64,896 mV, frente a −70,272 mV del control sintético. No se reajustan constantes
para forzar un resultado favorable. La hipótesis MDH2 y demás etapas sin calibrar
impiden interpretar esto como fallo fisiológico de MAS humana.

GPS con el perfil sí alimenta Q, respiración, sintasa, ANT, ATP citosólico y
bomba: ATP sintetizado ≈3,539e−16 mol y ATP citosólico final ≈2,815e−16 mol.
Bloquear GPD1 corta esa cadena; bloquear ANT retiene ATP matricial.

La membrana HH sigue a 6,3 °C (279,45 K), frente a ensayos de 25/37 °C.
No hay corrección térmica medida ni calibración neuronal conjunta. Son
extrapolaciones controladas que permiten detectar incompatibilidades.
Faltan datos MDH2/GOT/GPD2/transportadores, abundancias celulares, inhibición,
regulación, coherencia termodinámica global y series experimentales neuronales
para estimación conjunta con incertidumbre e identificación de parámetros.

## Ampliación opcional de MDH2 v0.13.0

El proxy MDH1 del perfil v0.12 sigue como control. Una nueva opción incorpora
parámetros de MDH mitocondrial porcina y pH; once intervenciones separan el flujo
de MAS del coste de cargar la membrana mitocondrial. Ver
[MDH2_CALIBRATION.md](MDH2_CALIBRATION.md), incluidas discrepancias de equilibrio
y límites de la extrapolación a la neurona.

## Perfiles parciales de GOT1/GOT2 v0.14.0

La opción `with_human_got` incorpora restricciones de ensayos humanos y un cierre
reversible explícito; GOT2 inversa sigue parcialmente inferida. El perfil conjunto
no sostiene ATP en el control de referencia de 200 ms. Fuentes, no identificación,
discrepancias entre ensayos y doce controles están en
[GOT_CALIBRATION.md](GOT_CALIBRATION.md).
