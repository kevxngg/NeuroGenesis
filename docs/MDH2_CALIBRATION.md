# MDH2 y diagnóstico energético de MAS (v0.13.0)

La opción `EnzymeCalibration::human_liver().with_mitochondrial_mdh2()` sustituye
el proxy inverso MDH1 por cinética específica de MDH mitocondrial. Se conservan
el perfil v0.12 sin esta opción y los controles completamente sintéticos.
La función `human_liver` describe la procedencia de MDH1/GPD1; **la nueva MDH2
es porcina**, no humana. El perfil compuesto no es una neurona calibrada.

## Procedencia y ecuación

[Dasika, Vinnakota y Beard (2015), DOI 10.1016/j.bpj.2014.11.3467](https://pubmed.ncbi.nlm.nih.gov/25606688/)
analizan MDH mitocondrial de corazón porcino M2634 a 25 °C, I=0,17 M, pH
6,5–9,0. [Los datos numéricos](../data/mdh2_calibration.json) identifican las
medias e intervalos de la tabla 1 como **estimaciones ajustadas por los autores**.
No se han recuperado ni reajustado aquí las observaciones crudas.
El intervalo de k−4 de la segunda forma protonada supera su media y pKQ2 tiene
incertidumbre grande. No se propagan intervalos conjuntos sin covarianzas.

`mdh2` usa los estados E, E·NAD, E·NAD·Mal y E·NADH:

```text
E + NAD <-> E.NAD
E.NAD + Mal <-> E.NAD.Mal
E.NAD.Mal <-> E.NADH + OAA
E.NADH <-> E + NADH
```

Las constantes aparentes dependen del pH mediante los polinomios del artículo
(ecuaciones 12–20). Se usan literalmente sus factores de carga
`gamma_z=sqrt(0,17)/(1+1,6*sqrt(0,17))*z²`, con z=1,2. No se implementa una
corrección térmica o de fuerza iónica neuronal. Mal y OAA reactivos se obtienen
con sus polinomios de protonación (pK 4,715 y 3,9). Esto modifica concentraciones
cinéticas; no añade un nuevo inventario dinámico de protonación de intermediarios.
El pH se aproxima a partir de la concentración H del compartimento; no se
resuelve separadamente actividad protónica celular.

La constante no publicada k−3 se determina por Haldane (ecuación 21), con
`Keq_aparente = 8,3e−13 / H_M` en base de especies reactivas.
La conversión de H desde mol/m³ a M es explícita. Los cocientes de equilibrio
basados en concentraciones totales incluyen ambos polinomios de protonación.
Las asociaciones usan mol/m³, numéricamente igual a mM; se convierte min⁻¹ a s⁻¹.

Rust calcula el flujo estacionario del ciclo con el teorema de árboles de
matrices; Python resuelve independientemente los balances lineales de ocupación
con normalización, pivoteo y 40 dígitos decimales para evitar pérdida de precisión
en ocupaciones casi equilibradas. No se añaden estados de enzima ligados como reservas
dinámicas: es una reducción cuasiestacionaria conectada a los inventarios finitos.

La capacidad de referencia de oxidación a pH 7 es 27,086953331 s⁻¹, obtenida de
las constantes del modelo publicado. `apply` asigna esa capacidad a MDH2 y conserva
la cantidad activa sintética. Cambiar cantidad o turnover permite sensibilidad.
No se ha medido abundancia neuronal ni se simula disociación dímero/monómero;
la cantidad representa unidades catalíticas activas efectivas.

## Comprobación y límites experimentales

```sh
cargo test --test mdh2
cargo run --example mdh2_assays -- output/mdh2_assays
cargo run --example mdh2_diagnosis -- output/mdh2_diagnosis
python reference/validate_mdh2.py output/mdh2_assays output/mdh2_diagnosis
```

Se comprueban 36 combinaciones de pH y sustratos/productos, reversibilidad,
ceros, unidades, Haldane y las constantes elementales. Los valores generados son
predicciones del modelo, no observaciones. Se informa por separado la comparación
con los 12 equilibrios experimentales de la tabla 2. La constante de base de datos
usada por los autores discrepa hasta 94,84 % con una observación a pH 7; no se
presenta como concordancia dentro de los errores experimentales. Se conserva y
expone esa discrepancia, en vez de ocultarla con una tolerancia de validación.
El modelo publicado describe la forma activa y tiene limitaciones conocidas
con baja concentración enzimática, especialmente a pH ácido.

MDH1 humana a 37 °C y MDH2 porcina a 25 °C no comparten condiciones de ensayo;
HH sigue a 6,3 °C. Sus equilibrios no se han armonizado globalmente. GOT1/2,
transportadores y abundancias siguen sintéticos. Esto limita la inferencia
fisiológica y la interpretación de la MAS completa.

## Por qué no produce ATP el control de 200 ms

Once controles, todos con dt=10 µs y estímulo entre 5 y 6 ms, conservan el mismo
consumo de ATP de bomba. No se cambia el umbral de la sintasa para obtener ATP.

| Intervención | Máximo PMF, mV | ATP sintetizado, mol |
|---|---:|---:|
| Proxy MDH1 anterior | 122,395 | 0 |
| MDH2 específica, capacidad de referencia | 73,113 | 0 |
| Solo cantidad activa MDH2 ×10 | 78,133 | 0 |
| Solo cantidad GOT2 ×10 | 73,529 | 0 |
| Solo cantidad OGC ×10 | 75,816 | 0 |
| Sin fuga de protones | 80,605 | 0 |
| Cantidades de las seis etapas MAS ×10 | 195,586 | 4,566e−17 |
| Capacitancia interna ×0,1 | 194,453 | 3,242e−18 |

Los otros tres controles bloquean MDH2, oxígeno o ANT en la condición MAS ×10.
Sin MDH2 u oxígeno no hay oxidación respiratoria de NADH ni síntesis de ATP.
Sin ANT puede sintetizarse ATP y acumularse en matriz, pero no exportarse para
sostener la bomba. Todos incluyen las mismas comprobaciones de conservación.

El control de referencia suministra NADH y consume oxígeno, pero el flujo es
pequeño: MDH2 acumulada 4,682e−19 mol y NADH respirado 4,121e−19 mol.
En matriz se acumulan 1,038e−17 mol de malato, frente a 1,808e−19 mol de OAA.
Aumentar MDH2 diez veces solo incrementa NADH respirado un 23,87 %; no identifica
a MDH2 como cuello de botella único. La mejoría conjunta muestra dependencia de
la circulación completa y de las concentraciones transitorias.

La carga efectiva de fosforilación sigue siendo 50 kJ/mol con 8/3 H por ATP:
`umbral_PMF = 50000 / ((8/3)*F) ≈ 194,33 mV`. La sintasa permanece cerrada
cuando su afinidad es negativa. ADP/Pi matriciales están disponibles; no es un
atajo de ATP ni una falta oculta de esos sustratos.

El balance eléctrico interno, en mol de carga positiva exportada, es:

```text
carga = 10*NR - (8/3)*ATP_sintasa - fuga - AGC - ANT
psi = psi_inicial + F*carga/capacitancia
PMF = psi + RT/F * ln(H_IMS/H_matriz)
```

PiC mueve Pi y dos H de forma electroneutra; aparece en el balance protónico,
no en la carga del capacitor. En referencia, psi final ≈94,261 mV y el término
químico ≈−21,148 mV: PMF ≈73,113 mV. AGC tiene extensión neta **negativa**,
por lo que contribuye a cargar el capacitor desde los gradientes iniciales; no
se debe interpretar su término como una pérdida positiva en todos los controles.
El informe conserva los signos de AGC, PiC y fuga y distingue energía inicial
almacenada de la aportación respiratoria.

Eliminar fuga no resuelve la insuficiencia. Reducir capacitancia demuestra que
el coste de carga y el horizonte temporal importan. Aumentar todas las cantidades
MAS permite cruzar el umbral hacia 73,6 ms y produce ATP que pasa por ANT,
sostiene más ciclos Na/K y cambia el voltaje final de −64,896 a −69,080 mV.
Son **intervenciones sintéticas de diagnóstico**, sin abundancias ni capacitancia
validadas: no se convierten en parámetros predeterminados ni en una reparación
fisiológica. Tampoco se afirma que MAS humana no pueda funcionar.

La conclusión del modelo es un suministro insuficiente para construir PMF bajo
estas condiciones de arranque, capacidades y horizonte. El siguiente contraste
requiere condiciones iniciales y geometría mitocondrial medidas, MDH2 humana,
GOT/transportadores y coherencia termodinámica a una temperatura común.
