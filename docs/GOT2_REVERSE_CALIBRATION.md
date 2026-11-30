# GOT2 inversa y arranque de MAS (v0.15.0)

La nueva opción `.with_got2_reverse_assay()?` incorpora una restricción humana
en la dirección Glu + OAA → AKG + Asp. Conserva el perfil v0.14 como control.
La calibración sigue siendo parcial: ahora se restringe Km aparente de Glu,
pero no se dispone aquí de velocidades absolutas para determinar Vmax inversa.

## Fuente y conversión correcta

[Qiu et al., Nature Metabolism 2024, DOI 10.1038/s42255-024-01104-w](https://pubmed.ncbi.nlm.nih.gov/39192144/)
informan Km aparente de Glu **8,91 mM**, con OAA **0,2 mM**, GOT2 humana
recombinante 25 nM, a 37 °C y pH 7,4. La lectura es un ensayo acoplado a GDH,
por consumo de NADH. La reacción GOT2 en sí no consume NADH: el acoplamiento
es un método de detección distinto de la respiración del modelo neuronal.
La procedencia, tampón, intervalo de sustrato y límites están en
[got2_reverse_calibration.json](../data/got2_reverse_calibration.json).

El estudio estima Km por Lineweaver–Burk. Aquí se utiliza el valor publicado;
no se han importado velocidades crudas, incertidumbre de Km o kcat inverso.
Las 24 predicciones generadas no se presentan como nuevas observaciones.

En la reducción ping-pong ya implementada, a OAA fijo P:

```text
Km_Glu_aparente = Kq * P / (Kp + P)
kcat_inverso_aparente = kr * P / (Kp + P)
Kq = 8,91 * (0,2 + Kp) / 0,2
kr = kf * Kp * Kq / (Keq * Ka * Kb)
```

Las concentraciones internas en mol/m³ son numéricamente iguales a mM.
Con la hipótesis previa Kp=0,01 mM resulta Kq=9,3555 mM; asignar 8,91
como Kq intrínseco no reproduce el ensayo a co-sustrato finito.
Se mantienen las restricciones directas de Mellis a pH 8 y el equilibrio
prestado 0,147. Combinar esos datos con el nuevo ensayo a pH 7,4 es una
extrapolación sin corrección de pH, no una conciliación experimental demostrada.

Se ensayan Kp=0,001/0,01/0,1 mM, recalculando Kq y kr en cada caso. Todos
conservan la curva directa, el equilibrio y el Km inverso 8,91 mM, pero la
capacidad inversa aparente cambia **100 veces**. Las variantes son hipótesis
de no identificación, no intervalos de confianza. Todavía hacen falta velocidades
absolutas y dependencia de OAA bajo condiciones compatibles.

## Por qué cero ATP a 200 ms no demuestra ausencia de funcionamiento

La corrida de referencia comienza con psi mitocondrial cero. La respiración
debe construir la fuerza protón-motriz antes de superar la carga efectiva de
fosforilación, cuyo umbral sigue siendo 194,330 mV. Con el perfil actualizado,
a 200 ms PMF máxima es aproximadamente **99,774 mV** y ATP oxidativo cero.

Al continuar la misma trayectoria hasta **1 s**, aparece síntesis de ATP:
la primera muestra positiva se observa alrededor de **383 ms**, con resolución
de muestreo de 0,5 ms. Se producen aproximadamente **3,597e−17 mol** de ATP,
que se exporta por ANT y alimenta la bomba. Al final, ATP citosólico es
aproximadamente 2,002e−19 mol, corriente de bomba 0,00744 A/m² y voltaje
−65,501 mV. Hay producción tardía, aunque el nivel citosólico y la bomba siguen
limitados; no se demuestra homeostasis sostenida o fisiología neuronal completa.

Esto amplía la interpretación del informe anterior, que se limitaba a 200 ms.
No se baja el umbral de sintasa ni se incrementa la cantidad de enzimas para
obtener ese resultado a 1 s. Se añade también el perfil previo a 1 s para
comprobar que la aparición tardía no se atribuya indebidamente a cambiar Km.
El validador compara los primeros 200 ms de la trayectoria larga con la corta
en tiempos comunes: deben coincidir, además de pasar los balances de conservación.

## Controles y conexión hasta la membrana

Diecisiete escenarios usan dt=2,5 µs y estímulo entre 5 y 6 ms. Trece duran
200 ms y cuatro duran 1 s: referencia nueva, perfil anterior, sin oxígeno y
MDH2 bloqueada. Cada trayectoria exporta 2001 muestras; el intervalo es
100 µs o 500 µs según duración. Se comprueban química, protones, dos capacitores,
NAD/Q, ATP/ADP/Pi y tasas independientemente con Python.

| Intervención de 200 ms | PMF máximo, mV | ATP sintetizado, mol |
|---|---:|---:|
| Perfil inverso anterior | 99,787 | 0 |
| Km inverso actualizado | 99,774 | 0 |
| Solo cantidad GOT1 ×10 | 148,774 | 0 |
| Solo cantidad GOT2 ×10 | 100,912 | 0 |
| Sin fuga | 110,089 | 0 |
| Seis cantidades MAS ×10 | 195,904 | 4,302e−17 |
| Gradiente inicial psi=220 mV, con oxígeno | 220,000 | 4,845e−18 |
| Gradiente inicial psi=220 mV, sin oxígeno | 220,000 | 7,007e−19 |

Aumentar solo GOT1 incrementa el NADH respirado unas 2,56 veces, frente a 1,031
al aumentar solo GOT2. Son respuestas acumuladas a perturbaciones finitas,
no coeficientes de control de flujo de estado estacionario. El resultado señala
limitación distribuida y reciclaje citosólico, no una avería única en GOT2.
Las cantidades activas siguen siendo sintéticas; estas perturbaciones no se
convierten en parámetros biológicos predeterminados.

La precarga muestra otra distinción: puede haber algo de ATP sin oxígeno si
se aporta previamente energía al capacitor. Ese ATP no prueba respiración MAS;
al terminar el control sin oxígeno, ATP citosólico se agota. Se incluyen bloqueos
de oxígeno/MDH2 a 1 s con arranque descargado para distinguir esa fuente de energía
inicial de la producción respiratoria tardía. ANT bloqueada retiene ATP matricial.

```sh
cargo test --test got2_reverse
cargo run --example got2_reverse_assays -- output/got2_reverse_assays
cargo run --release --example got2_reverse -- output/got2_reverse
python reference/validate_got2_reverse.py output/got2_reverse_assays output/got2_reverse
```

Las pruebas comprueban corrección por OAA finito, no identificación de capacidad,
conservación del modo anterior, ATP tardío en ambos perfiles, bloqueos de 1 s,
precarga sin oxígeno, ANT, respuesta Na/K/voltaje y convergencia 2,5/1,25 µs
atravesando el inicio tardío de síntesis hasta 500 ms.

Persisten las limitaciones de PLP, condiciones de ensayo distintas, abundancias,
MDH2 porcina a 25 °C, HH a 6,3 °C y termodinámica global no conciliada.
El diagnóstico separa arranque, suministro y reservas iniciales; no equivale
a una neurona humana calibrada ni a un cerebro/mente reproducidos.
