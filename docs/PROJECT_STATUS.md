# Estado y porcentajes del Programa Ultron

Revisión técnica: v0.27.0.
La base es la tabla de 47 apartados de [ROADMAP.md](ROADMAP.md) (40 en v0.22.0;
ampliada después con siete apartados de origen de la vida, desarrollo, energética y medidas).
El denominador es un conjunto de temas, no horas, complejidad o trabajo restante.

| Estado de un apartado | Cantidad | Porcentaje de los 47 |
|---|---:|---:|
| Inicial: mecanismo ejecutable y probado en dominio limitado | 5 | 10,6 % |
| Parcial: existe una parte del mecanismo | 23 | 48,9 % |
| Pendiente: sin implementación | 19 | 40,4 % |
| Con alguna implementación: inicial + parcial | 28 | **59,6 %** |

Con la tabla anterior de 40 apartados la cobertura era 26/40 = 65 %. La caída
no es un retroceso: el denominador creció al ampliar el horizonte.

**60 % mide cobertura inicial de temas.** No mide cuánto del cerebro o de la
mente está completado. Los apartados tienen alcances y dificultades distintos,
y ninguno se considera una reproducción biológica completa. No existe todavía
una estimación defendible del porcentaje global de terminación ni del tiempo
restante; asignar el mismo peso de trabajo a cada fila produciría falsa precisión.

El progreso concreto es un prototipo celular con metabolismo/redox, intermediarios,
respiración, ATP, transporte mitocondrial, bomba Na/K, gradientes y voltaje acoplados.
Hay controles de conservación y convergencia y restricciones parciales de ensayos.
La producción tardía de ATP de MAS después de 200 ms se analiza en
[GOT2_REVERSE_CALIBRATION.md](GOT2_REVERSE_CALIBRATION.md).

v0.16 añade trenes repetidos, recuperación respecto a reposo emparejado,
presupuestos adicionales de ATP/Na/K y controles de recursos hasta 2 s. El
protocolo y sus resultados están en [REPEATED_ACTIVITY.md](REPEATED_ACTIVITY.md).
No cambia los estados de las 40 filas: medir recuperación parcial no completa
la homeostasis ni valida fisiología neuronal.

v0.17 añade un modo opcional de bomba reversible ATP/ADP/Pi/H y clausura basal
por especie. La calibración es condicional y no identifica datos biológicos
faltantes. Se documenta en [BASAL_PUMP.md](BASAL_PUMP.md); los porcentajes de
cobertura y el estado parcial de homeostasis permanecen iguales.

v0.18 audita v0.16-v0.17 ([AUDIT_V018.md](AUDIT_V018.md)): el O2 se agotaba
dentro de la ventana de 2 s y la clausura de Cl violaba la electroneutralidad
extracelular. Añade un borde opcional de O2/glucosa y una clausura de Cl
intracelular. El estudio registrado de 10 s ([SUBSTRATE_SUPPLY.md](SUBSTRATE_SUPPLY.md))
no apoya un ATP sostenido: el límite es el compartimento intermembrana cerrado a
protones y la saturación redox del citosol. Las 40 filas no cambian de estado.

v0.19 añade una vía pasiva H/K citosol–IMS con K finito y balances de tres
reservas H. El criterio registrado nominal se cumple a 10 s: ATP 2,007 mM,
99,73% de su máximo, y recuperación parcial Na/K respecto al reposo. No
demuestra homeostasis sostenida: hay deriva de reposo, dependencia de G,
gradiente químico de pH invertido y psi alto. El NAD nominal ya no colapsa.
Prioridad: sintasa reversible y potencial de fosforilación matricial real.
Ver [OUTER_MEMBRANE.md](OUTER_MEMBRANE.md) y [AUDIT_V019.md](AUDIT_V019.md).
Los estados de las 40 filas y la cobertura inicial del 65% permanecen iguales.

v0.20 audita v0.19 ([AUDIT_V020.md](AUDIT_V020.md)) y añade una sintasa
reversible opcional con el potencial de fosforilación real de la matriz
([SYNTHASE.md](SYNTHASE.md)). El criterio registrado (ATP dentro de 10 s y
recuperación parcial) se cumple, con ATP 17 % menor que con carga fija; la
caída la fijan la cinética de protones (IMS alcalino) y la puerta redox fija
de la respiración. No hay cierre termodinámico global ni estado estacionario a
10 s. Los estados de las 40 filas y la cobertura del 65 % no cambian.

v0.21 añade controles opcionales para separar energética y cinética de la
sintasa sin cambiar respiración ni ajustar parámetros por el resultado.
Los dos contrastes registrados a 10 s son supported: F-G = 0,010263 mM y
S-R = 0,328422 mM de ATP citosólico en reposo. Las 16 trayectorias completan
y cumplen el criterio de refinamiento. Son intervenciones condicionales,
no una descomposición causal aditiva ni una identificación biológica de
las leyes. La recuperación Na/K sigue siendo parcial, con deriva de reposo;
no se demuestra estado estacionario. Ver [SYNTHASE_FACTORIZATION.md](SYNTHASE_FACTORIZATION.md)
y [AUDIT_V021.md](AUDIT_V021.md). Las 40 filas y la cobertura del 65 % no cambian.

v0.22 audita v0.21 ([AUDIT_V022.md](AUDIT_V022.md)) y estudia la
respiración en dos registros ([RESPIRATION.md](RESPIRATION.md)). Mover la
puerta redox fija entre 210 y 230 kJ/mol cambia el ATP de reposo un 0,31 %
(predicción de dependencia refutada) y una puerta opcional con potenciales
redox reales NAD+/NADH, ubiquinona y O2 lo deja igual (+0,007 %, prueba de
baja severidad), con pmf ≈ 1 mV mayor (signo dependiente de parámetros). La
energía respiratoria no limita el ATP a 10 s, que no es estacionario. La
puerta real del quinol no es evaluable: la lanzadera GPS no lleva flujo en
el fixture. En v0.22.0 las 40 filas y la cobertura del 65 % no cambian; después la tabla
se amplía a 47 filas (57,4 %) con el horizonte de [VISION.md](VISION.md).

Decisión de rumbo: la etapa de energía celular (filas 17–20) se considera
suficiente como base. Se conserva como módulo verificado internamente
(no validado fisiológicamente) y, desde v0.23, la
prioridad pasa a calcio, liberación de transmisor, STDP en el circuito y un
microcircuito con una tarea medible, usando un modelo efectivo de ATP derivado
del detallado.

v0.26 explica la discrepancia de v0.25 y, con la geometría estocástica de
Nakamura, el efecto del EGTA del modelo es compatible con el medido (0,65 y
0,58 frente a 0,56 ± 0,05). La cobertura no cambia (28/47).

v0.25 separa las causas del déficit del EGTA: la geometría del grupo de
canales es el factor dominante (0,20 → 0,64), pero con la rejilla usada la
liberación cae al 0,5 % y una implementación independiente discrepa en los
brazos con geometría y EGTA. La cobertura no cambia (28/47).

v0.24 hace estocásticos los canales del grupo y compara el modelo con una
medición del cáliz que no se usó para ajustarlo: el EGTA inhibe un 20 % frente
al 56 % medido (estudio E, negativo). La cobertura no cambia (28/47).

v0.23 añade la liberación de transmisor dependiente de Ca2+
([PRESYNAPTIC.md](PRESYNAPTIC.md)): la fila 24 pasa de pendiente a parcial
(28/47 = 59,6 %). El estudio C (neurona a 6,3 °C) es negativo: cada espiga
agota el terminal. El estudio D (24 °C) reproduce cooperatividad, prueba
BAPTA/EGTA y facilitación, en una ventana estrecha de temperatura y con
parámetros hipotéticos; no es validación biológica.

Sinapsis, circuitos pequeños y STDP existen como experimentos limitados separados
de parte de la cadena metabólica. No hay regiones cerebrales funcionales,
comportamiento autónomo ni tareas cognitivas demostradas. Las nueve filas 32–40
(percepción/atención, memoria, aprendizaje integrado, emoción/motivación,
pensamiento/lenguaje, creencias/personalidad, identidad/metacognición,
conducta e investigación de conciencia) no tienen metas completas demostradas:
**0 de 9**. La fila de aprendizaje es parcial por STDP aislada; esto no acredita
aprendizaje funcional en una tarea integrada.

Las pruebas de software y balances verifican el modelo implementado. Reproducir
parámetros de un ensayo no valida automáticamente fisiología neuronal, y esas
validaciones no demostrarían por sí solas capacidades mentales. El siguiente
avance debe medirse con datos compatibles, criterios de validación por mecanismo
y tareas observables antes de afirmar funciones cognitivas.

Para actualizar el porcentaje, contar los estados de las 40 filas y calcular
`100*(Inicial+Parcial)/47`. Si cambia el alcance o el número de filas, informar el
nuevo denominador; no comparar porcentajes como si representaran la misma tarea.
