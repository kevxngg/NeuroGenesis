# Estado y porcentajes del Programa Ultron

Fecha de revisión: 2026-11-30, v0.17.0.
La base es la tabla de 40 apartados de [ROADMAP.md](ROADMAP.md).
El denominador es un conjunto de temas, no horas, complejidad o trabajo restante.

| Estado de un apartado | Cantidad | Porcentaje de los 40 |
|---|---:|---:|
| Inicial: mecanismo ejecutable y probado en dominio limitado | 5 | 12,5 % |
| Parcial: existe una parte del mecanismo | 21 | 52,5 % |
| Pendiente: sin implementación | 14 | 35,0 % |
| Con alguna implementación: inicial + parcial | 26 | **65,0 %** |

**65 % mide cobertura inicial de temas.** No mide cuánto del cerebro o de la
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
`100*(Inicial+Parcial)/40`. Si cambia el alcance o el número de filas, informar el
nuevo denominador; no comparar porcentajes como si representaran la misma tarea.
