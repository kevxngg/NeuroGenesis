# ATP y recuperación iónica durante actividad repetida (v0.16)

Este avance añade protocolos y diagnósticos al motor celular existente. No cambia
las ecuaciones ni las capacidades de producción, transporte o consumo de ATP.
La recuperación es una observación que puede fallar, no una condición impuesta
al integrador. No se reinician iones, ATP, voltaje ni estado mitocondrial.

## Pregunta, diseño y reproducción

La [pregunta y literatura](science-superpowers/questions/2026-11-30-repeated-activity.md),
el [plan](superpowers/plans/2026-11-30-repeated-activity.md) y el
[registro previo](science-superpowers/preregistrations/2026-11-30-repeated-activity.md)
están en Git. Se registraron antes de las nuevas trayectorias.

```sh
cargo test --all-targets
cargo test --release --all-targets
python -m unittest discover -s reference -p 'test_*.py'
cargo run --release --example repeated_activity -- output/repeated_activity
python reference/validate_activity.py output/repeated_activity
```

Cinco pulsos rectangulares de 0,2 A/m², duración 1 ms, separación 50 ms;
inicios 100, 150, 200, 250 y 300 ms. Carga externa total 1e-12 C para área
1e-9 m². Ventanas enteras semiabiertas evitan errores de frontera por sumas
de tiempo en coma flotante. Se registran cruces ascendentes de 0 V en cada
paso, sin depender del muestreo CSV. No se garantiza un disparo por pulso.

Doce trayectorias de 2 s, 4001 muestras cada una a intervalos de 0,5 ms:
reposo/tren para referencia, ausencia inicial de O2, ausencia inicial de glucosa,
bomba bloqueada y ATP citosólico inicial cero; la pareja de referencia también
se ejecuta a dt=1,25 µs frente a 2,5 µs. Paso fijo RK4; no actualización adaptativa
ni tolerancias utilizadas para recortar inventarios negativos.

La comparación principal se hace a 350 ms y 2 s. El primer instante está 49 ms
después de terminar el último pulso; no es el máximo instantáneo de carga iónica.
La cinética de reposo NO se supone estacionaria. Para cualquier variable x:

```text
delta_x(t) = x_tren(t) - x_reposo_emparejado(t)
fraccion_recuperada = 1 - |delta_x(2 s)| / |delta_x(0,35 s)|
```

Se conservan desviaciones firmadas, cruce de referencia, empeoramiento (fracción
negativa) y resultados indeterminados si la carga inicial no supera 1e-24 mol.
Ese umbral es resolución de diagnóstico, no una constante fisiológica. Una
fracción positiva indica reducción parcial de la diferencia, no restauración
de las concentraciones iniciales ni equilibrio electroquímico.

El criterio principal registrado exige reducción de ambas desviaciones Na_i y
K_o a ambos pasos. ENa y EK se informan por separado: un inventario que converge
no implica que su diferencia de potencial de Nernst también lo haga, porque
ambas trayectorias basales pueden evolucionar de forma no lineal.

## Mecanismos, reservas y ecuaciones

Se reutiliza el perfil MDH2/GOT1/GOT2 inversa v0.15 sin multiplicadores de enzimas.
Se habilita la reserva de glucosa de 1e-15 mol del experimento de combustible;
el diagnóstico anterior de GOT2 aislaba MAS sin glucosa. Geometría y concentraciones
siguen siendo sintéticas: volúmenes intra/extracelulares 1e-15 m³, Na_i=50 mM,
K_i=400 mM; exteriores calculados para ENa=50 mV y EK=-77 mV a 279,45 K.
Cada volumen de 1e-15 m³ equivale a 1 pL.
ATP citosólico inicial 0,02 mM, ADP 2 mM y Pi 5 mM; ATP matricial inicial cero,
psi inicial cero. O2 inicial 0,2 mM; NAD/NADH e intermediarios son reservas finitas.
Todos los valores, capacidades y condiciones de ensayo se exportan en
`experiments.csv`; el primer registro de cada trayectoria conserva sus reservas.

La Na/K-ATPasa mantiene su saturación fenomenológica dependiente de Na_i, K_o,
ATP y agua. Cada mol de ciclos exporta 3 mol de Na, importa 2 mol de K y
consume 1 mol de ATP. La producción mitocondrial sólo llega al citosol vía ANT;
glucólisis y TCA se contabilizan en sus compartimentos. La sintasa conserva
su restricción de afinidad contra la carga fija de fosforilación.

```text
delta ATP_c = 2 G + ANT + AK - ciclos_bomba
delta ATP_m = T + sintasa - ANT
delta Na_i = -Na_canales_hacia_fuera - 3 ciclos_bomba
delta K_o =  K_canales_hacia_fuera - 2 ciclos_bomba
W_bomba/mol = F [3 ENa - 2 EK - Vm]
```

La última expresión se deriva de exportar Na con coste 3F(ENa-Vm) e importar K
con coste 2F(Vm-EK). Vm significa interior menos exterior. A ENa=50 mV,
EK=-77 mV, Vm=-65 mV, el coste es 35,603 kJ/mol de ciclos. Es diagnóstico;
no convierte la bomba irreversible actual en un mecanismo termodinámico completo.

**Desviación declarada:** el registro previo contenía +Vm en este diagnóstico
secundario. Una prueba RED/GREEN de transporte de carga neta detectó el signo;
se corrigió a -Vm y se descartó la corrida parcial inicial. El archivo congelado
no se reescribió. Ni las ecuaciones de movimiento ni el criterio principal
cambiaron. La normalización de convergencia explicita además un suelo numérico
de 1e-24 mol para pools inicialmente cero, junto con sus magnitudes iniciales
y actuales; no se interpreta como concentración mínima ni se añade al estado.

## Verificación e interpretación científica

Python reutiliza la verificación independiente de enzimas para CHNOP, carga,
intermediarios, redox, tres reservas de protones, ambos capacitores, ANT/PiC,
ATP/ADP/Pi, tasas enzimáticas y afinidad de sintasa. Añade las ecuaciones de
inventario de Na/K, carga del electrodo, igualdad de estados y parámetros entre
parejas, pasos/cadencias prescritos y convergencia de TODOS los pools químicos
y seis pools iónicos de membrana. El control de convergencia usa <0,2 mV de
diferencia máxima de voltaje y <0,1% de diferencia normalizada de pools.

`activity.csv` contiene recuentos/extremos por paso; `analysis.json` es derivado,
con desviaciones, consumo/producción/bombeo adicionales sobre el reposo y
discrepancias de convergencia. El informe se escribe incluso si la convergencia
falla; no se confunde una carga indeterminada con falta de recuperación medida.
Los datos extensos permanecen fuera del historial; CI vuelve a generarlos.

La verificación comprueba el modelo implementado. No es validación de una neurona
humana: HH es de calamar a 6,3 °C, los ensayos enzimáticos usan otras temperaturas,
especies y pH; no se conciliaron todas esas condiciones. La bomba no tiene
afinidad ATP/ADP/Pi ni reversibilidad y no se ha cerrado un balance global de
energía libre. No se simulan Ca, glía, vasculatura, transporte de combustible
desde el exterior, vesículas, volumen/osmótica o regulación por expresión génica.
Dos segundos no prueban estabilidad crónica ni recuperación completa a decenas
de segundos. No se atribuyen funciones cognitivas a estas trayectorias.

No O2 elimina oxidación/síntesis respiratoria desde un gradiente descargado,
pero no implica cero ATP por glucólisis. No glucosa deja NADH inicial como fuente
de energía finita. Cero ATP inicial no elimina ADP, NADH o combustible: la
recuperación puede arrancar si los mecanismos ya implementados lo permiten.

## Resultado principal a ambos pasos

La referencia genera cinco picos en el tren y ninguno en su reposo emparejado.
Los valores siguientes corresponden a dt=2,5 µs; dt=1,25 µs conserva las cifras
mostradas y la dirección de todos los cambios.

| Desviación tren menos reposo | 350 ms | 2 s | Reducción de magnitud |
|---|---:|---:|---:|
| Na_i, mM | +0,822581 | +0,779975 | 5,1796 % |
| K_o, mM | +0,807924 | +0,761228 | 5,7797 % |
| ENa, mV | −0,446322 | −0,440225 | 1,3662 % |
| EK, mV | +1,231082 | +1,260169 | **−2,3628 %** |
| ATP citosólico, mM | −0,00125302 | −0,01574277 | **−1156,39 %** |

La fracción de ATP usa el pequeño déficit de 350 ms como denominador; el valor
negativo grande NO significa ATP negativo ni consumo superior al inventario.
ATP final es 0,816837 mM en el tren y 0,832579 mM en reposo, frente a 0,02 mM
iniciales. El suministro repone ATP absoluto, pero no elimina la diferencia
inducida por la actividad. Producción total del tren: 1,706982e-15 mol;
ciclos de bomba: 9,101086e-16 mol. Sobre reposo, producción adicional acumulada
5,787514e-20 mol y consumo adicional de bomba 1,580461e-17 mol; la diferencia
se cubre principalmente con el inventario de ATP, no con un incremento equivalente
de síntesis. Los acumulados incluyen estimulación y recuperación, no son un
coste aislado por potencial de acción.

El criterio principal de disminución de las dos cargas iónicas se cumple a ambos
pasos, pero la mayor parte de la desviación persiste a 2 s. EK se aleja del
control pese a la pequeña reducción de K_o: el denominador basal también cambia.
En reposo, Na_i pasa de 50 a 47,357344 mM y K_o de 16,345313 a 14,716439 mM;
ese estado NO es un equilibrio homeostático calibrado. Una recuperación aparente
respecto al estado inicial confundiría deriva basal con respuesta al tren.

Convergencia en referencia: diferencia máxima de voltaje 5,776e-11 V en tren
y 8,832e-14 V en reposo; máxima diferencia normalizada de pools 2,408e-7 en
ambas parejas. Pasan los límites registrados, incluidos Na/K/Cl. La estabilidad
numérica no convierte la deriva de reposo en validación fisiológica.

## Controles y comprobaciones finales

Todas las condiciones producen cinco picos en el tren y cero en su reposo.
Una descarga breve aprovecha gradientes iniciales finitos; no demuestra suministro
energético suficiente ni capacidad de mantener actividad indefinidamente.

| Condición | ATP citosólico final, mM | Reducción Na_i | Reducción K_o |
|---|---:|---:|---:|
| Referencia | 0,816837 | 5,1796 % | 5,7797 % |
| Sin O2 inicial | 0,00000701027 | −1,7281 % | −0,1303 % |
| Sin glucosa inicial | 0,000276285 | −2,5220 % | −0,1504 % |
| Bomba bloqueada | 1,717986 | −3,2064 % | −0,7537 % |
| ATP citosólico inicial cero | 0,958932 | 4,8911 % | 5,5246 % |

Sin oxígeno no hay ATP por sintasa: quedan glucólisis y TCA a nivel de sustrato
hasta agotar capacidades y reservas redox finitas. El déficit de ATP frente a
reposo casi desaparece porque AMBAS trayectorias terminan alrededor de 7 nM;
no es recuperación de disponibilidad energética. Sin glucosa, MAS utiliza el
NADH inicial y produce 1,278664e-16 mol de ATP mitocondrial, pero no se reducen
las dos desviaciones iónicas. Bomba bloqueada acumula ATP sin restauración activa
de Na/K. Cero ATP inicial puede arrancar con la energía redox almacenada, cargar
la mitocondria y habilitar glucólisis; no se añadieron moléculas desde el exterior.

Resultados de ingeniería y verificación:

- 196 pruebas Rust aprobadas (188 anteriores y 8 nuevas), sin aserciones fallidas.
  El comando local `cargo test --release --all-targets` termina con error porque
  Windows bloquea antes de ejecutar el arnés de `multiscale` (os error 4551).
  No se cambió la directiva ni se renombraron binarios para evitarla. La corrida
  debug anterior quedó interrumpida al sustituirla por la batería optimizada
  vigente después de añadir pruebas. El CI Linux reproduce el comando completo.
- 21 pruebas Python aprobadas (11 anteriores y 10 nuevas); las nuevas también
  pasan con `python -O`. `rustfmt`, `clippy --all-targets -- -D warnings` y
  `cargo check --all-targets` aprobados.
- Los 31 comandos previos de ejemplos/validadores del CI pasan localmente, usando
  ejemplos optimizados; también se ejecutó `electronic`, que ahora entra en CI.
  Las doce trayectorias nuevas pasan conservación, cinéticas, protocolo y
  convergencia. El workflow contiene los 19 ejemplos ejecutables.
- Los 18 CSV originales de GOT2, incluido su archivo de parámetros, son idénticos
  byte a byte antes/después de extraer el exportador, en el mismo equipo.
- Máximos residuos de carga independientes de la batería nueva: plasma
  2,055e-23 C, membrana mitocondrial 4,039e-28 C.
- La revisión independiente encontró verificaciones faltantes de pasos,
  emparejamiento, iones, extremos y estados indeterminados. Se corrigieron con
  pruebas de regresión, incluida exportación de volúmenes distintos y signos
  diminutos. No quedan hallazgos sustantivos pendientes de esa revisión.

Durante validación apareció un falso residuo de electrodo de 1,158e-22 C en
el paso fino: a 250 ms el reloj acumulado difería 5,79e-13 s del límite entero.
Se corrigió la referencia del validador al número de intervalos del protocolo,
con una prueba de regresión; no se relajó la tolerancia de 1e-22 C ni se alteraron
las trayectorias. Se conserva la comprobación separada del reloj de muestreo.

**Siguiente avance prioritario:** conciliar y calibrar los flujos basales de
canales/bomba y su termodinámica ATP/ADP/Pi con datos de condiciones compatibles.
Después contrastar recuperación durante ventanas mayores y trenes sucesivos.
No añadir restauración automática de concentraciones ni ampliar sin límite el
horizonte hasta obtener éxito. La homeostasis completa continúa pendiente.

## Archivos y revisión

Código: `src/activity.rs`, exportación en `src/lib.rs`, `tests/activity.rs`,
`examples/repeated_activity.rs`, `examples/support/activity_model.rs`,
`examples/support/shuttle_csv.rs` y reutilización en `examples/got2_reverse.rs`.
Python: `reference/validate_activity.py`, `reference/test_activity.py` y modo
adicional en `reference/validate_shuttle_enzymes.py`. Integración:
`.github/workflows/ci.yml`, `Cargo.toml`, `Cargo.lock`. Documentación: este informe,
README, MODELS, PROJECT_STATUS, ROADMAP, validation.txt, pregunta, plan y registro
previo. Los cambios se publican en `feature/repeated-activity-recovery`, con un
solo archivo por commit y sin reescribir historial. El historial y CI de esa
rama permiten identificar la versión exacta usada al reproducir el protocolo.

## Skills realmente utilizadas

- Superpowers: `brainstorming`, `writing-plans`, `executing-plans`,
  `test-driven-development`, `systematic-debugging`, `requesting-code-review`,
  `verification-before-completion`, `finishing-a-development-branch`.
  Se aplicaron diseño incremental, pruebas antes de implementar, análisis de
  causas, revisión independiente y comprobación previa a publicar.
- Science Superpowers: `framing-research-questions`, `surveying-prior-work`,
  `designing-the-analysis`, `preregistering-analysis`,
  `setting-up-reproducible-analysis`, `verifying-results-before-claiming`.
  Pregunta falsable, registro previo en Git, controles emparejados, procedencia
  de datos y distinción entre verificación matemática y validación biológica.
- Scientific Agent Skills: `scientific-critical-thinking`, para evaluar
  aplicabilidad de fuentes, confusores, no identificación y límites de inferencia.
  `get-available-resources` comprobó recursos efectivos antes de seguir con las
  verificaciones largas; no se ejecutaron pruebas de estrés ni tareas de GPU.

No se inventó una Skill de simulación neuronal: las instaladas de EEG,
Neuropixels, trazadores 13C o dinámica molecular no son adecuadas para este
integrador de compartimentos. Se usó la arquitectura del repositorio y literatura
primaria para las especialidades biofísicas y metabólicas. Las reglas de aprobación
intermedia se adaptaron a la instrucción explícita del usuario de ejecutar de
forma autónoma. No hay procesos de laboratorio ni credenciales publicadas.
