# Auditoría v0.20 y desarrollo v0.21

Base auditada: 8c021bb49faa8cb0566915af8b281f3f75801fb0, tag v0.20.0 de Claude.
Primer candidato de código v0.21: ef6fdf5. Registro: 5bca9b4.

La revalidación Python independiente del artefacto reversible-synthase-evidence del CI base 46687992910 reproduce primary supported, H1 y las discrepancias de refinamiento de v0.20. El criterio secundario T_reversible_never_against_affinity es false: rev_g0_weak tiene una muestra por reposo/tren (0,01%) contra la referencia común G0=-30,5 kJ/mol, peor A=-765,4 J/mol. Su propia ley usa -27,9; la comprobación por fila de afinidad propia y balance detallado pasa. La predicción T registrada no se reescribe. No confundir química de referencia con química de cada sensibilidad.

La caída de ATP v0.20 no identificaba por separado la contribución de cinética y energética. Los dos nuevos contrastes son intervenciones constitutivas condicionales; no una descomposición aditiva. La puerta redox sigue fija y no existe cierre global.

Revisión de implementación: la rigidez de G con ATP matricial cero se detectó con prueba RED, análisis de equilibrio y relajación. No se añadió ATP ni se adaptaron escalas. Arranque R común de 50 ms elegido antes del registro; protección en todas las etapas RK4 y refinamiento global separado.

Revisión independiente encontró y se corrigió con regresiones RED/GREEN: cota singular cuando capacidad=0; descarte de prefijos terminales no resueltos; drive respiratorio no recalculado; estimaciones perdidas al fallar convergencia; completitud de tren insuficiente para resultados primarios. Revisión dirigida posterior sin bloqueo restante antes de 10 s. La revisión crítica independiente de resultados se describe abajo.

Verificación local: 8 pruebas Rust nuevas y 61 Python, fmt y clippy aprobados. La suite completa release ejecuta 56 pruebas de biblioteca y se detiene por AppControl4551 al intentar el binario principal: bloqueo de plataforma, no una suite completa aprobada. No eludido.

Registro inmutable: el script prereg.sh original tuvo un fallo de compatibilidad de rutas Git Bash (ROOT C:/ frente a /c/). Copia local con única normalización ROOT=cygpath -u, sin cambiar checks, aprueba FROZEN/INTEGRITY/CHRONOLOGY. El archivo sólo tiene un commit en git; no hubo edición posterior. Repetir auditoría con los resultados finales.

Integración/publicación: PR #1 exige una aprobación y tres checks estrictos; no se usan permisos admin para eludirlos. No se enviaron mensajes, menciones o peticiones de revisión a terceros.

No regresión cuantitativa: los 12 CSV históricos del estudio --synthase de candidato ef6fdf5 (CI46700996918) son idénticos byte a byte a los artefactos de v0.20 CI46687992910, incluidos ambos pasos de reversible y todos los controles. Confirmado con SHA256 por archivo.

## Resultado y revisión científica

Los contrastes registrados E=F-G y K=S-R son supported: 1,026290093e-17 y
3,284223218e-16 mol (0,010263 y 0,328422 mM). Resolución 1e-24 mol en ambos;
el suelo registrado domina sobre las discrepancias reales de refinamiento.
Las 16 trayectorias completan 10 s, con 10001 muestras cada una. La revisión
crítica recalculó desde CSV, sin usar las funciones de análisis, ambos
contrastes, resolución, completitud, f10, tau, auditoría F e integrales sobre
estados comunes. No encontró desviación del registro ni bloqueo crítico.

Las limitaciones importantes de esa revisión quedan incorporadas en
[SYNTHASE_FACTORIZATION.md](SYNTHASE_FACTORIZATION.md): el contraste de endpoint
no equivale a una contribución directa de tasa; S cambia pesos cinéticos además
del factor protónico; recuperación emparejada no equivale a homeostasis; la
resolución numérica no cuantifica incertidumbre biológica. Dos pasos no prueban
orden asintótico ni certifican todo modo acoplado. Retención usa el máximo
observado y tau es un resumen de dos puntos fuera de la ventana observada.

En particular, las tasas medias G>F sobre los estados comunes R coexisten con
ATP_F>ATP_G en las trayectorias propias. No se asignan porcentajes explicativos
al déficit F-R. F sigue siendo un diagnóstico con inconsistencia energética:
94,5025% de muestras de reposo postcambio, definidas y con flujo, contra A real.

CI [46700996918](https://github.com/kevxngg/ultron/actions/runs/46700996918)
verificó el código ef6fdf5: 245 Rust, 61 Python, fmt/clippy y todos los ejemplos
y validadores de las cuatro ramas de CI. Los CSV del estudio nuevo se
revalidaron localmente con Python. Discrepancia máxima de refinamiento
3,10375e-11 V / 9,83429e-9 de inventarios normalizados. Ningún paso rechazado;
la cota máxima muestreada G es 4774,2573 s^-1, sin afirmar un máximo de todas
las etapas internas. No se reclama suite Rust local completa debido a 4551.

## Skills aplicadas y alcance

| Skills disponibles usadas | Contribución |
|---|---|
| using-superpowers / using-science-superpowers | Selección de procedimientos reales instalados |
| receiving-code-review, framing-research-questions, surveying-prior-work | Auditoría de Claude, pregunta y fuentes previas |
| brainstorming, writing-plans, designing-the-analysis | Diseño de dos intervenciones y revisión matemática |
| preregistering-analysis, uncertainty-and-units | Registro inmutable, unidades y argumentos termodinámicos adimensionales |
| executing-plans, test-driven-development, systematic-debugging | Implementación incremental, RED/GREEN y diagnóstico de rigidez |
| requesting-code-review | Revisión independiente de código y regresiones de sus hallazgos |
| verification-before-completion / verifying-results-before-claiming | Evidencia de pruebas, balances, refinamiento y reproducción |
| requesting-red-team-review | Ataque independiente a las conclusiones y recomputación desde CSV |
| reporting-and-archiving-findings / finishing-a-development-branch | Informe, evidencia reproducible y PR sujeto a protección |

No se inventaron Skills especializadas de neurociencia o bioquímica. La física,
las ecuaciones y las restricciones fisiológicas se auditan en el código y la
literatura primaria; una Skill de procedimiento no sustituye esos fundamentos.
Fuentes, ecuaciones y escalas: [SYNTHASE_FACTORIZATION.md](SYNTHASE_FACTORIZATION.md)
y su diseño registrado. No hubo dependencias nuevas.

## Decisiones de implementación y coste de sus límites

1. Arranque R común hasta 50 ms y sólo después intervención: evita un
   transitorio G de picosegundos sin añadir ATP; limita la conclusión a ese
   arranque y no al G frío.
2. Cota dt*Lambda<=0,05 en cada etapa, sin adaptar tasas: excluye pasos
   localmente no resueltos; no certifica todo el Jacobiano. Se añade refinamiento.
3. F después del arranque conserva historia firmada: permite una comparación
   común sin borrar hidrólisis; no reproduce exactamente fixed desde cero.
4. Respiración, fronteras y parámetros congelados: evita ajuste por resultados;
   mantiene las limitaciones redox, de pH y de identificación de v0.20.
5. No eludir aprobación de main ni App Control: la publicación queda pendiente
   de la aprobación requerida y la suite completa se verifica en Linux.
6. Normalizar únicamente ROOT del auditor de registro en una copia local
   Git Bash: preserva sus comprobaciones; el script original no es portable a
   esa combinación de rutas. El registro se conserva byte a byte y su historia
   individual permite verificarlo directamente.

Menor diferido: la cadena de error de uso del runner no enumera --factorization;
la opción funciona y el comando completo está documentado. No afecta resultados.

## Pendientes para la siguiente versión

1. Preregistrar sensibilidad redox 210/230 kJ/mol, con controles propios; después
   diseñar respiración reversible con potencial real NADH/NAD/Q.
2. Estudiar por separado reoxidación NAD citosólico y dependencia de AGC respecto
   a psi/pH; no elegir por ATP final una ley de sintasa no identificada.
3. Membrana externa multiespecie/Donnan y tampón IMS; horizonte largo con K_IMS
   finito y búsqueda registrada de estado estacionario.
4. Conciliar temperatura, especie, Mg, actividades y referencia ATP/ADP/Pi;
   volumen extracelular, glía y Ca siguen pendientes.

La cobertura temática inicial sigue siendo 26/40 (65%), sin avance porcentual
cuantificable de un cerebro o una mente completados. No hay funciones cognitivas
nuevas demostradas. Integrar y publicar v0.21 sólo después del PR aprobado y
checks vigentes; este documento no confirma una Release existente.


## Integración autorizada por el propietario

El estado pendiente de aprobación descrito arriba corresponde al cierre inicial
del candidato. Posteriormente el propietario autorizó explícitamente integrar
sin la revisión del otro colaborador. El PR #1 se integró con un merge normal
`ef0964801a2580cbe49e39a77175a1981854d73c`, mediante los permisos de administrador
que permite la configuración existente. No se modificó la protección de main.
Los 28 commits individuales originales se conservan, sin squash ni rebase.

Antes de esa integración los ocho checks del candidato e486a3b estaban verdes:
245 Rust y 61 Python por ejecución, todos los ejemplos y validadores. Los dos
contrastes registrados se reprodujeron exactamente en ambos CI finales.
La actualización posterior de publicación modifica sólo documentación, cada
archivo en su propio commit. No cambia código, parámetros, registro o resultados.
Se verifica el CI de main antes del tag; la Release enlaza la evidencia final.
La autorización nueva sustituye únicamente la restricción operativa de esperar
otra aprobación; no cambia el protocolo ni la interpretación científica.
