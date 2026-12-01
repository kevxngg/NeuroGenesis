# Auditoría y traspaso v0.18 → v0.19

Base de Claude: `8b31d9d983722fb31543c7a604b095b80a67b64b` (v0.18.0).
Se leyeron primero AUDIT_V018, SUBSTRATE_SUPPLY y sus notas de versión;
después código, ecuaciones, parámetros, pruebas, registros y workflow.
Los hallazgos A1/A3/A5 de Claude cambian la interpretación de v0.16–v0.17:
recuperación parcial en una célula agotando recursos no acredita suministro
sostenido. Se conserva la evidencia histórica y no se reetiqueta como éxito.

## Estado revisado

- Las importaciones O2/glucosa entran como extensiones firmadas en cada RK4;
  los balances de frontera y las rutas anteriores no se reemplazaron.
- La opción Cl intracelular evita el exceso aniónico externo del fixture
  v0.17. Todas las ramas nuevas la usan; no cambiar Cl entre tratamientos.
- La vía citosol–IMS estaba ausente. El H de bomba/glucólisis se acumulaba en
  el citosol y el IMS se agotaba mientras PiC/sintasa/AGC usaban su H.
- La matriz y la carga interna requieren balances distintos: PiC transporta
  dos equivalentes H con HPO4; ANT afecta carga sin ser flujo de H.
- No se descubrió otro defecto de cinética v0.18 que justificara cambiar
  simultáneamente enzimas, carga de sintasa o parámetros de la bomba.

## Intervención v0.19

Vía opcional pasiva H/K externa de corriente cero; contraión finito IMS y
estado RK4 adicional. Repara una vía omitida mediante aproximación reducida,
no implementa toda la electrofisiología de VDAC. Derivación, resultados y
limitaciones en [OUTER_MEMBRANE.md](OUTER_MEMBRANE.md).

La revisión independiente del diseño confirmó signos/disipación y corrigió
una atribución bibliográfica: PMC3736979 es Choudhary et al. 2010, no Rui2011.
La revisión independiente del código detectó errores del desarrollo nuevo:

| Hallazgo nuevo | Corrección y evidencia |
|---|---|
| Igualar estados y tasas iniciales rechazaba controles válidos | Comparar estados; recalcular tasas por condición; test O2/ATP |
| Restar 1−peso perdía movilidad pequeña | Calcular ambos pesos escalados; test G_H/G_K=1e20 RED/GREEN |
| G=0 rechazaba H citosólico cero válido en legado | Opción totalmente bloqueada no evalúa logaritmo de H; regresión de compatibilidad |
| Prueba de agotamiento gastaba otro recurso | Forzar flujo H positivo y gasto RK intermedio superior a K_IMS; comprobar error y rollback |
| Contraión omitido en carga química global | Incluir K_IMS en K total/carga; tests de corrupción de cada reserva |
| Potencial verificado sólo contra cálculo propio | Recalcular corriente K con phi exportado; corrupción 5e-13 detectada |
| Criterio confundía carga insuficiente con dato ausente | Fallo observado se conserva; endpoints ausentes siguen indeterminados |
| Prefijos iguales podían aparentar convergencia hasta10 s | Separar discrepancia común, finalización y soporte de H1 |
| Cuadratura de frontera rechazaba prefijos válidos | Estimar resolución por variación de endpoints; probar integral de señal conocida y corrupción |
| Comparación entre ramas no protegía fixture compartido | Congelar parámetros/pump de CI v0.18 e inventarios iniciales del fixture inalterado |
| CI perdía prefijos al destruir runner | Archivar las doce trayectorias CSV con metadatos y análisis |

Las pruebas RED/GREEN se ejecutaron antes de las correcciones. El registro
original `5968b0c` no se modificó. La enmienda `07168d2` aclara verificación
de prefijos antes de examinar resultados finales; no modifica H1, G, dt,
duración ni umbrales físicos/primarios. No se ocultan pasos rechazados.

La línea base local terminó con 217 Rust y 34 Python aprobadas. Las pruebas
nuevas específicas de Rust (8) y Python (10; 44 totales) se verificaron en el
desarrollo. El binario de estudio recompilado v0.19 fue bloqueado por Windows
App Control 4551; no se alteró la política ni se renombró el binario para
eludirla. La evidencia completa final procede de Linux CI, identificada en
las notas de publicación y OUTER_MEMBRANE. Entorno local: Rust/Cargo 1.100.1,
Python 3.13.17; CI usa Ubuntu, Rust stable y Python 3.12.

## Pendiente para Claude y v0.20

1. Sintasa reversible con potencial ATP/ADP/Pi/H matricial; balance energético
   global todavía abierto. No convertir carga fija en constante medida.
   La nominal sostiene ATP pero conserva IMS pH 8,123, matriz 7,091 y psi
   282 mV: priorizar ese cierre antes de interpretar fisiología mitocondrial.
2. Transporte externo multiespecie con potencial/Donnan y reservas IMS de
   ATP/ADP/Pi/metabolitos. phi H/K no incluye esas corrientes y no se insertó
   selectivamente en ANT/AGC como si fuese un potencial OMM completo.
3. Reoxidación NAD bajo limitación: LDH/exportación de lactato o calibración
   MAS/GPS con datos compatibles, como estudio separado. En la nominal sana
   NAD_c final es 0,249 mM, frente a 0,0031 en blocked: no arrastrar el
   diagnóstico anterior de colapso NAD como cuello de botella demostrado.
4. Calibrar ADP libre/Mg/actividades y condiciones compatibles de temperatura,
   especie/pH. No aumentar margen energético sólo para obtener recuperación.
5. Ventanas relacionadas con tau de decenas de segundos, trenes sucesivos,
   geometría y espacio extracelular plausibles; sin glía/Ca aún.

No cambiar porcentajes de cobertura: añadir transporte no completa una neurona,
un cerebro ni una mente. Diferenciar verificación numérica de validación
biológica al preparar v0.20 y preservar commits por archivo.

## Skills aplicadas

Superpowers: using-superpowers, receiving-code-review, systematic-debugging,
brainstorming, writing-plans, executing-plans, test-driven-development,
requesting-code-review, verification-before-completion y cierre de rama.
Science Superpowers: framing-research-questions, surveying-prior-work,
designing-the-analysis, preregistering-analysis y verificación de resultados.
Scientific Agent Skills: scientific-critical-thinking para procedencia,
validez del control y alcance de la inferencia. No se inventó una skill de
VDAC ni se usaron herramientas experimentales ajenas al integrador.

La revisión crítica de resultados (requesting-red-team-review) no encontró
un defecto que invalidara H1 nominal. Exigió distinguir deriva de reposo,
retorno absoluto al inicio y recuperación tren−reposo; declarar dependencia
de G y falta de mediación ATP aislada; y describir el borde O2=0 como sumidero.
Esas limitaciones y el nuevo orden de prioridades están en OUTER_MEMBRANE.
