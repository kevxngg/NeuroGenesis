# Desarrollo y auditoría de v0.27.0

Base: main `2bb1367` (v0.26.1).

## Proceso

1. Segunda revisión del usuario tras v0.26.1. Se ejecutaron en local los jobs
   largos afectados antes de cada push; se añadieron `calyx_p14_corrected_for_spike`,
   `constants::thermal_voltage_v` (bit a bit idéntico) y los validadores con
   Python 3.10 en el CI.
2. Fuentes verificadas en resúmenes o texto abierto: Postlethwaite et al. 2007
   (resumen), Kufel y Wojcik 2018 (PMC5973960, tabla 1), Clements et al. 1992,
   Steinert et al. 2010, Bartol et al. 2015 (PMC4595661), Sätzler et al. 2002.
3. Factibilidad (sin resultados del estudio): el HH dispara a 25 °C; a 28 °C
   ya no supera 0 mV. Temperatura de trabajo 25 °C, explícita.
4. Módulo `postsynaptic` por TDD: conservación, equilibrio analítico con
   glutamato constante, Mg2+, convolución y ajuste sobre señales conocidas.
5. Registro H congelado (`ed59211`) antes de calcular ninguna EPSC.
6. Ejecución de H: anomalía en el control de paso. Investigada antes de tocar
   nada (U-2026-016): ruido de muestreo de una liberación con cola pesada, sin
   fallo del integrador. H queda `unverified` según su regla.
7. Registro I congelado (`10cb754`) con semillas no vistas; ejecución y
   validación: I1 supported.
8. Red-team independiente con acceso al código y a las salidas.

## Resultados

| Estudio | τ rápida (ms) | Cambio con dt/2 | Pico (nA) | Estado |
|---|---:|---:|---:|---|
| H (semillas 0–199) | 0,627 | 5,5 % | −0,24 | unverified |
| I (semillas 2000–3999) | 0,623 | 1,4 % | −0,20 | supported; I2 not_supported |

Medido (Postlethwaite 2007, 25 °C): τ 0,75 ± 0,09 ms; EPSC −3,14 ± 0,59 nA.

## Correcciones del red-team aceptadas

| # | Hallazgo | Cambio |
|---|---|---|
| R1 | La τ evocada mide sobre todo la asincronía de la liberación; con liberación instantánea sería 0,47 ms | Declarado; τ depende del terminal y de la espiga HH |
| R2 | Esquema, tasas y glutamato vienen del modelo basado en la misma fuente del dato | Declarada la circularidad parcial |
| R3 | Ventana de ± 2 DE entre células, modelo 1,4 DE por debajo; pico→1/e da 0,82 ms | «Compatible» en sentido débil, con distancia y estimador alternativo |
| R4 | El control de paso no está emparejado y con 2000 semillas es poco exigente | Exploración determinista en campo medio: 0,007 % |
| R5 | I se registró tras ver H | I no se presenta como confirmación independiente de H1 |
| R6 | La calibración NMDA del validador se cumplía por construcción | Ahora con convolución propia (muestra cada 100 pasos y entorno del pico) |
| R7 | NMDA lento, conductancia NMDA calibrada sobre poca liberación y Ca2+ truncado | NMDA/AMPA y Ca2+ marcados como no interpretables |
| R8 | `warm35` no acelera la liberación ni el aclaramiento | Declarado |
| R9 | Núcleo nulo en t = 0: un paso de retraso | Declarado |
| R10 | Topología O_i/D_i no verificada contra la figura | Declarado; el texto confirma unión independiente |

No aceptado: recalcular en Python la liberación media de las 2000 semillas
(horas en Python puro sin dependencias). Queda como límite declarado.

## Desviaciones declaradas

- 25 °C en lugar de los 24 °C del plan (temperatura del dato primario).
- El terminal conserva los 24 °C del conjunto de Nakamura.
- El estudio I no estaba en el plan; nace de la anomalía de H.

## Prioridades para v0.28

Plasticidad derivada del Ca2+ postsináptico, con una espiga y una liberación
más fieles antes de interpretar el Ca2+ NMDA: el Ca2+ de esta versión no es
interpretable. Pendientes: probabilidad de liberación baja, espiga presináptica
medida del cáliz y cinética NMDA a temperatura ambiente con fuente directa.
