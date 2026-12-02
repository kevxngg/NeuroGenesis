# Desarrollo y auditoría de v0.25.0

Base: main `7cf9f1b` (v0.24.0). Objetivo: separar las causas del déficit del
EGTA del estudio E cambiando un factor cada vez.

## Proceso

1. Fuentes: geometría (rejilla de 35 nm, distancia perimetral 18–21 nm),
   corriente (3,3 pS, reversión +45 mV, 0,35 pA en el máximo de ICa) y ATP con
   EGTA, verificados en el texto y las tablas de Nakamura et al. 2015.
2. TDD de distancias por canal y de la rejilla; sin geometría, C, D y E se
   reproducen byte a byte.
3. Validador que recalcula V*, la permeabilidad corregida y las distancias,
   reintegra 3 semillas por brazo y comprueba que los brazos base repiten E.
   Una expectativa de prueba equivocada (máximo de corriente durante la meseta)
   se corrigió: el máximo es la corriente de cola, como en la física real.
4. Registro F congelado (`917a667`) y ejecución con 200 semillas.
5. Red-team con simulación independiente y verificación en la fuente.
6. Repetición exploratoria con 2000 semillas con el código real.

## Resultados

F1 not_supported (0,768; 0,744 con 2000 semillas), F2 not_supported (0,0054),
F3 supported (3,31). Predicciones registradas cumplidas. Detalle en
[PRESYNAPTIC.md](PRESYNAPTIC.md).

## Correcciones del red-team aceptadas

| # | Hallazgo | Verificación | Consecuencia |
|---|---|---|---|
| X1 | La rejilla de 35 nm es la de canales abiertos del modelo fijo de Nakamura; su modelo estocástico usa 16 canales a 20–25 nm | Texto y leyenda de la figura 7 | La geometría de F es híbrida; resultado condicionado a ella |
| X2 | El sensor de Kochubey no aumenta la liberación | Tabla S2 | Retirada mi conclusión (U-2026-014) |
| X3 | Con 200 semillas los brazos con geometría dependen de pocas semillas | 2000 semillas: 0,639 y 0,744 | Valores registrados algo altos; F1 se mantiene |
| X4 | Los factores interactúan | Suma 0,809 frente a 0,768 | Efectos sólo uno cada vez |
| X5 | Una simulación independiente discrepa con geometría y EGTA (0,50 frente a 0,64) | No resuelta | Anomalía abierta U-2026-013 |

## Desviaciones declaradas

1. La repetición con 2000 semillas y las geometrías alternativas (56–59 %) son
   exploratorias y no sustituyen al registro.
2. El suelo de liberación espontánea domina el brazo con BAPTA; su 0,999 sólo
   indica que la liberación evocada desaparece.

## Verificación local

Windows 11: 279 pruebas Rust y 87 Python, fmt y clippy limpios.

## Prioridades para v0.26

1. Auditar la discrepancia entre especificaciones (U-2026-013).
2. Registrar una geometría fiel al modelo estocástico de Nakamura (16 canales,
   20–25 nm) y, si la aproximación de tampón en exceso no basta, un solver de
   difusión con el tampón fijo dinámico.
3. Después, unir la liberación a la postsinapsis y la plasticidad por Ca2+.
