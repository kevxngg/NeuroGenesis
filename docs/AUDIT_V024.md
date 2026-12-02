# Desarrollo y auditoría de v0.24.0

Base: main `954a444` (v0.23.0). Objetivo: canales estocásticos y parámetros
medidos en el cáliz, para contrastar el modelo con una medición independiente.

## Proceso

1. TDD de los canales estocásticos (cadena C0–C1–O por canal, SplitMix64 con
   secuencia de referencia comprobada en Python). Sin semilla, los estudios C
   y D se reproducen byte a byte; un primer intento lo rompió por cambiar el
   orden de las multiplicaciones y se corrigió antes de confirmar.
2. Fuentes: un agente extrajo valores de Nakamura et al. 2015 (texto y tablas
   S1–S2), Keller 2015, Faas 2007, Bartol 2015 y otros; verifiqué en el texto
   el ATP, la corriente y la inhibición por EGTA medida (56 % a P14).
3. Validador Python que reproduce el generador, los saltos de cada canal y la
   integración; 4 pruebas con señales conocidas y corrupción.
4. Viabilidad sin endpoints (coste y coincidencia exacta Rust–Python de un
   rastro). Registro E congelado (`926c398`) y ejecución con 200 semillas.
5. Red-team que recalculó desde los datos y comprobó la transcripción.

## Resultados

E1 not_supported (EGTA 20 % frente a 56 %); E2 supported; E3 en el límite
(0,503 frente a 0,5); E4 not_supported (2,33). Detalle en
[PRESYNAPTIC.md](PRESYNAPTIC.md).

## Errores propios encontrados por el red-team (verificados en la fuente)

| # | Error | Efecto |
|---|---|---|
| T1 | Usé 0,15 pA a 0 mV, valor del recuento de canales de Nakamura, no el de su simulación (0,35 pA en el pico de la espiga) | Entrada de Ca2+ ≈ 1,5 veces mayor en el pico; contribuye a la saturación |
| T2 | Usé 0,176 mM de ATP también con 10 mM de EGTA; la tabla da 0,27 mM | Inhibición por EGTA de campo medio 0,24 en vez de ≈ 0,32 |
| T3 | La documentación de `calyx_p14` atribuía los valores a las tablas S1–S2 sin matices | Corregida sin cambiar valores |

El estudio E se publica tal como se ejecutó; estos errores son desviaciones
entre el registro y la fuente y se corregirán en un registro nuevo.

## Desviaciones declaradas

1. Las tres explicaciones alternativas y sus cifras (≈ 0,44, ≈ 0,48, ≈ 0,32)
   son cálculos de campo medio del revisor, no repetidos aquí.
2. Fuera de lo registrado, Q2 de ca200 difiere a medio paso con z = 2,1.

## Verificación local

Windows 11: 275 pruebas Rust y 84 Python, fmt y clippy limpios. CI de Linux en
el PR es la referencia.

## Prioridades para v0.25

Registro nuevo que separe las causas, cambiando un factor cada vez: (1) conjunto
corregido (0,35 pA en el pico, ATP 0,27 mM con EGTA); (2) geometría del racimo
con distancias por canal; (3) sensor de Kochubey 2009. Después, unir la
liberación a la postsinapsis y la plasticidad por Ca2+.
