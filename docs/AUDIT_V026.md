# Desarrollo y auditoría de v0.26.0

Base: main `5f032ab` (v0.25.0).

## Proceso

1. Anomalía U-2026-013: leí la simulación del revisor como dato y localicé la
   diferencia de especificación (Ca2+ residual fijado). Prueba exploratoria
   con el código real: fijar el residual da 0,496 frente a 0,499 del revisor.
   Resuelta sin cambiar código; registrada en DISCOVERIES.
2. Experimento y validador del estudio G (rejilla de 4 × 4, 2000 semillas,
   residual libre o fijado); pruebas de las reglas y del intervalo emparejado.
3. Registro G congelado (`9617a92`) con las exploraciones previas declaradas.
4. Red-team con verificación en la fuente.

## Resultados

G1 y G2 supported (0,650 y 0,649), G3 verdadero (0,580 con residual fijado),
G4 not_supported (Q1 0,031). Predicciones registradas cumplidas.

## Correcciones del red-team aceptadas (verificadas en la fuente)

| # | Hallazgo | Cambio |
|---|---|---|
| X1 | El medido es 0,56 ± 0,05 (n = 13); la ventana registrada es unas tres veces más ancha y la posición del sensor se eligió tras explorar | «Compatible con», no «reproduce» |
| X2 | Pv 0,19 es del cáliz entero; Nakamura necesita ≈ 26 canales por racimo para alcanzarla | Se retira «6 veces menos» |
| X3 | El tampón fijo dinámico bajaría la liberación, no la subiría | Retirado de las causas candidatas |
| X4 | Los canales abren con cinética HH (≈ 0,22) y no con 0,175 fijo; sensor en una sola posición; control sin 0,1 mM de EGTA | Declarado como salvedad |

## Desviaciones declaradas

La convergencia temporal no se repitió (mismo integrador que F, donde se aprobó).

## Verificación local

Windows 11: 279 pruebas Rust y 89 Python, fmt y clippy limpios.

## Prioridades para v0.27

Con el efecto del EGTA ya compatible, cerrar aquí la etapa presináptica
detallada y pasar a unir la liberación a la conductancia postsináptica
(receptores) y a la plasticidad derivada del Ca2+ (NMDA, Graupner-Brunel,
prueba de Inglebert et al. 2020). La probabilidad de liberación queda como
pendiente documentado.
