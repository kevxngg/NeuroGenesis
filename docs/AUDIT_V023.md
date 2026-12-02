# Desarrollo y auditoría de v0.23.0

Base: main `046822f` (v0.22.0 más el programa de investigación). Objetivo de
la etapa 5: que la sinapsis tenga calcio y vesículas antes de derivar de ella
la plasticidad.

## Proceso

1. Revisión de fuentes primarias. Constantes del sensor leídas en los métodos
   originales de Lou et al. 2005; ecuaciones de la compuerta extraídas de
   Neishabouri y Faisal 2014; tampones y difusión de la tabla 1 de Reva et
   al. (arXiv:2004.04510). Las fuentes que bloquearon la descarga (Borst y
   Sakmann 1998, Naraghi y Neher 1997, Helmchen et al. 1997) se citan por
   fuentes secundarias abiertas; los valores sin fuente se declaran hipótesis.
2. TDD: 7 pruebas del terminal y 4 de la temperatura de la neurona escritas
   antes del código, vistas fallar y luego pasar.
3. Validador Python que reintegra cada brazo desde el voltaje exportado; 7
   pruebas con señales conocidas, datos corrompidos y reglas.
4. Registro C congelado (`0856ffc`) antes de ejecutar; resultado negativo.
5. Investigación de la anomalía (sin tocar reglas): la espiga de 6,3 °C satura
   el sensor. Exploración declarada y registro D congelado (`232d3c1`) con un
   único cambio, la temperatura de la neurona.
6. Revisión de código independiente y red-team que recalculó desde los CSV y
   reprodujo la neurona con un modelo propio.

## Resultados

Estudio C: C1 not_supported (pendiente 0,17), C2 supported, C3 not_supported,
C4 supported sin información. Estudio D: C1–C4 supported (pendiente 3,47;
BAPTA 0,09 %, EGTA 31 %; PPR 2,40 y 2,05; residual fijado 0,99), con las
predicciones registradas de C1 y C3 refutadas. Detalle y salvedades en
[PRESYNAPTIC.md](PRESYNAPTIC.md).

## Revisión de código

| # | Hallazgo | Corrección |
|---|---|---|
| R1 | El validador no comprobaba que cada brazo fuese lo que su nombre dice (Ca2+ externo, tampones, fijación del residual, medio paso) y la pendiente usaba valores fijos | Tabla `EXPECTED` registrada, comprobación de medio paso y pendiente desde los metadatos; prueba que primero falló |
| R2 | División por cero posible en la convergencia | Denominador protegido |

Sin errores en signos, unidades, balance de masa del tampón rápido, cinética
del sensor ni identidad byte a byte de la neurona por defecto.

## Red-team

Los números se reproducen y no hay errores de código ni de física. Correcciones
aceptadas tras verificarlas (la pendiente con cinco puntos, la PPR corregida por
agotamiento y la repetición a 20 °C las comprobé con el código real):

- D es un segundo intento tras el fallo de C: un solo cambio, justificado y
  registrado, pero dentro de una ventana estrecha de temperatura.
- La pendiente refleja la cooperatividad no saturada del sensor.
- La bajada de PPR a 2 mM se explica por agotamiento; la facilitación depende
  de parámetros hipotéticos y el residual tras una espiga es alto.
- El bloqueo de EGTA no indica nanodominio según el criterio habitual.
- El validador comprueba el código, no el modelo.

## Desviaciones declaradas

1. El registro D se diseñó después de ver C y una exploración no registrada
   (espiga comprimida en el tiempo); ambas se declaran en el propio registro.
2. La revisión de código añadió comprobaciones al validador después de los
   estudios; no cambian ningún resultado (revalidados C y D).
3. Algunos valores de sensibilidad (10 canales en el botón, un canal en el
   grupo, 40 nm, 30 °C, corriente cinco veces menor) proceden del revisor y no
   se repitieron aquí.

## Verificación local

Windows 11: 269 pruebas Rust y 79 Python, `cargo fmt --check` y
`clippy -D warnings` limpios. El estudio C se reproduce byte a byte tras añadir
la opción de temperatura. CI de Linux en el PR es la referencia.

## Prioridades para v0.24

1. Tampón endógeno rápido y canales estocásticos en el nanodominio; reevaluar
   EGTA (U-2026-009).
2. Neurona con conductancias corregidas por temperatura, para salir de la
   ventana estrecha (U-2026-008).
3. Unir la liberación a la conductancia postsináptica.
4. Receptor NMDA, Ca2+ en la espina y plasticidad de Graupner-Brunel, con la
   prueba de Inglebert et al. 2020.
