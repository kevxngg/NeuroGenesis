# Enmienda de verificación numérica, antes de resultados finales v0.19

El registro original (5968b0c) permanece intacto. La revisión independiente
con datos construidos y prefijos de 10 ms encontró defectos en el validador
nuevo. No se han examinado endpoints de la intervención a 10 s ni el informe
del CI 46583414801 al escribir esta enmienda. No cambian condiciones,
parámetros físicos, duración, pasos, hipótesis ni umbrales primarios.

1. Estado inicial excluye tasas, que legítimamente dependen de frontera/G;
   se congelan todos los inventarios y compuertas además de parámetros/pump.
   La instantánea inicial procede del fixture v0.18 sin cambios, inicializado
   con G=0 y regresión de compatibilidad; no es un CSV histórico archivado.
2. Carga observada <=1e-24 mol es fallo medido de P2 incluso si falta delta10.
   Endpoint no observado es indeterminado. Una refinación truncada no puede
   dar supported a 10 s aunque su prefijo tenga discrepancia numérica cero.
3. La cuadratura trapezoidal de Fick a 1 ms no resuelve el arranque dentro del
   primer bin. La tolerancia heredada, escalada al total de la trayectoria,
   rechazaba prefijos válidos antes de guardar el resultado (demostrado con
   j=k t² e integral k t³/3, y con el prefijo ya usado sólo para smoke).
   El estudio nuevo añade una estimación explícita de resolución:
   suma(dt |J_b-J_a|/2), más los términos heredados 1% del acumulado,
   1e-4 de la extensión máxima y 1e-30 mol. La cota de variación es válida
   con tasa monótona dentro de cada bin; oscilaciones ocultas no se certifican.
   Se publica la estimación junto al integral, sin alterar estados o tasas.
   Las identidades estequiométricas y leyes de Fick en cada muestra se
   verifican separadamente. Una extensión constante reducida a la mitad
   sigue siendo rechazada por tests. La validación v0.18 conserva su regla.

La parte de estimación de resolución se incorpora antes de analizar resultados
finales y se distingue de una demostración exacta del integral continuo. Si un
resultado final exige otro cambio, declararlo exploratorio y no reescribir ni
este documento ni el registro original.
