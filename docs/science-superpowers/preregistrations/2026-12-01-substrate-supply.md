# Registro: suministro de O2/glucosa y recuperación a 10 s

Congelado por el primer commit de este archivo; no se edita después.
Pregunta: ../questions/2026-12-01-substrate-supply.md.
Plan: ../../superpowers/plans/2026-12-01-substrate-supply.md.

Unidad: trayectoria determinista; sin réplicas, p-valores ni correcciones.
Fixture: `basal_healthy` v0.17 (bomba reversible, clausura basal, ATP 0,8 mM)
sin cambiar capacidades ni parámetros cinéticos. Protocolo v0.16: cinco pulsos
de 0,2 A/m², 1 ms, cada 50 ms desde 100 ms. Duración 10 s, dt 2,5 µs, muestras
cada 1 ms. Pareja `supplied` repetida a dt 1,25 µs.

Condiciones (reposo/tren cada una, 12 trayectorias):
- closed: célula cerrada v0.17 (cloruro extracelular).
- supplied: borde O2 0,2 mM y glucosa 1 mM; G_O2 = D_O2(T) A/L,
  G_glc = 0,2 D_glc(T)/1,6² A/L, A=1e-9 m², L=15 µm, D a 279,45 K por
  Stokes-Einstein desde 2,10e-9 y 6,73e-10 m²/s.
- supplied_icl: supplied con clausura de Cl intracelular (Na/K idénticos).
- supplied_no_o2: supplied con borde O2 = 0.
- supplied_low_o2: supplied con G_O2 x0,01 (sensibilidad a D_O2 no verificado).

Delta(t) = tren - reposo emparejado, en t_stop=0,35 s, 2 s y 10 s.
f10 = 1 - |delta(10 s)| / |delta(0,35 s)|, sólo si |delta(0,35 s)| > 1e-24 mol.

P1 (suministro de ATP): en supplied_rest, ATP(10 s) >= 0,5 * max ATP en
[0,10] s, y ATP(10 s) de supplied_rest > ATP(10 s) de closed_rest.
P2 (recuperación): en supplied, para Na_i y K_o,
|delta(10 s)| < |delta(2 s)| < |delta(0,35 s)|, y f10(supplied) > f10(closed).
Si closed no completa 10 s, el componente que lo usa queda indeterminado.
Estado: supported si todos los componentes se cumplen; not_supported si alguno
falla; indeterminate si alguno no se puede evaluar; unverified_convergence si
supplied frente a supplied_half supera |dVm| máx 0,2 mV o diferencia normalizada
de pools 0,1 % (suelo 1e-24 mol) en cualquier muestra común.

Predicción: P1 y P2 apoyados. La linealización de la bomba (K_Na 10 mM, Na_i 50 mM)
y de la entrada pasiva sugiere tau de recuperación de ~50-150 s, es decir
f10 aproximado de 5-20 %; esa magnitud es una expectativa, no un criterio.
Resultado que refutaría: ATP en declive en supplied, o desviaciones que no
disminuyen entre 2 y 10 s pese al suministro.

Secundario (descriptivo): supplied_icl frente a supplied (deriva, f10, Cl);
supplied_no_o2 y supplied_low_o2 (dependencia de O2 y de G_O2); deriva máxima
de Na_i/K_o en reposo; ENa, EK, ciclos de bomba, O2/glucosa importados; tau
efectivo -(9,65 s)/ln(|delta10|/|delta0,35|) frente a la linealización.
Exploratorio todo lo demás. Un fallo de ejecución es un resultado registrado.

Desviaciones declaradas antes del congelado: se observó una corrida de viabilidad
de 0,05 s, anterior al primer pulso, sólo para medir coste y ejecución.
No se cambiarán parámetros, umbrales ni duración por los resultados.
