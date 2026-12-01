# Sintasa con potencial de fosforilación matricial real

## Pregunta
En el fixture nominal de v0.19 (vía H/K externa, borde O2/glucosa, bomba
reversible basal), ¿qué ocurre con el ATP de reposo, la recuperación iónica
tras el tren y el sentido del flujo de la sintasa cuando la carga fija de
50 kJ/mol se sustituye por el potencial de fosforilación real de la matriz,
calculado con la misma química del ATP que usa la bomba Na/K?

## Evidencia previa (datos v0.19 publicados, no de la intervención)
Reanálisis de la trayectoria `open_rest` de v0.19 con G0 = -30,5 kJ/mol:
ΔG_h matricial pasa de -43,5 kJ/mol (0,1 s) a -59,2 kJ/mol (10 s), con
ATP_m/ADP_m ≈ 4 y Pi_m ≈ 0,02 mM. La afinidad real de síntesis
A = ΔG_h + n F pmf (n = 8/3, pmf 0,225 V) es negativa desde ~1 s
(-4,2 a -1,3 kJ/mol), mientras la puerta de carga fija da +3,7 a +8,0 kJ/mol
y la sintasa sigue sintetizando. Con G0 = -27,9 kJ/mol la afinidad final sería
+1,3 kJ/mol: el signo depende de la incertidumbre en G0. La bomba de la misma
célula ya usa ΔG real: el modelo v0.19 trata el ATP con dos energías distintas.

## Fuentes
- Watt et al. 2010, PNAS 107:16823, doi:10.1073/pnas.1011099107: anillo c8
  bovino, 8 H+ por 3 ATP (n = 8/3) para el motor; transporte aparte.
- Alberty y Goldberg 1992, Biochemistry 31:10610, doi:10.1021/bi00158a025:
  convención transformada a 298,15 K, pH 7, pMg 3, I = 0,25 M.
- Rosing y Slater 1972, doi:10.1016/0005-2728(72)90116-8: dependencia
  ambiental de la hidrólisis de ATP (G0 condicional ya usado en v0.17).
- Beard 2005, PLoS Comput Biol 1:e36, doi:10.1371/journal.pcbi.0010036:
  precedente de sintasa reversible con psi en un modelo de fosforilación.

## Alcance
Sólo cambia la sintasa. Respiración (puerta directa, energías fijas), PiC,
ANT, AGC, bomba, lanzaderas, LDH (desactivada), geometría y borde no cambian.
Unidad: trayectoria determinista; sin p-valores. No es validación fisiológica
ni cierre termodinámico global.
