# Registro: flujos basales y Na/K reversible

Pregunta: ¿una clausura basal condicionada por balances ion-específicos, con una
bomba que respete ATP/ADP/Pi/H y trabajo 3Na/2K, reduce la deriva y mejora la
recuperación frente a una referencia energética equivalente sin clausura?
Unidad: trayectoria determinista; no réplicas biológicas ni p-valores.

Antes de observar las nuevas trayectorias se fijan seis condiciones, cada una
reposo/tren: legacy v0.16; thermo_low (misma célula, bomba reversible);
healthy_unbalanced (ATP 0,8, ADP 1,22, Pi 4,22 mM, mismo total adenilato y P);
basal_healthy (misma energía, clausura mínima no negativa); basal_no_oxygen;
basal_half (pareja basal_healthy a mitad de paso). Duración 2 s, dt 2,5 µs o
1,25 µs; muestreo 0,5 ms; cinco pulsos 0,2 A/m² de 1 ms desde 100 ms cada 50 ms.
No reajustar parámetros ni extender el horizonte por los resultados.

Clausura: conservar canales HH, usar Ip=IK_HH/2, gK_background=0 (miembro mínimo
de una familia no identificada); gNa_background=(-3Ip-INa_HH)/(Vm-ENa),
ECl=Vm en el estado de referencia. Ajustar sólo capacidad reversible al Ip
requerido en ese estado. Rechazar capacidad no positiva/afinidad no favorable
y conductancias negativas. No restauraciones durante integración.

H1: basal_healthy tiene menor máxima deriva Na_i/K_o en reposo que
healthy_unbalanced, y ambas fracciones 1-|delta(2s)|/|delta(350ms)| son mayores.
Reportar cada componente y H0 si cualquiera falla; indeterminado bajo 1e-24 mol.
Convergencia: max diferencia Vm <0,2 mV y pools normalizados <0,1% con suelo
1e-24 mol. Verificar química, carga, ciclos firmados, afinidad y disipación.

G0'=-30,5 kJ/mol a pH de referencia 7 es una hipótesis condicional de modelado,
no una medida a 6,3°C; Mg/actividades/entropía térmica no están identificados.
Ensayos analíticos de sensibilidad -27,9/-33,5 kJ/mol; no seleccionar uno por
mejor recuperación. Los nuevos datos son extrapolaciones, no validación humana.
