# Registro: sintasa reversible con potencial matricial real (v0.20)

Congelado por el primer commit individual de este archivo; no se edita después.
Pregunta: ../questions/2026-12-02-reversible-synthase.md.
Diseño: ../../superpowers/specs/2026-12-02-reversible-synthase-design.md.
Plan: ../../superpowers/plans/2026-12-02-reversible-synthase.md.
Unidad: trayectoria determinista; sin réplicas, p-valores ni correcciones.

## Fixture y protocolo fijos

Fixture nominal `open` de v0.19 en todos los brazos: `supplied_icl` v0.18
(bomba reversible basal, Cl intracelular, borde O2 0,2 mM y glucosa 1 mM),
vía H/K externa nominal y K_IMS inicial. 10 s, RK4 dt = 2,5 µs, muestras cada
1 ms; cinco pulsos de 0,2 A/m² y 1 ms a 100/150/200/250/300 ms.

Condiciones (reposo/tren cada una; 12 trayectorias):
- fixed: sintasa de carga fija 50 kJ/mol (idéntica a v0.19 `open`).
- reversible: ley acotada, G0 = -30,5 kJ/mol (misma que la bomba).
- rev_g0_weak: reversible con G0 = -27,9 kJ/mol.
- rev_g0_strong: reversible con G0 = -33,5 kJ/mol.
- rev_no_o2: reversible con borde O2 = 0 (sumidero; mismo O2 inicial).
- reversible a dt = 1,25 µs (pareja de convergencia).
Escalas: K_D = K_P = K_T = 0,1 mol/m³, K_H = H_ref = 1e-4 mol/m³; n = 8/3;
V = 5e-15 mol/s. Nada más cambia entre brazos.

## Decisión exacta

delta(t) = tren - reposo emparejado; endpoints 0,35 s y 10 s.

Primario (brazo reversible):
- C1: ATP_rest(10 s) >= 0,5 · max_t ATP_rest(t) en [0, 10] s.
- C2: para Na_i y K_o, |delta(10 s)| < |delta(0,35 s)|, con carga a 0,35 s
  > 1e-24 mol.
Estado: supported si C1 y C2; not_supported si un componente medido falla;
indeterminate si falta un endpoint; unverified_convergence si reversible
frente a reversible_half supera |dVm| máx 0,2 mV o diferencia normalizada
0,1 % en pools químicos, iónicos y K_IMS (suelo 1e-24 mol).

Secundario registrado:
- H1 (direccional, del reanálisis de v0.19): ATP_rest(10 s) reversible <
  fixed. Refuta: ATP igual o mayor.
- M: en rev_no_o2 reposo existe alguna muestra con tasa de sintasa < 0
  (hidrólisis acoplada a bombeo de H+). Refuta: nunca negativa.
- T: auditoría de la fracción de muestras en que cada brazo gira contra su
  afinidad real calculada con G0 = -30,5 kJ/mol. Predicción: > 0 en fixed;
  0 en reversible (y J·A >= 0 en todas sus muestras, exigido por el validador).

Predicciones: C1 incierta; C2 apoyada; H1 apoyada; M apoyada; T como arriba.
El brazo fixed no se reinterpreta: es el control histórico.

## Descriptivo

Por brazo: ATP_m, ADP_m, Pi_m, pH de los tres compartimentos, psi, pmf,
afinidad de síntesis final, ATP sintetizado acumulado, K_IMS, NAD_c, f10,
tau efectiva, ciclos de bomba, deriva de reposo y retorno absoluto. Las dos
sensibilidades de G0 se describen sin elegir la «mejor». Todo lo no listado
es exploratorio.

## Viabilidad y desviaciones

Pruebas unitarias e integración del modo reversible en Linux CI; corrida de
viabilidad de 0,05 s (anterior al primer pulso) sólo para coste y ejecución.
Un paso rechazado se registra como resultado y deja el brazo incompleto.
No se cambian parámetros, umbrales ni duración por los resultados.
