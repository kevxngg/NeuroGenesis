# Auditoría de v0.16.0 y v0.17.0 (realizada para v0.18.0)

Alcance: v0.15.0..main (6a40a76), incluida la implementación original de
actividad repetida (v0.16, e436117) y la bomba reversible con clausura basal
(v0.17, 0a174d1). Se leyeron código, pruebas, validadores, registros previos,
informes y workflow, y se reprodujo la línea base antes de editar.

## Línea base reproducida

Windows local, Rust 1.100.1: `cargo fmt --check`, `cargo clippy --all-targets
-- -D warnings`, 206 pruebas Rust en release (`--lib --tests`) y 26 Python
aprobadas. `repeated_activity` y `repeated_activity --basal` con sus validadores
reproducen exactamente las cifras publicadas: recuperación basal Na_i 1,3590 %
y K_o 3,2695 %, criterio principal v0.17 no cumplido, convergencia aprobada.
Cada trayectoria de 2 s cuesta unos 17,6 s de cálculo.

## Hallazgos

| # | Gravedad | Tipo | Hallazgo |
|---|---|---|---|
| A1 | Alta | Interpretación omitida | El O2 se agota dentro de la ventana de 2 s y el ATP ya cae |
| A2 | Alta | Defecto de calibración | La clausura de Cl crea ~180 mM de exceso aniónico extracelular |
| A3 | Media | Diseño de criterio | La ventana de 2 s no puede discriminar recuperaciones con tau de decenas de s |
| A4 | Baja | Documentación | Cabecera de ROADMAP desactualizada (v0.15.0) |
| A5 | Alta | Estructura del modelo | Sin vía de H+ citosol-IMS: el IMS se alcaliniza, PiC se detiene y cae el Pi matricial |

**A1. Agotamiento de O2 no informado.** Ubicación: trayectorias de
`examples/repeated_activity.rs` (fixture `examples/support/activity_model.rs`).
Evidencia reproducible en la columna `O2` de los CSV: referencia v0.16 de 0,2 a
1,04e-5 mM en 2 s; basal v0.17 de 0,2 a 0,0054 mM; `healthy_unbalanced` a
0,0018 mM. El ATP de la referencia alcanza 1,15 mM hacia 1 s y baja a 0,83 mM a
2 s; en `basal_healthy` pasa de 1,99 mM (1 s) a 1,94 mM (2 s). La LDH está
desactivada (lactato cero), así que sin O2 no hay regeneración anaerobia de NAD.
Ni REPEATED_ACTIVITY.md ni BASAL_PUMP.md lo mencionan; las fracciones de
recuperación se midieron mientras el suministro respiratorio colapsaba. No es
un error de código: la célula está cerrada con 0,2 fmol de O2 y consume ~0,1 mM/s.
Efecto: la recuperación registrada en ambas versiones no puede atribuirse sólo a
la bomba ni a la clausura basal. Corrección: borde de O2/glucosa (v0.18).

**A2. Electroneutralidad extracelular en la clausura basal.** Ubicación:
`calibrate_basal` en `src/pump_thermodynamics.rs`. Para E_Cl=Vm se elevaba el Cl
extracelular de 381,4 a 594,7 mM, con Na_o 398,6 y K_o 16,3 mM: cationes menos
aniones permeables pasan de +33,6 mM a -179,8 mM. Un exceso aniónico así exige
cationes impermeables extracelulares que la fisiología no tiene. El informe v0.17
lo trató como cambio de inventario, no como violación de electroneutralidad.
Reproducción y prueba: `tests/chloride_closure.rs`. Corrección: nueva opción
`ChlorideClosure::Intracellular` en `calibrate_basal_with`, que conserva la
composición extracelular y baja Cl_i de 40 a 25,65 mM (el déficit intracelular
se asigna a aniones impermeables, que sí existen). `calibrate_basal` mantiene el
comportamiento v0.17 para reproducir sus resultados. Na/K, capacidad y
conductancia de fondo no cambian.

**A3. Capacidad de discriminación del criterio v0.17.** Con K_Na=10 mM y
Na_i=50 mM la bomba está casi saturada: d ln J/d Na_i ≈ 3·K/(Na(Na+K)) = 0,01
por mM. Linealizando la bomba y la entrada pasiva de Na resulta una tau de
recuperación del orden de 50-150 s, por lo que en 1,65 s sólo puede eliminarse
un 1-3 %, como se observó. Comparar fracciones a 2 s entre condiciones con
cargas iniciales distintas tiene poca potencia para la hipótesis registrada.
No se reinterpreta el resultado v0.17; se diseña un estudio de 10 s registrado.

**A4.** `docs/ROADMAP.md` seguía titulando su estado "después de v0.15.0".

**A5. Compartimento intermembrana cerrado a protones.** Encontrado al
investigar por qué el ATP cae aun con O2 suministrado (ver
[SUBSTRATE_SUPPLY.md](SUBSTRATE_SUPPLY.md)). En la trayectoria publicada de
v0.17 a 2 s, el H+ libre del IMS ya cayó de 1e-4 a 2,7e-7 mol/m³ (pH ~9,6), el
Pi matricial de 0,02 a 4,5e-4 mM y el NAD citosólico de 0,5 a 0,057 mM. La
hidrólisis de ATP libera H+ en el citosol y la síntesis los toma del lado
mitocondrial, sin vía de retorno entre citosol e IMS (la membrana externa/VDAC
los equilibra en la célula real). PiC (Pi + 2 H+ del IMS) se queda sin fuerza
y sintasa y TCA se detienen; psi sube a valores no fisiológicos (>300 mV).
No es un error de implementación respecto al diseño de v0.8-v0.9, sino una vía
física omitida; no se informó en v0.16-v0.17. Corregirla cambia los balances de
tres reservas de protones y de carga, por lo que se deja como primera prioridad
registrada para la siguiente versión y no se mezcla con el estudio v0.18.

## Verificado sin errores

- Estequiometría 3 Na / 2 K / 1 ATP + H2O -> ADP + Pi + H+ en `pools_at`,
  con flujo firmado sólo en el modo reversible; carga del ATP4- balanceada.
- Afinidad: u/v = exp(A/RT) con A = -G0 - RT ln Q - F(3ENa - 2EK - Vm);
  signo de Vm (interior - exterior) y trabajo de transporte correctos.
- Corrientes de fondo Na/K incluidas en inventarios, Nernst y dV/dt en cada
  etapa RK4; compuertas iniciales en estado estacionario.
- Clausura basal: Ip = I_K/2, gNa_bg = (-3Ip - I_Na)/(Vm-ENa), I_Cl=0.
- Ledgers de ATP/ADP/Pi/Na/K en Python y prueba de balance detallado
  (log(J+/J-) frente a A/RT con ENa exportado: un ENa erróneo se detectaría).
- Emparejamiento, protocolo de pulsos por índices enteros y convergencia.

## Aproximaciones declaradas que siguen pendientes

- La ATP sintasa usa una carga fija de 50 kJ/mol y una puerta sólo directa;
  ignora ATP/ADP/Pi de la matriz. No hay cierre termodinámico global.
- Referencia energética prescrita: ATP 0,8, ADP 1,22, Pi 4,22 mM da
  ΔG_ATP ≈ -42,2 kJ/mol a pH de referencia, frente a ~-55 a -60 kJ/mol citados
  para neuronas; con trabajo de bomba ~35,6 kJ/mol la afinidad basal es sólo
  ~6,6 kJ/mol. El ADP libre (1,22 mM) es alto para un citosol neuronal.
- G0' a 6,3 °C sin corrección entrópica, Mg ni actividades; HH de calamar con
  enzimas de otras especies, temperaturas y pH.
- Volumen extracelular igual al intracelular; sin glía, Ca, perfusión iónica.

## Validación de la corrección propia

El nuevo validador de Fick tenía una tolerancia absoluta que fallaba por
cancelación cerca del equilibrio (C_borde ≈ C_celda en t=0); lo detectó
`reference/test_supply.py` y se escaló al tamaño de G·C antes de usarlo.
