# Acoplamiento de iones, ATP y membrana (v0.5.0)

Extensión v0.6.0: `new_with_regeneration` añade adenilatoquinasa reversible y
AMP al integrador; véase [ATP_REGENERATION.md](ATP_REGENERATION.md). Las
ecuaciones y cinco controles siguientes mantienen la regeneración desactivada.
Con la nueva vía, dATP/dt suma v_AK, dADP/dt resta 2v_AK y dAMP/dt suma v_AK.

Extensión v0.7.0: `new_with_bioenergetics` conecta producción desde combustible,
oxígeno y cofactores con los mismos inventarios y corrientes; incluye tampón
finito de protones. Véase [FUEL_METABOLISM.md](FUEL_METABOLISM.md).

`coupled::CoupledNeuron` integra conjuntamente voltaje, compuertas HH, flujos
de Na/K/Cl y extensión de la bomba. Los inventarios son cantidades continuas
en moles, como aproximación de campo medio. La bomba discreta de v0.4.1 se
conserva y ambos modelos comparten la estequiometría 3 Na / 2 K / 1 ATP.
`MolarPools::from_counts` convierte los inventarios discretos mediante Avogadro;
no se redondean continuamente flujos de canales a moléculas enteras.

## Convenciones y ecuaciones

Interfaz SI: s, V, mol, m³, m², F/m², S/m² y A/m². Voltaje interior menos
exterior; corrientes positivas salientes; Jp en ciclos mol/(m² s).
Se fijan temperatura y tasas HH a 279,45 K (6,3 °C). Los volúmenes y área son
constantes y explícitos. No se aplican tasas de calamar a 37 °C.

En cada etapa de RK4 se reconstruyen los inventarios y se calculan:

```text
E_ion = R*T/(z*F) * ln(c_exterior / c_interior)
I_Na  = gNa*m^3*h*(V-E_Na)
I_K   = gK*n^4*(V-E_K)
I_Cl  = gCl*(V-E_Cl)
I_p   = F*Jp
C*dV/dt = I_inyectada - I_Na - I_K - I_Cl - I_p

dNa_i/dt = -A*(I_Na/F + 3*Jp)
dK_i/dt  = -A*(I_K/F - 2*Jp)
dCl_i/dt =  A*I_Cl/F
dATP/dt = dH2O/dt = -A*Jp
dADP/dt = dPi/dt = dH+/dt = A*Jp
```

La corriente de fuga se asigna explícitamente a Cl en este modelo. El HH
original mantiene su fuga genérica y potenciales fijos como control separado.
Los canales, la bomba y el voltaje usan los mismos flujos integrados: no se
actualizan concentraciones con una segunda estimación independiente de corriente.

Los inventarios exteriores se reconstruyen con el transporte opuesto. Se
integran extensiones acumuladas y se derivan ATP, ADP, Pi, agua y protones de
una única extensión de hidrólisis. Esto conserva totales y evita presupuestos
incompatibles por actualizar cada variable con algoritmos distintos.

## Ley de bomba y presupuesto

La primera cinética es una aproximación fenomenológica hacia adelante:

```text
Jp = Jmax * s(Na_i,KNa)^3 * s(K_o,KK)^2 * s(ATP,KATP) * s(H2O,KH2O)
s(c,K) = c/(c+K)
```

Las concentraciones son mol/m³. Jmax y las constantes de semisaturación son
configurables y los valores por defecto son ilustrativos, no un ajuste
experimental. ATP o agua cero producen flujo cero; el consumo reduce la tasa
continuamente. La saturación de agua es un cierre numérico explícito para una
reserva finita, no una ley enzimática medida.

La ley no incluye energía libre de hidrólisis, dependencia termodinámica del
voltaje, reversión de la bomba ni síntesis de ATP. Tener ATP permite esta
aproximación de flujo hacia adelante; no certifica que una dirección sea
termodinámicamente viable para gradientes arbitrarios.

## Consistencia eléctrica

Por ciclo se exporta una carga positiva neta. Si X_Na, X_K y X_Cl son los
flujos salientes acumulados por canales y Xi la extensión de bomba:

```text
C*A*(V-V0) = Q_electrodo - F*(X_Na + X_K - X_Cl + Xi)
```

El electrodo es una fuente externa de carga declarada; no se finge que una
inyección eléctrica sea una reacción química interna. La relación comprueba
cambios respecto del estado inicial. El modelo no determina la carga absoluta
inicial ni declara electroneutralidad: contracargas de fondo y la carga inicial
del condensador quedan implícitas en esa referencia.

Cada etapa y resultado debe conservar concentraciones iónicas positivas y
metabolitos no negativos. No se recortan valores ni se fabrican recursos.
Un paso no resoluble devuelve error y revierte todo, incluido reloj y carga
inyectada. El límite es dt <=10 microsegundos; parámetros extremos pueden
necesitar pasos menores. No hay adaptación automática del paso.

## Experimentos y verificación

```sh
cargo test --all-targets
cargo run --example coupled -- output/coupled
python reference/validate_coupled.py output/coupled
```

Los CSV incluyen cinco controles: bomba activa, bloqueada, sin ATP, bomba
aislada y ATP limitado. Las concentraciones iniciales son sintéticas: sus
razones reproducen los potenciales del HH de referencia a 6,3 °C; no son datos
de una neurona humana. El validador Python lee los inventarios reales de Rust,
recalcula Nernst y comprueba carga capacitiva desde composición química,
balances de recursos y controles. No depende del residual interno de Rust.
También integra corrientes por trapecios como comprobación numérica adicional.

Las ocho pruebas nuevas cubren presupuestos, corriente electrogénica, ausencia
de ATP/agua, agotamiento de recursos, límite de reservorios grandes, convergencia
al reducir dt y reversión completa ante fallos.

El ejemplo activo da un pico de aproximadamente 39,148 mV. Al final de 30 ms
consume aproximadamente 1,105168e-18 mol de ATP. Los controles sin ATP y bomba
bloqueada coinciden en su trayectoria de voltaje. Estos resultados comprueban
las intervenciones en este experimento, no calibran una célula biológica.

## Alcance e investigación pendiente

El acoplamiento neuronal sigue siendo de un compartimento excitable. No se ha integrado a `Circuit` ni se
añaden morfología, glía, volumen dinámico, osmolaridad, regulación completa del pH, MgATP,
complejos respiratorios individuales ni transporte de todos los metabolitos mitocondriales.
La extensión v0.7.0 produce ATP por rutas agregadas y añade un tampón finito.
Desde v0.8.0, `new_with_mitochondria` permite un gradiente protón-motriz,
un segundo capacitor interno, ATP sintasa y fuga, con 16 variables en RK4.
La transferencia de H+ interna conserva la carga global sin introducir una
corriente plasmática directa; el efecto neuronal pasa por el suministro de ATP.
Ecuaciones, compartimentos efectivos y límites en [MITOCHONDRIA.md](MITOCHONDRIA.md).
Desde v0.9.0, `new_with_transport` añade ANT/PiC reversibles e inventarios
matriciales separados de ATP/ADP/Pi, agua y H+. Sus 18 variables conectan síntesis
matricial con exportación al citosol y consumo por la bomba. Ver
[MITOCHONDRIAL_TRANSPORT.md](MITOCHONDRIAL_TRANSPORT.md).
Los protones se contabilizan, pero todavía
no modulan directamente canales o bomba. Los otros modelos y ejemplos siguen disponibles.

Referencias de ecuaciones y estequiometría:

- Hübel, Schöll y Dahlem (2014), extensión HH con concentraciones dinámicas:
  https://doi.org/10.1371/journal.pcbi.1003551
- Hodgkin y Huxley (1952), membrana excitable:
  https://doi.org/10.1113/jphysiol.1952.sp004764
- Rhea, transporte y consumo de ATP: https://www.rhea-db.org/rhea/18354

Se usa el formalismo de conservación y concentraciones dinámicas; este código
no reproduce íntegramente el modelo ni los resultados del artículo de Hübel.
