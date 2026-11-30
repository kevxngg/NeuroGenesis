# Reciclaje de ATP conectado a la membrana (v0.6.0)

Extensión v0.7.0: [FUEL_METABOLISM.md](FUEL_METABOLISM.md) añade glucólisis y
respiración efectivas. Pueden operar junto a esta quinasa; las ecuaciones
siguientes describen el reciclaje aislado de las nuevas fuentes de ATP.

La primera vía de regeneración implementada es la **adenilatoquinasa**:

```text
2 ADP3- <=> ATP4- + AMP2-
```

Se redistribuyen los fosfatos de nucleótidos existentes. El ATP resultante
puede alimentar la bomba Na/K en el mismo integrador que canales, gradientes
y voltaje. No se añade ATP mediante una fuente constante sin reactivos.
La capacidad es finita; esta vía no equivale a glucólisis ni a respiración
mitocondrial y no aporta combustible al sistema cerrado.

## Especies y balances

Rhea 12976 proporciona la reacción y sus estados de protonación. Se usan:

| Especie | Fórmula | Carga |
|---|---|---:|
| ATP | C10H12N5O13P3 | -4 |
| ADP | C10H12N5O10P2 | -3 |
| AMP | C10H12N5O7P | -2 |

`regeneration::balanced_reaction()` construye la ecuación con `chemistry`, que
comprueba cada núcleo e isótopo y la carga eléctrica. La reacción no consume
Pi, agua ni protones con esta convención explícita; la hidrólisis por la bomba
mantiene sus productos anteriores.

## Cinética e interfaz

`AdenylateKinase` usa una ley reversible de acción de masas:

```text
v_AK = V_i * k * (c_ADP^2 - c_ATP*c_AMP/K)
K = c_ATP*c_AMP/c_ADP^2 en equilibrio
```

Cantidades en mol, concentraciones en mol/m³, volumen en m³ y k en m³/(mol s).
La tasa v_AK es mol/s. Un signo positivo produce ATP y AMP; un signo negativo
los consume para formar dos ADP. El equilibrio se obtiene sin recortar la tasa
ni permitir recursos negativos. Los parámetros son configurables; k=100 y
K=1 del experimento son valores ilustrativos, sin ajuste a datos a 6,3 °C.

`CoupledNeuron::new_with_regeneration(parameters, geometry, initial, kinase,
initial_amp_mol)` habilita la vía. El constructor anterior `new(...)` mantiene
la regeneración desactivada y AMP inicial cero para preservar los experimentos
de v0.5.0. No se modifica el inventario `MolarPools` existente: AMP se expone
por separado en `Snapshot`.

El estado integrado contiene nueve variables: V,m,h,n, tres flujos salientes
acumulados, ciclos de bomba y extensión neta de adenilatoquinasa. La extensión
de bomba es no negativa; la extensión de quinasa puede ser negativa porque la
reacción es reversible. Ambas tasas se recalculan en todas las etapas de RK4.

## Conexión con la demanda de ATP

Si P son los moles acumulados de ciclos de bomba y R la extensión de quinasa:

```text
ATP = ATP0 - P + R
ADP = ADP0 + P - 2R
AMP = AMP0 + R
Pi  = Pi0 + P
H2O = H2O0 - P
H+  = H+0 + P
```

La bomba sigue transportando 3 Na hacia fuera y 2 K hacia dentro por ATP
hidrolizado. La nueva disponibilidad de ATP modula su saturación; el transporte
cambia las concentraciones y los potenciales de Nernst y contribuye al voltaje.
La quinasa actúa dentro del compartimento y conserva carga, por lo que no se
inventa una corriente transmembrana asociada a ella.

Se conservan ATP+ADP+AMP y el presupuesto de fósforo
3ATP+2ADP+AMP+Pi. La carga química incorpora -2AMP, además de ATP, ADP, Pi y
protones. El residual capacitivo anterior sigue siendo válido: sólo canales,
bomba y electrodo transfieren carga a través de la membrana.

La carga energética adenilada es (ATP+0,5ADP)/(ATP+ADP+AMP), sin unidades.
La quinasa sola la conserva; cada mol de hidrólisis por la bomba reduce su
numerador en 0,5 mol. Por tanto P <= 2ATP0+ADP0 en este sistema cerrado.
Este indicador no es energía libre en julios ni demuestra por sí solo la
viabilidad termodinámica de la bomba. Con inventario total cero no está definido.

## Experimentos reproducibles

```sh
cargo test --all-targets
cargo run --example regeneration -- output/regeneration
python reference/validate_regeneration.py output/regeneration
```

Los seis controles son:

1. Regeneración activa desde ATP cero, ADP disponible y membrana con canales.
2. La misma condición con quinasa desactivada.
3. Quinasa aislada de canales y bomba, que alcanza su equilibrio.
4. Reacción inversa desde ATP+AMP y ADP cero.
5. Ausencia de todos los nucleótidos: no aparece ATP ni corriente de bomba.
6. Reserva pequeña de ADP, que termina limitando la corriente aunque la
   regeneración siga habilitada.

El validador Python usa los CSV generados por Rust y reconstruye los balances
de ATP, ADP, AMP, fosfato, agua, protones, iones y carga capacitiva. Recalcula
la tasa reversible y comprueba el límite de reserva. No toma el residual
interno del motor como prueba independiente. Las nueve pruebas Rust nuevas
incluyen además convergencia al reducir el paso y fallos sin cambios de estado.

En el ejemplo activo, a 50 ms quedan aproximadamente 6,659923e-16 mol de ATP
y la bomba alcanza 2,540783e-3 A/m². Sin regeneración y con ATP inicial cero,
la bomba permanece detenida. Son experimentos sintéticos, no una calibración
de metabolismo neuronal.

## Alcance siguiente

La producción agregada desde combustible y oxígeno está implementada en v0.7.0.
Faltan enzimas individuales, complejos respiratorios, gradiente mitocondrial, transporte de nucleótidos,
complejos con Mg y regulación enzimática. Se mantiene la temperatura del HH
de referencia a 6,3 °C. Los pasos demasiado grandes para la cinética elegida
devuelven error sin recortar inventarios; no hay paso temporal adaptativo.

Fuentes consultadas el 2026-11-30:

- Rhea, reacción y especies: https://www.rhea-db.org/rhea/12976
- ADP Regulates Movements of Mitochondria in Neurons:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC1831680/

Las fuentes respaldan la reacción y su papel en el equilibrio de nucleótidos;
la ley cinética y los parámetros elegidos aquí son una aproximación propia,
no una reproducción del protocolo o los resultados del artículo.
