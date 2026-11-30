# Primera interfaz de metabolismo y transporte activo (v0.4.1)

`metabolism::SodiumPotassiumPump` enlaza el inventario químico con el transporte
de iones. Trabaja con cantidades enteras de moléculas y ciclos prescritos,
no con una velocidad calculada de la enzima.

Desde v0.5.0, `MolarPools` y `PumpKinetics` añaden una aproximación continua
con saturación por recursos. `coupled::CoupledNeuron` conecta esos inventarios
con corrientes y potenciales dinámicos en un integrador conjunto. Véase
[COUPLED_MEMBRANE.md](COUPLED_MEMBRANE.md); los límites que siguen describen
la interfaz discreta original, que se mantiene como control.

Desde v0.6.0, la extensión continua puede reciclar ATP por adenilatoquinasa
y contabilizar AMP con el mismo integrador. La vía se describe en
[ATP_REGENERATION.md](ATP_REGENERATION.md); en esa versión todavía no había respiración mitocondrial.

Desde v0.7.0 se añade producción de ATP por glucólisis y respiración efectivas,
con NAD/FAD, oxígeno y combustible explícitos; véase
[FUEL_METABOLISM.md](FUEL_METABOLISM.md). No incluye los complejos mitocondriales individuales.

## Reacción y conservación

Por ciclo se trasladan tres Na+ del interior al exterior, dos K+ en sentido
contrario y se consume un ATP y un agua. Se producen ADP, hidrogenofosfato y un
protón en el compartimento interno. La protonación declarada es:

ATP4- + H2O -> ADP3- + HPO4(2-) + H+.

Las fórmulas ATP C10H12N5O13P3 y ADP C10H12N5O10P2 corresponden a las especies
de Rhea. Se fijan isótopos H-1, C-12, N-14, O-16 y P-31 para el conteo.
`chemistry::Reaction` comprueba balance de cada núcleo y de carga para toda
la reacción, incluyendo los iones transportados. No se crean moléculas por
decrementar una variable genérica de energía.

## Interfaz

- `PumpPools`: Na/K por compartimento, ATP, ADP, fosfato, agua y protones.
- `cycle(n)`: aplica eventos si hay todos los reactivos; fallo sin cambios si
  faltan ATP, agua o iones, o si un producto desborda su contador.
- `PumpTransfer`: devuelve cantidades movidas y carga neta saliente n*e.
- `mean_outward_current_a_m2(dt, area)`: convierte transferencia a corriente
  media para un intervalo y área explícitos. No integra la membrana por sí sola.
- `ion_gradients(Vi, Vo)`: convierte conteos a mol/m³ mediante Avogadro y los
  enlaza con Nernst. Los volúmenes son fijos y deben ser positivos.

La demostración `cargo run --example pump` consume 20 ATP, se detiene al
agotarlos y muestra las concentraciones finales mediante sus potenciales de
Nernst. Las cantidades y volúmenes pequeños son un experimento de prueba,
no parámetros celulares ajustados.

## Límites pendientes

El modelo no incluye MgATP, tamponamiento, balance osmótico, contracargas,
volumen celular dinámico ni electroneutralidad inicial del compartimento.
No determina afinidad termodinámica, reversión de la bomba, tasa de ciclos,
conformaciones de proteína o regeneración de ATP. No está acoplado en un
integrador único a los flujos de canales HH. Esos mecanismos requieren otra
etapa; el presupuesto y la conservación existentes los restringirán.

## Fuentes

Consultadas el 2026-11-30:

- Rhea, reacción de transporte Na/K:
  https://www.rhea-db.org/rhea/18354
- Rhea, especies y balance de hidrólisis:
  https://www.rhea-db.org/rhea/13065
- Garrahan y Glynn (1967), The stoicheiometry of the sodium pump:
  https://doi.org/10.1113/jphysiol.1967.sp008297
