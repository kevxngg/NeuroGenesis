# Glucólisis y respiración efectiva acopladas (v0.7.0)

`bioenergetics` añade glucosa, piruvato, lactato, O2, CO2, NAD/NADH y FAD/FADH2
al mismo integrador de ATP, bomba Na/K y membrana. Se representa una primera
aproximación de rutas netas. No se simulan las enzimas individuales, una matriz
mitocondrial separada ni cada complejo respiratorio.

## Rutas y estados de protonación

Cantidades en mol y concentraciones en mol/m³. En las ecuaciones siguientes:
ATP4-, ADP3-, Pi=HPO4(2-), piruvato/lactato con carga -1, NAD oxidado con carga
total -1, NADH -2 y ambas formas FAD con carga -2. El nombre bioquímico NAD(+)
no significa carga total +1 en la especie de protonación usada aquí.

```text
Glucólisis (G):
glucosa + 2 ADP + 2 Pi + 2 NAD
  -> 2 piruvato + 2 ATP + 2 NADH + 2 H+ + 2 H2O

PDH + TCA neto, incluyendo conversión GTP/ATP (T):
piruvato + 4 NAD + FAD + ADP + Pi + 2 H2O
  -> 3 CO2 + 4 NADH + FADH2 + ATP + 2 H+

Respiración ligada a NADH, rendimiento yN (NR):
NADH + (1+yN) H+ + 0.5 O2 + yN ADP + yN Pi
  -> NAD + (1+yN) H2O + yN ATP

Respiración ligada a FADH2, rendimiento yF (FR):
FADH2 + yF H+ + 0.5 O2 + yF ADP + yF Pi
  -> FAD + (1+yF) H2O + yF ATP

Rama lactato (L):
piruvato + NADH + H+ -> lactato + NAD
```

`balanced_reactions()` comprueba estas cinco ecuaciones por núcleos, isótopos
y carga. Las dos respiratorias se multiplican por dos para usar coeficientes
enteros con los rendimientos por defecto. Con otro rendimiento, su balance
sigue la combinación lineal de oxidación y síntesis de ATP indicada arriba.

Los rendimientos predeterminados yN=2,5 ATP/NADH e yF=1,5 ATP/FADH2 son
aproximaciones de acoplamiento. Cada pareja de electrones consume 0,5 O2.
Con oxidación completa y los supuestos del modelo, un mol de glucosa produce
2 ATP glucolíticos + 2 ATP del TCA + 25 ATP ligados a NADH + 3 ligados a FADH2:
un límite ideal de 32 ATP. No se declara un rendimiento universal neuronal.
El dominio configurable permite reducir esos rendimientos hasta cero.

## Cinética, disponibilidad y demanda

Cada ruta tiene una capacidad máxima en mol/(m³ s), multiplicada por volumen
y factores de saturación de sus reactivos. Las capacidades por defecto están
desactivadas; el ejemplo elige parámetros ilustrativos, sin ajuste biológico.

La glucólisis depende de glucosa, NAD oxidado, ADP, Pi y una disponibilidad
inicial de ATP. Esta última es un cierre efectivo de la fase de inversión:
sin ATP ni otra vía que lo genere, el flujo neto no arranca. No se resuelven
los intermediarios ni el consumo transitorio de las diez etapas enzimáticas.
La adenilatoquinasa puede aportar la semilla de ATP desde ADP.

El TCA depende de piruvato, NAD, FAD, ADP, Pi y agua. La respiración depende de
cofactores reducidos y oxígeno, y además de ADP/Pi cuando su rendimiento de ATP
es positivo. Al fijar yN=yF=0, la oxidación puede consumir oxígeno sin esa
fosforilación: es un control efectivo de desacoplamiento, no un modelo de un
fármaco o del potencial mitocondrial.

Sin O2 se detienen NR y FR. Glucólisis y TCA pueden continuar transitoriamente
usando los cofactores oxidados iniciales. La rama de lactato recicla NADH a NAD
y permite producción anaeróbica por glucólisis; no genera ATP adicional.

## Integración y balances

`CoupledNeuron::new_with_bioenergetics` recibe geometría, estado inicial, quinasa,
AMP y `Bioenergetics { initial, kinetics, buffer }`. Los constructores anteriores
mantienen las rutas nuevas desactivadas. El estado RK4 tiene 14 variables:
las nueve anteriores y cinco extensiones netas de ruta. Todas las tasas y los
potenciales de Nernst se actualizan en cada etapa.

Si A = 2G + T + yN*NR + yF*FR es ATP producido desde combustible, R es extensión
de quinasa y P son ciclos de bomba:

```text
ATP = ATP0 + A + R - P
ADP = ADP0 - A - 2R + P
AMP = AMP0 + R
Pi  = Pi0 - A + P
```

Se reconstruyen los combustibles y cofactores a partir de las mismas extensiones,
incluyendo O2=O2_0-0,5(NR+FR) y CO2=CO2_0+3T. NAD+NADH y FAD+FADH2 permanecen
constantes. Con los combustibles iniciales del ejemplo, A <= 32G; no se obtiene
ATP ilimitado de un ciclo de cofactores. Se conservan también los átomos C,H,N,O,P
y los inventarios iónicos. La demanda de la bomba reduce ATP y aumenta ADP/Pi,
que vuelven a entrar en las tasas metabólicas.

La glucosa, oxígeno y productos son reservas cerradas: no hay perfusión ni
aporte externo oculto. Sólo el electrodo sigue siendo una fuente eléctrica
declarada. No se han añadido otros consumos basales de ATP.

## Tampón finito de protones

Se incluye B + H+ ⇌ BH+, donde B es un sitio inmóvil de carga cero y BH+ lleva
una carga positiva y un protón adicionales. El núcleo del sitio no se consume.
Se conserva H libre + H ligado + cambios por reacción, y se resuelve el
equilibrio algebraico con capacidad total y Kd explícitos. El núcleo constante
se cancela de los balances; no se declara composición molecular de una proteína.

El ejemplo usa 20 mol/m³ de sitios y Kd=1e-4 mol/m³ como parámetros sintéticos.
El tampón no fija el pH de forma infinita ni crea protones. Un paso que agote la
reserva, produzca inventarios negativos o salga del dominio numérico falla
sin modificar estado, reloj ni carga. No se recortan inventarios. El máximo
de dt sigue siendo 10 microsegundos; no hay adaptación automática.

## Experimentos y controles

```sh
cargo test --all-targets
cargo run --example bioenergetics -- output/bioenergetics
python reference/validate_bioenergetics.py output/bioenergetics
```

Siete condiciones: aeróbica, sin glucosa, sin oxígeno, lactato anaeróbico,
desacoplamiento oxidativo, falta de Pi y combustible junto a adenilatoquinasa.
En el control sin Pi se bloquea también la bomba para que no reponga Pi mediante
hidrólisis del ATP inicial. Se exporta una muestra cada diez pasos internos;
los parámetros completos se guardan en `experiments.csv`.

El validador Python usa la composición de cada especie para comprobar C,H,N,O,P
y carga capacitiva desde los inventarios reales de Rust. Incluye la carga de
NAD/NADH, piruvato, lactato y protones ligados; no confía en el residual interno
del motor. Las diez pruebas Rust nuevas incluyen ecuaciones balanceadas,
límites de rendimiento, agotamiento del tampón, controles de sustratos,
convergencia y fallos transaccionales.

## Límites y fuentes

Se agrupan PDH/TCA y fosforilación oxidativa, con un rendimiento fijo configurable.
En este modo de rendimiento fijo no hay potencial protón-motriz mitocondrial, cadenas de complejos, CoA dinámico,
transporte de ATP/ADP/Pi, compartimentos redox separados, ROS ni termodinámica
reversible de cada ruta. Se supone transferencia ideal de equivalentes redox
entre citosol y mitocondria. El tampón afecta disponibilidad de H+, pero aún no
modula las tasas HH. La temperatura se mantiene a 6,3 °C como en el control HH;
los parámetros metabólicos no están calibrados para esa temperatura o especie.
Las rutas de combustible son unidireccionales en esta entrega; no se resuelve
su regulación alostérica ni la energía libre de cada paso.

Referencias consultadas el 2026-11-30:

- Modelo primario de metabolismo cerebral con rutas agregadas (Cloutier y
  colaboradores, 2009): https://doi.org/10.1007/s10827-009-0152-8
- Formas de NAD, NADH, FAD y FADH2 en BiGG:
  https://bigg.ucsd.edu/universal/metabolites/nad
  https://bigg.ucsd.edu/universal/metabolites/nadh
  https://bigg.ucsd.edu/universal/metabolites/fad
  https://bigg.ucsd.edu/universal/metabolites/fadh2
- Rhea, reacción de lactato: https://www.rhea-db.org/rhea/23447
- Estequiometría de acoplamiento, mediciones de Hinkle y colaboradores (1991):
  https://pubmed.ncbi.nlm.nih.gov/2012815/

Estas referencias respaldan la química y la interpretación de los rendimientos;
las cinéticas y el acoplamiento implementados son una aproximación propia.
No se reproducen íntegramente el modelo ni la calibración de Cloutier.


## Alternativa desde v0.8.0

[MITOCHONDRIA.md](MITOCHONDRIA.md) documenta el modo opcional que sustituye los
rendimientos oxidativos fijos por translocación de protones, capacitor interno,
ATP sintasa y fuga. Reutiliza estas rutas con `nad_atp_yield=fad_atp_yield=0`;
mezclar ambos modos de ATP oxidativo se rechaza. La producción a nivel de sustrato
por glucólisis/TCA se mantiene. Los siete controles anteriores siguen disponibles.
