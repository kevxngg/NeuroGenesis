# Lanzaderas de equivalentes reductores — v0.10.0

`redox_shuttles` añade dos rutas agregadas al modo con transporte mitocondrial:
malato-aspartato (MAS) y glicerol-3-fosfato (GPS). Ambas reoxidan NADH citosólico,
permitiendo regenerar NAD para glucólisis. MAS genera NADH matricial; GPS reduce
ubiquinona y entra en la respiración por una vía que evita la entrada de NADH.
La respiración carga el gradiente, la ATP sintasa genera ATP matricial, ANT lo
exporta y la bomba Na/K lo consume para mantener gradientes y voltaje neuronal.

**Las moléculas de NAD/NADH no atraviesan la membrana.** Hay dos inventarios
finitos separados, con NAD+NADH constante en cada compartimento. Se transfieren
equivalentes reductores mediante ciclos efectivos; no se simulan todavía sus
intermediarios, enzimas ni transportadores individuales.

## Activación y compatibilidad

`CoupledNeuron::new_with_shuttles(..., transport, RedoxShuttles)` requiere el
transporte ATP/ADP/Pi explícito de v0.9.0. Los campos `Bioenergetics.initial.nad`
y `nadh` deben ser cero: los nuevos pools especifican todo el NAD inicial y se
rechaza un inventario compartido adicional. Los rendimientos oxidativos fijos
también deben ser cero. Los constructores anteriores conservan sus controles
y su aproximación de un pool NAD compartido.

`Snapshot.fuels.nad/nadh` resume la suma de ambos compartimentos; **no representa
otra reserva química**. `Snapshot.shuttles` expone los pools locales, Q/QH2,
extensiones y tasas de las dos lanzaderas y de la oxidación de QH2. NAD citosólico
alimenta glucólisis/LDH; NAD matricial alimenta PDH/TCA y respiración de NADH.

## Química efectiva y coste de transporte

Se conservan las formas químicas anteriores: NAD− y NADH²−. Q es ubiquinona-10,
C59H90O4, y QH2 ubiquinol-10, C59H92O4; ambas neutras. Las ecuaciones agregadas
que implementamos son:

```text
MAS: NADHc²− + NADm− + H+c + H+IMS ⇌ NADc− + NADHm²− + 2 H+m
GPS: NADHc²− + H+c + Q → NADc− + QH2
Qox: QH2 + 0,5 O2 → Q + H2Om
```

MAS reúne el balance de las dos malato deshidrogenasas con el retorno de un
H+IMS por el intercambio aspartato/glutamato. Con estas formas químicas, además
transfiere un equivalente de H+ del citosol a matriz junto con el cambio redox.
El resultado neto en el capacitor es **una carga positiva hacia matriz por ciclo**.
Esta es una reducción propia del ciclo; no es transporte directo de NADH ni
una simulación de cada reacción de transaminación.

GPS reúne ambas deshidrogenasas de glicerol-fosfato y cancela DHAP/glicerol-3-P
como intermediarios del ciclo cerrado. La FAD de GPD2 es ligada a enzima; no se
añade FADH2 libre al inventario de PDH/TCA. Sus electrones llegan a Q/QH2. Esta
reserva finita sólo recibe electrones de GPS en esta entrega; las otras entradas
respiratorias mantienen sus rutas agregadas anteriores.

La oxidación de QH2 consume 0,5 O2 y bombea 6 H+ desde matriz a IMS por par de
electrones, usando la misma puerta energética efectiva que la entrada FADH2.
La oxidación de NADH matricial conserva su bombeo de 10 H+. Se cuenta aparte
el coste de MAS de un H+IMS; no se asigna un rendimiento fijo de ATP a ninguna
lanzadera ni se añade ATP directamente por GPS/MAS.

## Inventarios y balances

Cantidades/extensiones en mol, tasas mol/s, concentraciones mol/m³ y potencial
IMS−matriz en V. Sean G,T,N,F,D las extensiones previas de glucólisis, PDH/TCA,
oxidación NADH/FADH2 y LDH; M MAS con signo, B GPS directa y X oxidación QH2:

```text
NADc  = NADc0  − 2G + D + M + B
NADHc = NADHc0 + 2G − D − M − B
NADm  = NADm0  − 4T + N − M
NADHm = NADHm0 + 4T − N + M
Q     = Q0 − B + X
QH2   = QH20 + B − X
O2    = O20 − 0,5 (N+F+X)
```

Los equivalentes reductores, medidos como pares de electrones, satisfacen:

```text
Δ(NADHc+NADHm+FADH2+QH2) = 2G+5T−N−F−D−X
```

Con S sintasa, L fuga, A ANT, P PiC y C bomba Na/K:

```text
z0 = 10N + 6F + 6X − hS − L − M
zH = z0 − 2P                           (protones netos hacia IMS)
zQ = z0 − A                            (mol equivalentes de carga hacia IMS)
Htotal_IMS = Htotal_IMS0 + zH
Htotal_c = Htotal_c0 + C + 2G − D − M − B
Htotal_m = Htotal_m0 + 2T − N − S + M − zH
H2Om = H2Om0 − 2T + N + F + S + X
```

ATP/ADP/Pi mantienen exactamente los balances compartimentales de v0.9.0. Los
tres tampones siguen siendo finitos. El capacitor interno usa FzQ y la pmf usa
H+ libre de matriz e IMS. El cambio global de carga química sigue contrastándose
con el capacitor plasmático y el electrodo. No hay un baño infinito de protones,
NAD o Q que sostenga artificialmente la producción.

## Tasas de demostración

Definimos `sigma(e)=1/(1+exp(−e))`, e=Fpsi/(RT), k escala redox y kH escala H+:

```text
u = ([NADHc]/k)([NADm]/k)([H+c]/kH)([H+IMS]/kH)
w = ([NADc]/k)([NADHm]/k)([H+m]/kH)²
vMAS = vmaxMAS (sigma(e)u − sigma(−e)w)/(1+u+w)

vGPS = vmaxGPS sat([NADHc];k) sat([Q];k) sat([H+c];10⁻⁶)
vQox = vmaxQox sat([QH2];k) sat([O2];kO2) drive(EF−6F·pmf)
```

`sat(c;k)=c/(c+k)`, `drive(E)=0` si E≤0 y `1−exp(−E/RT)` si E>0. Q/QH2 y O2
usan el volumen matricial como volumen efectivo de concentración, no un volumen
lipídico resuelto. La expresión reversible de MAS tiene el signo de la afinidad
redox/protones/voltaje del ciclo agregado y equilibrio u/w=exp(−e). Se evalúa
con logaritmos y normalización; no se aceleran ilimitadamente las capacidades
por voltaje. GPS y Qox son directas en esta entrega; no se incluyen la reacción
inversa ni los potenciales de Nernst del par Q/QH2.

Por defecto: vmaxMAS=3·10⁻¹⁵ mol/s, vmaxGPS=0, vmaxQox=3·10⁻¹⁵ mol/s;
k=0,1 mol/m³, kH=10⁻⁴ mol/m³, kO2=0,01 mol/m³. NADc0=10⁻¹⁵ mol,
NADm0=2·10⁻¹⁶ mol, NADH inicial cero; Q0=4·10⁻¹⁷ mol y QH20=0.
Se conservan h=8/3 y los parámetros de transporte/mitocondria previos.
Son parámetros sintéticos, no mediciones o ajustes de neuronas.

## Reproducir y verificar

```sh
cargo test --all-targets
cargo run --example redox_shuttles -- output/redox_shuttles
python reference/validate_redox_shuttles.py output/redox_shuttles
```

Ocho experimentos de 200 ms, dt=10 µs, salida cada 100 µs y pulso neuronal de
0,2 A/m² entre 5 y 6 ms; parámetros completos en `experiments.csv`:

| Control | Intervención |
|---|---|
| mas | NADH sólo citosólico; MAS habilita respiración matricial y ATP |
| glycerol | MAS bloqueada, vmaxGPS=3·10⁻¹⁵; entra por Q sin generar NADHm |
| blocked | Sin ninguna lanzadera, respiración no accede al NADHc |
| fuel_mas | Glucosa y NAD inicialmente oxidado; glucólisis/TCA y MAS conectadas |
| no_oxygen | MAS puede redistribuir poder reductor finito, sin ATP oxidativo |
| ant_blocked | ATP producido queda en matriz sin abastecer la bomba |
| q_oxidation_blocked | GPS reduce una reserva finita de Q; no hay oxidación ni ATP |
| reverse_mas | Sin rutas, sintasa, fuga o bomba; NADHm inicial regenera NADHc |

Los controles aislados empiezan con NADc=NADHc=0,5·10⁻¹⁵ mol, NADm=2·10⁻¹⁶ mol,
sin NADHm ni FADH2. Sin glucosa/piruvato iniciales, no se confunde la producción
oxidativa con ATP de glucólisis/TCA. El inverso empieza con NADc=10⁻¹⁵ mol,
NADHm=2·10⁻¹⁶ mol y las otras formas NAD a cero. Todas las reservas quedan
explícitas; ATP citosólico inicial y su redistribución por ANT siguen disponibles.

Doce pruebas nuevas incluyen reversibilidad/equilibrio de MAS, reservas NAD/Q
locales, integración de ambas lanzaderas, reciclaje de NAD para glucólisis,
anoxia, entrada Q sin NADHm, convergencia de redox/ATP/psi/voltaje y fallos
transaccionales. RK4 ahora integra 21 variables conjuntamente. El validador
Python comprueba composiciones C/H/N/O/P, carga, equivalentes reductores,
inventarios de ambos compartimentos, tres tampones y dos capacitores; también
recalcula tasas de lanzaderas, sintasa, ANT/PiC y Nernst desde los CSV reales.

## Límites y fuentes

Faltan intermediarios finitos malato/aspartato/oxalacetato/glutamato y DHAP/G3P,
transportadores y enzimas individuales, regulación por Ca2+, unión FAD a GPD2,
Q compartida por todos los complejos, complejos I–IV explícitos, ROS y calibración.
La reacción neta MAS se deriva cancelando intermediarios y asumiendo ciclos
cerrados; no modela sus posibles intercambios netos con otras rutas. GPS es una
aproximación unidireccional. No se obtiene ΔG global de actividades: siguen
vigentes las cargas energéticas constantes, sintasa directa y cinéticas
fenomenológicas previas. HH permanece a 6,3 °C sin calibración metabólica para
esa especie/temperatura. No se afirma reproducción de una mitocondria completa.

Fuentes consultadas el 2026-11-30:

- LaNoue y Tischler (1974), trabajo experimental sobre electrogenicidad del
  intercambio glutamato/aspartato: https://pubmed.ncbi.nlm.nih.gov/4436323/
- Orr et al. (2014), GPD mitocondrial ligada a ubiquinona y transferencia desde
  NADH citosólico: https://pubmed.ncbi.nlm.nih.gov/24587137/
- Composición de Q10/Q10H2 en BiGG:
  https://bigg.ucsd.edu/models/universal/metabolites/q10
  https://bigg.ucsd.edu/models/universal/metabolites/q10h2
- Bombeo respiratorio convencional 10/6 y motor c8, Watt et al. (2010):
  https://pmc.ncbi.nlm.nih.gov/articles/PMC2947889/

Las estequiometrías reducidas y leyes implementadas son aproximaciones propias
inspiradas en estos mecanismos; no reproducen íntegramente los experimentos.


## Reacciones separadas opcionales desde v0.11.0

El modo agregado descrito aquí se conserva como control. La extensión
[SHUTTLE_ENZYMES.md](SHUTTLE_ENZYMES.md) añade OAA/malato/Asp/Glu/AKG
compartimentales, DHAP/G3P y reacciones MDH1/2, GOT1/2, GPD1/2, OGC y AGC
con cantidades activas y turnovers configurables. Durante transitorios las
extensiones de cada paso son distintas; sólo al completar ciclos se recupera
la estequiometría agregada. Faltan estructura de proteínas y regulación/calibración.
