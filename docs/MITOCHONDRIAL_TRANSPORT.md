# Transporte mitocondrial de ATP/ADP y fosfato — v0.9.0

`mitochondrial_transport` separa ATP, ADP, Pi, agua y protones de matriz y citosol.
La ATP sintasa produce ATP en la matriz, ANT lo exporta a cambio de ADP y PiC
reabastece el fosfato matricial. La bomba Na/K consume exclusivamente ATP
citosólico. Así, bloquear un transportador puede dejar energía dentro de la
mitocondria sin sostener la bomba ni los gradientes y el voltaje neuronal.

## Compartimentos y alcance

`CoupledNeuron::new_with_transport(..., MitochondrialTransport)` habilita el modo.
Los constructores anteriores conservan sus controles, incluido el modo de
intercambio ideal de v0.8.0. No se permiten rendimientos oxidativos fijos junto
con quimiosmosis explícita: `nad_atp_yield=fad_atp_yield=0`.

Tres reservas finitas de H+ tienen tampones independientes: citosol, matriz e
IMS. ATP, ADP, Pi y agua tienen inventarios separados en matriz y citosol. La
membrana externa se aproxima por acceso instantáneo de nucleótidos y Pi
citosólicos a la cara IMS de los transportadores internos. **No hay un pool
IMS adicional de nucleótidos ni una dinámica de VDAC.** Los H+ usados por PiC
proceden del pool IMS, no de un baño infinito de pH.

Glucólisis y lactato usan los sustratos citosólicos; PDH/TCA y respiración usan
los de matriz. Glucosa, piruvato, lactato, gases y NAD/FAD siguen en inventarios
compartidos efectivos: su acceso entre compartimentos y las lanzaderas redox
no se resuelven. Para calcular tasas, las rutas citosólicas usan el volumen
citosólico y las matriciales el de matriz. No se presenta esta elección como
una calibración metabólica.

Los volúmenes son efectivos y fijos. El volumen de matriz se añade al volumen
citosólico previo; todavía no se impone una geometría celular total, osmolaridad,
hinchamiento ni redistribución de volumen. Cantidades en mol, concentraciones
mol/m³, tasas mol/s, potenciales V y capacitancia interna total F.

## Reacciones de transporte y protonación

El signo positivo de ANT representa exportación de ATP e importación de ADP:

```text
ATPm4− + ADPc3− ⇌ ATPc4− + ADPm3−
```

Cada intercambio lleva una carga negativa neta desde matriz a IMS/citosol.
Con `psi = potencial_IMS − potencial_matriz`, una psi positiva favorece este
sentido. ANT no transporta protones ni modifica por sí mismo el número de
adenilatos en ninguno de los dos compartimentos. Su sentido puede invertirse.

Se conserva la convención de fosfato HPO4²− de las versiones anteriores. PiC se
representa en ese inventario por:

```text
HPO4c²− + 2 H+IMS ⇌ HPO4m²− + 2 H+matriz
```

La especie transportada convencional es H2PO4− en simporte con H+, equivalente
a antiporte con OH−. Expresar la protonación/desprotonación de H2PO4− con HPO4²−
como especie contable requiere **dos equivalentes de H+**, no uno. No se afirma
que PiC transporte H3PO4 ni que dos protones libres atraviesen su poro. Se
supone equilibrio ácido/base rápido con la misma constante a ambos lados,
absorbida en las escalas cinéticas. No se integran especies de protonación de
fosfato por separado. El transporte neto es eléctricamente neutro.

La síntesis conserva la reacción previa:
`ADPm3− + HPO4m²− + H+matriz → ATPm4− + H2Om`.
La sintasa retorna además h protones desde IMS. En este modo h=8/3 por defecto
representa el motor c8; el coste agregado h=4 del control v0.8.0 no se añade.
Los costes de ANT y PiC se contabilizan ahora mediante sus transferencias.

## Leyes reversibles efectivas

Sean c concentraciones ideales, kA y kP escalas de nucleótidos y fosfato,
kH escala de H+, `e=F psi/(RT)` y `sigma(e)=1/(1+exp(−e))`:

```text
uA = [ATPm][ADPc]/kA²
wA = [ATPc][ADPm]/kA²
vANT = vmaxANT (sigma(e) uA − sigma(−e) wA)/(1+uA+wA)

uP = ([Pic]/kP) ([H+]IMS/kH)²
wP = ([Pim]/kP) ([H+]matriz/kH)²
vPiC = vmaxPiC (uP−wP)/(1+uP+wP)
```

Estas leyes propias son saturantes y reversibles; no reproducen los estados
conformacionales o parámetros ajustados de una proteína. En equilibrio ANT:
`[ATPc][ADPm]/([ATPm][ADPc])=exp(F psi/RT)`. Para PiC:
`[Pic][H+]IMS²=[Pim][H+]matriz²`; no aparece psi por ser electroneutro.
Las tasas tienen el signo de la afinidad electroquímica de cada transporte.
Sin el par de sustratos de un sentido no hay flujo en ese sentido; sí puede
haber flujo inverso si su par está disponible.

Se calculan mediante logaritmos y normalización para evitar desbordamientos,
incluyendo concentraciones cero y potenciales extremos. Las ponderaciones de
voltaje acotan la velocidad de ANT sin acelerar exponencialmente su capacidad.
Son leyes de demostración, sin calibración a tejido, temperatura o isoforma.

## Inventarios y carga

Extensiones en mol: G glucólisis, T PDH/TCA, N/F oxidación NADH/FADH2, D lactato,
S ATP sintasa, A ANT, B PiC, P bomba Na/K, K adenilatoquinasa y L fuga de H+
IMS→matriz. A, B, K y L tienen signo; G,T,N,F,D,S,P son no negativos.

```text
ATPc = ATPc0 + K + 2G + A − P
ADPc = ADPc0 + P − 2K − 2G − A
Pic  = Pic0 + P − 2G − B
H2Oc = H2Oc0 − P + 2G
Htotal_c = Htotal_c0 + P + 2G − D

ATPm = ATPm0 + T + S − A
ADPm = ADPm0 + A − T − S
Pim  = Pim0 + B − T − S
H2Om = H2Om0 − 2T + N + F + S

z0 = 10N + 6F − hS − L
zH = z0 − 2B                       (H+ neto hacia IMS)
zQ = z0 − A                        (carga neta hacia IMS, mol equivalentes)
Htotal_IMS = Htotal_IMS0 + zH
Htotal_m = Htotal_m0 + 2T − N − S − zH
psi = psi0 + F zQ/Cmito
pmf = psi + RT/F ln([H+]IMS/[H+]matriz)
```

La distinción zH/zQ es necesaria: PiC modifica protones sin cargar el capacitor,
y ANT descarga el capacitor sin transportar H+. La transferencia IMS/citosol
de metabolitos no atraviesa la membrana plasmática. El cambio neuronal pasa por
ATPc → bomba Na/K → inventarios iónicos → Nernst y voltaje. El balance global
de carga química suma todos los compartimentos y se contrasta con el capacitor
plasmático y el electrodo. Los núcleos de tampones son invariantes; los protones
ligados aportan H y carga +1 al inventario variable.

RK4 integra 18 variables conjuntamente y actualiza transporte, tampones, pmf,
respiración, síntesis, bomba y membrana en cada etapa. Máximo dt=10 µs. Un paso
que agote recursos o genere un estado inválido se rechaza sin modificar ningún
compartimento, sin recortar concentraciones. El paso debe reducirse para tasas
que no se puedan resolver.

## Reproducción y controles

```sh
cargo test --all-targets
cargo run --example mitochondrial_transport -- output/mitochondrial_transport
python reference/validate_mitochondrial_transport.py output/mitochondrial_transport
```

Siete controles de 200 ms, dt=10 µs, muestra cada 100 µs, con pulso neuronal
de 0,2 A/m² entre 5 y 6 ms. `experiments.csv` guarda los parámetros completos.

| Control | Comprobación |
|---|---|
| fuel | Glucólisis/TCA, síntesis matricial y exportación abastecen ATPc |
| redox | NADH/FADH2 iniciales, sin glucosa: aísla ATP oxidativo y transporte |
| ant_blocked | Sube ATPm, pero ATPc se agota y deja de sostener la bomba |
| pic_blocked | S se limita por Pi inicial de matriz, aun con Pi citosólico |
| synthase_blocked | Sin producción oxidativa; ANT todavía puede redistribuir ATP inicial |
| no_oxygen | Sin O2 ni gradiente inicial, no se produce ATP oxidativo |
| reverse_transport | Sin rutas, síntesis ni bomba; se observan ANT y PiC inversos |

Valores sintéticos añadidos: matriz 2·10⁻¹⁶ m³; ATPm0=0, ADPm0=0,2 mM,
Pim0=0,1 mM, agua 55000 mol/m³ y H+ libre 10⁻⁴ mol/m³; tampón matricial
20 mM con Kd=10⁻⁴ mol/m³. vmaxANT=vmaxPiC=10⁻¹⁴ mol/s, kA=kP=0,1 mol/m³,
kH=10⁻⁴ mol/m³. Los parámetros de citosol, combustibles y mitocondria proceden
de las demostraciones anteriores; h pasa de 4 a 8/3. El control inverso usa
psi0=−50 mV, ATPc0=1 mM, ADPc0=Pic0=0,1 mM, Pim0=5 mM y ninguna capacidad
respiratoria, sintasa, fuga o bomba. NAD/FAD iniciales sólo son reservas inertes
en ese control.

Once pruebas nuevas comprueban dirección, equilibrio, ausencia de sustratos,
voltajes extremos, reservas finitas, fallos transaccionales, integración de la
adenilatoquinasa y convergencia a medio paso de ATP, ANT, psi y voltaje con
disparo. Python usa composición molecular para verificar C/H/N/O/P y carga;
recalcula las tasas de ANT, PiC, sintasa y Nernst y contrasta todos los balances
de metabolitos, los tres tampones y ambos capacitores desde los CSV de Rust.

## Límites y fuentes

ANT se modela como ciclo completo con una carga neta; no se representan las
cargas transitorias de sus estados de unión. No hay MgATP, unión de Mg2+, VDAC
dinámico, portadores adicionales, isoformas, regulación, crestas, osmolaridad
ni pools redox separados. ATP sintasa sigue siendo directa y usa una carga de
fosforilación constante; las energías respiratorias también son efectivas. Las
afinidades de transporte no convierten el conjunto en un modelo termodinámico
reversible completo. La bomba y HH mantienen sus aproximaciones previas a
6,3 °C; este metabolismo no está calibrado a esa especie o temperatura.

Fuentes primarias consultadas el 2026-11-30:

- Mavridou et al. (2024), evidencia experimental de electrogenicidad de ATP4−/ADP3−
  y ausencia de H+ transportado por ANT:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11529707/
- Metelkin et al. (2009), modelo de intercambio ANT, fosforilación y PiC;
  describe el simporte electroneutro H2PO4−/H+:
  https://doi.org/10.1111/j.1742-4658.2009.07394.x
- Watt et al. (2010), motor bovino c8 y relación 8/3 H+/ATP:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC2947889/

Las fuentes respaldan los mecanismos y su interpretación; esta entrega no
reproduce las cinéticas ajustadas ni los experimentos completos de esos trabajos.


## Lanzaderas explícitas opcionales desde v0.10.0

Este modo de v0.9.0 conserva su pool NAD compartido como control. La extensión
[REDOX_SHUTTLES.md](REDOX_SHUTTLES.md) separa NAD/NADH citosólicos y matriciales,
con MAS reversible y GPS hacia Q/QH2 finita. Usa los transportadores ANT/PiC
anteriores; añade el coste protónico/electrogénico de MAS y otra entrada de
oxidación de QH2. Los intermediarios de las lanzaderas y otros combustibles
siguen representados de forma agregada; no se ha resuelto VDAC ni toda la
bioquímica mitocondrial.
