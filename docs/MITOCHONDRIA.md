# Gradiente mitocondrial y ATP sintasa — v0.8.0

`mitochondria` añade quimiosmosis efectiva al integrador `coupled`:
respiración → transferencia de H+ → potencial eléctrico y diferencia de pH →
ATP sintasa → ATP disponible para la bomba Na/K → gradientes Na/K/Cl y voltaje.
Los modelos anteriores siguen disponibles como controles.

## Compartimentos y unidades

Hay dos reservas finitas de protones: el volumen intracelular existente, usado
como matriz efectiva, y un volumen intermembrana (IMS) adicional. Cada reserva
tiene H+ libre y sitios inmóviles B + H+ ⇌ BH+ de capacidad finita. La ecuación
de equilibrio del tampón conserva H+ libre más ligado. No hay un baño de pH fijo.
Ambos volúmenes pertenecen al interior de la célula: su intercambio de H+ no
atraviesa la membrana plasmática ni inyecta corriente neuronal directamente.

Los metabolitos y el ATP siguen en un único inventario accesible a matriz y
citosol por intercambio ideal. No hay pools separados de ATP/ADP, ANT, transportador
de fosfato ni membrana mitocondrial externa. `inside_volume_m3` sigue siendo el
volumen efectivo del pool previo; IMS agrega otra reserva de H+, no una partición
geométrica detallada del volumen neuronal.

Cantidades en mol, volúmenes m³, tasas mol/s, potenciales V. Las capacidades
respiratorias anteriores son mol/(m³·s); la capacidad de sintasa es mol/s y la
conductancia efectiva de fuga mol/(s·V). La capacitancia mitocondrial es total
(F), distinta de la capacitancia plasmática por área (F/m²).

## Estequiometría y gradiente

Sean NR y FR las extensiones de oxidación de NADH y FADH2, S los mol de ATP
producidos por sintasa, L los mol de fuga de retorno (con signo), y h el coste
efectivo de H+ por ATP. Transferencia neta matriz → IMS:

```text
z = 10 NR + 6 FR − h S − L
Htotal_IMS = Htotal_IMS0 + z
psi = psi0 + F z / Cmito               (potencial IMS menos matriz)
pmf = psi + RT/F ln([H+]IMS/[H+]matriz)
```

`[H+]` incluye sólo protones libres en mol/m³. `F` se obtiene de las constantes
de Avogadro y carga elemental existentes; R=8,31446261815324 J/(mol·K).
La temperatura sigue en 279,45 K para conservar el control HH de calamar.
Los parámetros metabólicos son sintéticos, sin calibración a esa temperatura.

El modo explícito exige `nad_atp_yield=fad_atp_yield=0`: la respiración consume
0,5 O2 por par de electrones y produce agua; su contribución directa al ATP
es cero. La ATP sintasa usa la reacción con la convención química anterior:

```text
ADP3− + HPO4²− + H+matriz → ATP4− + H2O
```

Además retorna h protones por ATP desde IMS a matriz. El H+ consumido en la
reacción química se contabiliza aparte del transporte. Si G,T y D son las
extensiones de glucólisis, PDH/TCA y lactato, P la bomba Na/K y A la adenilatoquinasa:

```text
B = 2 G + T + S
ATP = ATP0 + A + B − P
ADP = ADP0 + P − 2 A − B
Pi = Pi0 + P − B
H2O = H2O0 − P + 2 G − 2 T + NR + FR + S
Htotal_matriz = Htotal_matriz0 + P + 2 G + 2 T − NR − D − S − z
```

El retorno por fuga puede ser negativo si el gradiente se invierte. S es
no negativo: esta versión no incluye hidrólisis inversa por ATP sintasa.

## Tasas efectivas y frenado energético

Definimos `drive(E)=0` si E≤0, y `1−exp(−E/RT)` si E>0. Se multiplican las
tasas respiratorias previas, con rendimientos de ATP cero, por:

```text
drive_N = drive(E_N − 10 F pmf)
drive_F = drive(E_F −  6 F pmf)
vS = vmaxS · sat(ADP;0,1) · sat(Pi;0,1)
     · sat([H+]IMS;10⁻⁶) · sat([H+]matriz;10⁻⁶)
     · drive(h F pmf − E_ATP)
vL = conductancia_fuga · pmf · sat([H+]donante;10⁻⁶)
```

`sat(c;k)=c/(c+k)`, concentraciones mol/m³. El donante de la fuga es IMS para
pmf positivo y matriz para pmf negativo; `vL·pmf≥0`, de modo que la fuga disipa.
La respiración se frena al acumularse el gradiente y la sintasa se detiene
por debajo de la carga efectiva de fosforilación, o sin ADP/Pi/protones.

Valores de demostración: h=4, E_ATP=50 kJ/mol, E_N=220 kJ/mol,
E_F=140 kJ/mol, Cmito=10 pF, vmaxS=5·10⁻¹⁵ mol/s, fuga=10⁻¹⁶ mol/(s·V),
IMS=10⁻¹⁶ m³, H+IMS inicial=10⁻²⁰ mol, sitios tampón IMS=2·10⁻¹⁵ mol,
Kd=10⁻⁴ mol/m³, psi0=0. El resto procede del ejemplo bioenergético anterior:
ATP inicial 0,02 mM, ADP 2 mM, Pi 5 mM y tampón intracelular 20 mM.

**Estas energías son cargas efectivas configurables constantes.** No se calcula
ΔG desde actividades ATP/ADP/Pi ni el potencial redox de Nernst; no hay equilibrio
termodinámico completo, calor o presupuesto energético de todas las rutas.
Las puertas energéticas sólo controlan el sentido directo y el frenado local.
No deben interpretarse como una calibración experimental ni como garantía de
termodinámica global. La bomba Na/K conserva su cinética fenomenológica previa.

Los factores 10/6 siguen la estequiometría respiratoria convencional discutida
por Watt y colaboradores. Su estructura bovina determina un anillo c8: el motor
ideal consume 8/3 H+ por ATP. **h=4 es una aproximación agregada distinta**, que
incluye costes de transporte no resueltos; no reproduce las cargas y protones
individuales de ANT/PiC. El mismo h se usa en el transporte, la energía y el
capacitor del modelo efectivo. No se impone un rendimiento ATP/O2 fijo.

## Integración y conservación

`CoupledNeuron::new_with_mitochondria(..., Some(Mitochondria))` habilita el modo.
Pasar `None` conserva la bioenergética anterior. Activar simultáneamente la
sintasa explícita y los rendimientos oxidativos fijos se rechaza para evitar
contar ATP dos veces.

RK4 integra conjuntamente 16 variables: V,m,h,n, tres transferencias de canales,
bomba, adenilatoquinasa, cinco rutas metabólicas, S y L. Se actualizan buffers,
pmf, respiración, sintasa, bomba y Nernst en cada etapa. Los pasos siguen
limitados a 10 µs. Una etapa o resultado inválido se rechaza sin modificar el
estado; no se recortan concentraciones. Tasas extremas requieren reducir el paso.

La carga del capacitor interno cambia Fz; la carga plasmática cambia por canales,
bomba y electrodo. El análisis independiente suma la carga química de ambos
compartimentos: las reacciones locales conservan carga y el transporte interno
se cancela en esa suma. Los protones ligados aportan H y +1 a los inventarios
variables; el núcleo químico de los tampones permanece constante. Un psi0
distinto de cero representa energía capacitiva inicial explícita; no se infiere
electroneutralidad absoluta de los inventarios iniciales.

## Experimentos y comprobaciones

```sh
cargo test --all-targets
cargo run --example mitochondria -- output/mitochondria
python reference/validate_mitochondria.py output/mitochondria
```

Siete experimentos cerrados de 150 ms, dt=10 µs, muestra cada 100 µs y pulso
neuronal de 0,2 A/m² entre 5 y 6 ms. Todos guardan los parámetros en CSV:

| Control | Intervención y resultado esperado |
|---|---|
| fuel | Glucosa → glucólisis/TCA → respiración → gradiente → ATP y bomba |
| redox | Sin glucosa, con NADH/FADH2 iniciales: aísla la ATP sintasa |
| synthase_blocked | vmaxS=0; sube el gradiente, cae respiración y se agota ATP |
| no_oxygen | Sin O2 ni gradiente inicial: no hay ATP oxidativo |
| high_leak | Fuga=10⁻¹² mol/(s·V); consume O2, disipa y pierde ATP oxidativo |
| no_phosphate | Sin Pi; bomba bloqueada para impedir reposición de Pi |
| precharged | Sin O2, psi0=180 mV; ATP transitorio desde energía almacenada |

Los controles redox tienen NADH inicial 1 mM y FADH2 0,2 mM; sin glucólisis/TCA
activos por falta de sustrato no confunden ATP oxidativo con ATP a nivel de
sustrato. Todos tienen una reserva inicial de ATP, que la bomba puede agotar.
El control sin O2 no implica que una mitocondria precargada deje de producir ATP
instantáneamente: el control precharged verifica precisamente esa descarga.

El validador independiente comprueba C/H/N/O/P, carga, adenilatos, NAD/FAD,
consumo de O2/producción de CO2, los dos tampones finitos, el balance de H+ y
ambos capacitores. Recalcula pmf, signos y umbrales energéticos desde los CSV.
Once pruebas Rust nuevas incluyen convergencia a medio paso para V, psi y ATP,
fuga invertida, reserva inicial finita, controles y fallo transaccional.

## Alcance pendiente y fuente

Faltan complejos I–IV individuales, Q y citocromo c, electroquímica reversible,
ATP sintasa inversa, Mg2+, Ca2+, ROS, regulación, compartimentos redox y transporte
explícito. Tampoco hay geometría de crestas ni mecanismos moleculares del rotor.
El objetivo de esta entrega es comprobar el acoplamiento y la conservación.

Fuente primaria consultada el 2026-11-30: Watt et al. (2010), estructura del
anillo c8 bovino y discusión de costes de acoplamiento,
[PNAS, DOI 10.1073/pnas.1011099107](https://pmc.ncbi.nlm.nih.gov/articles/PMC2947889/).
La estequiometría se apoya en esa fuente; capacidades, energías, geometría y leyes
cinéticas de esta demostración son aproximaciones propias sin ajuste biológico.


## Transporte explícito opcional desde v0.9.0

El modo de intercambio ideal descrito aquí permanece como control. La extensión
[MITOCHONDRIAL_TRANSPORT.md](MITOCHONDRIAL_TRANSPORT.md) separa ATP/ADP/Pi,
agua y H+ de matriz y citosol e incorpora ANT/PiC reversibles. Usa h=8/3 para el
motor y contabiliza las transferencias de los transportadores por separado.
En ese modo el capacitor depende de la carga neta, que ya no es igual al número
de protones trasladados; la sintasa no deposita ATP directamente en el citosol.
