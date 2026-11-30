# Intermediarios y enzimas de las lanzaderas — v0.11.0

`shuttle_enzymes` sustituye opcionalmente los ciclos agregados por ocho reacciones
separadas: MDH1, OGC, MDH2, GOT2, AGC, GOT1, GPD1 y GPD2. El cambio permite
acumular intermediarios, agotar reservas y bloquear una enzima concreta. Las
reacciones permanecen conectadas con NAD/Q, respiración, gradiente mitocondrial,
ATP sintasa, ANT/PiC, bomba Na/K y membrana neuronal en un mismo RK4.

**Se simulan actividades enzimáticas efectivas con cantidades de proteína fijas.**
No son proteínas resueltas átomo por átomo ni estructuras que se pliegan. Los
inventarios finitos de metabolitos y la separación de reacciones sí se integran
dinámicamente; las capacidades y constantes usadas son sintéticas.

## Inventarios, reacciones y protonación

`Intermediates` contiene OAA, malato, aspartato, glutamato y 2-oxoglutarato (AKG)
por separado en citosol y matriz, más DHAP y glicerol-3-fosfato (G3P) en un pool
citosólico accesible a la cara externa de GPD2. No hay flujo difusivo adicional
de estos intermediarios ni baño que los reponga.

| Especie contable | Fórmula | Carga |
|---|---|---:|
| OAA | C4H2O5 | −2 |
| Malato | C4H4O5 | −2 |
| Aspartato | C4H6NO4 | −1 |
| Glutamato | C5H8NO4 | −1 |
| AKG | C5H4O5 | −2 |
| DHAP | C3H5O6P | −2 |
| G3P | C3H7O6P | −2 |

Se conservan NAD−/NADH²− y Q10/Q10H2 de v0.10.0. Sentidos positivos de las
reacciones, todos reversibles en este modo:

| Paso | Reacción |
|---|---|
| MDH1 | OAAc + NADHc + H+c ⇌ Malc + NADc |
| OGC | Malc + AKGm ⇌ Malm + AKGc |
| MDH2 | Malm + NADm ⇌ OAAm + NADHm + H+m |
| GOT2 | OAAm + Glum ⇌ Aspm + AKGm |
| AGC | Aspm + Gluc + H+IMS ⇌ Aspc + Glum + H+m |
| GOT1 | Aspc + AKGc ⇌ OAAc + Gluc |
| GPD1 | DHAP + NADHc + H+c ⇌ G3P + NADc |
| GPD2 | G3P + Q ⇌ DHAP + QH2 |

OGC intercambia dos aniones divalentes: su ciclo es electroneutro. AGC mueve
una carga positiva neta hacia matriz por ciclo y consume un H+IMS. GPD2 entrega
electrones a Q sin generar NADHm o FADH2 libre. La FAD ligada a GPD2 y el PLP
de GOT se suponen incluidos en la fracción activa de proteína; no tienen estados
dinámicos propios en esta entrega.

Al sumar una vuelta completa de los seis pasos MAS o de los dos pasos GPS, los
intermediarios se cancelan y se recupera la química agregada anterior. Durante
transitorios las ocho extensiones pueden diferir e incluso tener signos
distintos: **no se identifica la velocidad de una sola enzima con la de todo el
ciclo**. Los campos agregados MAS/GPS permanecen en cero en este modo.

## Tasas por proteína

Cada `Enzyme` tiene cantidad activa E (mol), turnover kcat (s⁻¹) y una razón
de equilibrio K positiva. `vmax=E·kcat`, en mol/s. E no se consume al catalizar.
No se resuelven los complejos enzima-sustrato ni se modelan síntesis, degradación,
plegamiento o regulación de las proteínas.

Para cada reacción i, u es el producto de concentraciones normalizadas de los
sustratos del sentido positivo y w el producto de los productos. Se usan la
escala k para metabolitos/NAD/Q y kH para H+. Por ejemplo:

```text
uMDH1 = ([OAAc]/k)([NADHc]/k)([H+c]/kH)
wMDH1 = ([Malc]/k)([NADc]/k)
uAGC  = ([Aspm]/k)([Gluc]/k)([H+IMS]/kH)
wAGC  = ([Aspc]/k)([Glum]/k)([H+m]/kH)

bias_i = ln(K_i) + (F psi/RT si i=AGC, o 0 en los otros pasos)
sigma(b) = 1/(1+exp(−b))
v_i = E_i kcat_i [sigma(bias_i)u_i − sigma(−bias_i)w_i]/(1+u_i+w_i)
```

Las tasas son acotadas, cambian de signo y se anulan cuando no están disponibles
los sustratos del sentido correspondiente. La ley se evalúa con logaritmos y
normalización para evitar desbordamientos. Sólo AGC incorpora psi directamente;
la pH-dependencia de MDH/GPD1 y AGC procede de sus protones explícitos.

Estas son leyes reversibles propias de demostración, no ajustes de Michaelis–
Menten de una isoforma específica. K es adimensional en la convención normalizada:
no debe confundirse con una constante termodinámica publicada sin convertir
especies, concentración estándar y protonación. Elegir K arbitrarios puede
introducir inconsistencias de ciclo; los defaults MAS usan K=1 en todos sus pasos.
No se afirma termodinámica completa del conjunto.

## Acoplamiento y conservación

Sean e1…e8 las extensiones de los ocho pasos de la tabla. Se reconstruye cada
pool desde su valor inicial y la matriz estequiométrica, por ejemplo:

```text
Malc = Malc0 + e1 − e2
Malm = Malm0 + e2 − e3
OAAm = OAAm0 + e3 − e4
AKGm = AKGm0 − e2 + e4
DHAP = DHAP0 − e7 + e8
G3P  = G3P0 + e7 − e8
```

En los balances de v0.10.0, el cambio NAD citosólico de MAS/GPS se sustituye
por e1/e7; la producción NADHm por e3; la reducción Q por e8. El H+ químico
citosólico cambia por −e1−e7, el matricial por +e3 y el retorno de H+IMS/carga
por AGC es e5. Así se separa el consumo de MDH1 del producto de MDH2 y del
coste de AGC. La oxidación QH2 conserva su extensión independiente y su bombeo
efectivo de 6 H+ por par. ATP/ADP/Pi mantienen los balances compartimentales previos.

Los pares de electrones almacenados incluyen ahora intermediarios reducidos:

```text
Δ(NADHc+NADHm+FADH2+QH2+Malc+Malm+G3P) = 2G+5T−N−F−LDH−Qox
```

NAD total permanece constante en cada compartimento; Q+QH2 y DHAP+G3P también.
Las transaminaciones redistribuyen nitrógeno entre Asp/Glu; su cantidad global
se conserva. Python verifica C/H/N/O/P y carga incluyendo todos los nuevos pools,
los protones libres/ligados de tres tampones y ambos capacitores. Los núcleos
químicos de proteínas y tampones permanecen constantes y no se contabilizan
como fuentes o sumideros variables.

`new_with_enzymes(..., transport, ShuttleEnzymes)` habilita el modelo. Las
capacidades agregadas MAS/GPS deben ser cero y se rechazan si están activas;
NAD compartido y rendimientos ATP oxidativos fijos también siguen prohibidos.
Los constructores anteriores permanecen como controles. RK4 integra 29 variables,
con ocho nuevas extensiones con signo, tasas recalculadas en cada etapa y
dt≤10 µs. Un estado inválido se rechaza sin cambios ni recorte de concentraciones.

## Parámetros y reproducción

Defaults sintéticos: E=3·10⁻¹⁷ mol, kcat=100 s⁻¹ y K=1 para MDH1/2, GOT1/2,
OGC y AGC. GPD1/2 empiezan desactivadas por E=0; K_GPD1=1, K_GPD2=1000.
k=0,1 mol/m³, kH=10⁻⁴ mol/m³. Citosol: OAA0=0,01 mM,
Asp0=Glu0=AKG0=0,2 mM, Mal0=0; matriz: Glu0=2 mM, AKG0=0,1 mM y otros
intermediarios MAS a cero. DHAP0=0,1 mM y G3P0=0. Los parámetros restantes
proceden de los ejemplos anteriores. Los pools iniciales quedan en los CSV.

```sh
cargo test --all-targets
cargo run --example shuttle_enzymes -- output/shuttle_enzymes
python reference/validate_shuttle_enzymes.py output/shuttle_enzymes
```

Nueve controles de 400 ms, dt=10 µs, salida cada 100 µs y pulso neuronal de
0,2 A/m² entre 5 y 6 ms: mas, mdh2_blocked, ogc_blocked, got2_blocked,
glycerol, gpd2_blocked, no_intermediates, fuel_mas y ant_blocked.
El control glycerol desactiva los seis pasos MAS y activa GPD1/2 con E=3·10⁻¹⁷ mol.
El bloqueo de una proteína pone su cantidad activa en cero. El control sin
intermediarios los pone todos en cero; no elimina NADH, NAD ni las proteínas.
Los controles sin glucosa empiezan con NADc=NADHc=0,5·10⁻¹⁵ mol y NADHm=0.

Trece pruebas nuevas incluyen ocho reacciones balanceadas exactamente por
átomos/isótopos/carga, cancelación de ciclos completos, reversibilidad/equilibrio,
escala E·kcat, inhibiciones, reservas finitas, reciclaje de OAA, convergencia
de intermediarios/ATP/psi/voltaje y fallos transaccionales. El validador Python
reconstruye inventarios y recalcula cada tasa a partir de los CSV de Rust.

## Límites y fuentes

Siguen pendientes regulación por Ca2+, Mg2+ y PLP, unión de sustratos, estados
redox de FAD ligada, isoformas, expresión génica, calibración de cinéticas,
ROS, complejos respiratorios individuales y una termodinámica global reversible.
La sintasa conserva su carga efectiva constante. Glucólisis y PDH/TCA siguen
agregadas, con acceso ideal de otros combustibles entre compartimentos. HH
mantiene la referencia de calamar a 6,3 °C sin ajuste metabólico para esa especie.
El AKG de la lanzadera aún no se integra con un TCA desglosado ni con otras rutas
de aminoácidos; este modo estudia los ciclos cerrados y sus transitorios.

Referencias oficiales de reacciones consultadas el 2026-11-30:

- MDH (EC 1.1.1.37): https://enzyme.expasy.org/EC/1.1.1.37
- GOT (EC 2.6.1.1): https://enzyme.expasy.org/EC/2.6.1.1
- GPD1 (EC 1.1.1.8): https://enzyme.expasy.org/EC/1.1.1.8
- GPD2 (EC 1.1.5.3): https://enzyme.expasy.org/EC/1.1.5.3
- Composición de metabolitos: https://bigg.ucsd.edu/models/universal/metabolites/oaa
  y entradas mal__L, asp__L, glu__L, akg, dhap y glyc3p.
- Electrogenicidad del transportador aspartato/glutamato, LaNoue y Tischler:
  https://pubmed.ncbi.nlm.nih.gov/4436323/

Estas fuentes respaldan la identidad química y los mecanismos; cantidades,
turnovers, razones K y escalas de esta demostración son entradas sintéticas.

## Perfil parcial de ensayos v0.12.0

El modo opcional introduce cinética ordenada MDH1/GPD1 con datos humanos
de hígado; MDH2 inversa es un proxy. Los demás pasos mantienen parámetros
sintéticos. Las comprobaciones de ensayo no validan fisiología neuronal:
el control MAS pierde suministro de ATP con este perfil, GPS sí lo sostiene.
Ver [procedencia, ecuaciones y límites](ENZYME_CALIBRATION.md).
