# NeuroGenesis v0.15.0

**From atoms to cognition — de los átomos a la cognición.**

Proyecto experimental para investigar mecanismos cerebrales y, a largo plazo,
funciones cognitivas. Rust ejecuta los modelos; Python comprueba resultados.
El alcance completo está en [la hoja de ruta](docs/ROADMAP.md).

La versión actual contiene modelos atómicos, conservación química,
electroquímica, membrana excitable, sinapsis, circuitos pequeños y plasticidad.
Son mecanismos con distintos niveles de abstracción: todavía no forman un
cerebro completo ni una mente. Los modelos neuronales usan parámetros
publicados; no emergen aún de la simulación de moléculas.

## Ejecutar

Requisitos: Rust estable y Python 3.10+. Sin dependencias de Cargo ni paquetes
externos de Python. En Windows, Rust MSVC puede necesitar las herramientas C++
de Visual Studio. Si `python` no se reconoce, probar `py`.

```sh
cargo test --all-targets
python -m unittest discover -s reference -p 'test_*.py' -v
python reference/validate.py
cargo run --example electronic
cargo run --example multiscale -- output/multiscale
python reference/validate_multiscale.py output/multiscale
cargo run --example pump
cargo run --example coupled -- output/coupled
python reference/validate_coupled.py output/coupled
cargo run --example regeneration -- output/regeneration
python reference/validate_regeneration.py output/regeneration
cargo run --example bioenergetics -- output/bioenergetics
python reference/validate_bioenergetics.py output/bioenergetics
cargo run --example mitochondria -- output/mitochondria
python reference/validate_mitochondria.py output/mitochondria
cargo run --example mitochondrial_transport -- output/mitochondrial_transport
python reference/validate_mitochondrial_transport.py output/mitochondrial_transport
cargo run --example redox_shuttles -- output/redox_shuttles
python reference/validate_redox_shuttles.py output/redox_shuttles
cargo run --example shuttle_enzymes -- output/shuttle_enzymes
python reference/validate_shuttle_enzymes.py output/shuttle_enzymes
cargo run --example enzyme_assays -- output/enzyme_assays
python reference/calibrate_enzymes.py output/enzyme_assays
cargo run --example calibrated_shuttles -- output/calibrated_shuttles
python reference/validate_shuttle_enzymes.py output/calibrated_shuttles --calibration
cargo run --example mdh2_assays -- output/mdh2_assays
cargo run --example mdh2_diagnosis -- output/mdh2_diagnosis
python reference/validate_mdh2.py output/mdh2_assays output/mdh2_diagnosis
cargo run --example got_assays -- output/got_assays
cargo run --release --example got_diagnosis -- output/got_diagnosis
python reference/validate_got.py output/got_assays output/got_diagnosis
cargo run --example got2_reverse_assays -- output/got2_reverse_assays
cargo run --release --example got2_reverse -- output/got2_reverse
python reference/validate_got2_reverse.py output/got2_reverse_assays output/got2_reverse
```

El experimento multiescala genera CSV de átomos, gradientes iónicos, potencial de
acción, circuitos excitatorio/inhibitorio y plasticidad. `output/` se ignora en
Git; se reproduce con el comando anterior. El validador Python lee los CSV de
Rust, recalcula corrientes y comprueba el balance de carga integrado.

## Implementado

| Módulo | Función actual |
|---|---|
| `constants`, `particle`, `atom` | Constantes SI, propiedades efectivas, composición, isótopos y carga |
| `classical` | Coulomb y movimiento clásico con velocity Verlet |
| `hydrogen`, `quantum` | Hidrógeno analítico 1s y superposición 1s/2s aislada |
| `electronic` | Números cuánticos, Pauli, Hund y ocupaciones H–Ca/iones seleccionados |
| `screening` | Apantallamiento de Slater para el dominio s/p soportado |
| `catalog` | Primera ionización de once elementos: datos NIST redondeados |
| `chemistry` | Composición y eventos prescritos que conservan isótopos y carga |
| `electrochemistry` | Nernst, GHK monovalente e intercambio de trazador neutro |
| `membrane` | Hodgkin–Huxley de un compartimento, referencia de calamar a 6,3 °C |
| `synapse` | Conductancia exponencial con potencial de reversión |
| `circuit` | Neuronas HH conectadas con retardo |
| `plasticity` | STDP por pares con trazas exponenciales y límites de peso |
| `metabolism` | Ciclos Na/K con inventario explícito de ATP, productos y transferencia de carga |
| `coupled` | Integración conjunta de voltaje, canales, inventarios Na/K/Cl, bomba y consumo de ATP |
| `regeneration` | Adenilatoquinasa reversible: reciclaje de ADP a ATP+AMP y carga energética adenilada |
| `shuttle_enzymes` | Intermediarios finitos, MDH1/2, GOT1/2, GPD1/2 y OGC/AGC reversibles con cantidad activa y turnover |
| `redox_shuttles` | NAD/NADH locales, malato-aspartato reversible y glicerol-fosfato hacia Q/QH2 finita |
| `mitochondrial_transport` | ATP/ADP/Pi de matriz y citosol separados, ANT reversible y PiC electroneutro |
| `mitochondria` | Gradiente de H+, capacitor interno, ATP sintasa y fuga con reservas finitas |
| `bioenergetics` | Glucólisis, PDH/TCA, respiración NADH/FADH2, lactato y tampón de protones efectivos |

Las fuentes, ecuaciones, unidades e interfaces están en
[MODELS.md](docs/MODELS.md). El módulo de ocupaciones se detalla en
[ELECTRONIC_STRUCTURE.md](docs/ELECTRONIC_STRUCTURE.md).
El presupuesto de ATP y transporte activo se describe en
[METABOLISM.md](docs/METABOLISM.md).
El nuevo [acoplamiento de membrana](docs/COUPLED_MEMBRANE.md) recalcula Nernst
en cada etapa, conserva inventarios y carga y compara cinco controles:
bomba activa, bloqueada, sin ATP, aislada y con ATP limitado.
La [regeneración de ATP](docs/ATP_REGENERATION.md) conecta la reacción
2 ADP ⇌ ATP+AMP con la demanda de la bomba y la membrana. Es reciclaje de una
reserva finita, no producción de energía a partir de combustible.
La [extensión bioenergética](docs/FUEL_METABOLISM.md) añade producción de ATP
desde glucosa, cofactores y oxígeno, conectada con la demanda de la bomba y la
membrana. Las rutas se representan de forma agregada, con rendimientos
oxidativos configurables y siete controles reproducibles.
El modo [mitocondrial explícito](docs/MITOCHONDRIA.md) reemplaza ese rendimiento
fijo por bombeo de H+, gradiente electroquímico y ATP sintasa, con otros siete
controles de respiración, inhibición, fuga y energía almacenada.
El [transporte mitocondrial](docs/MITOCHONDRIAL_TRANSPORT.md) separa ATP/ADP/Pi
matriciales y citosólicos: la ATP sintasa produce ATP en matriz y ANT lo exporta
para abastecer la bomba. PiC repone fosfato con un balance de H+ y carga separado.
Las [lanzaderas redox](docs/REDOX_SHUTTLES.md) transfieren equivalentes reductores
entre pools NAD/NADH separados, por MAS o por GPS hacia ubiquinona. Ocho controles
comprueban respiración, reciclaje de NAD, suministro de ATP y respuesta neuronal.
El modo de [enzimas e intermediarios](docs/SHUTTLE_ENZYMES.md) separa las ocho
reacciones y permite acumular metabolitos o bloquear proteínas concretas. Son
actividades cinéticas efectivas; todavía no se resuelven estructuras de proteínas.

## Validación y límites

v0.15.0: 188 pruebas Rust (56 de biblioteca y 132 de integración),
11 pruebas Python y validadores de los CSV multiescala, acoplados, de reciclaje,
de combustible, quimiosmosis, transporte, lanzaderas redox, reacciones enzimáticas
y calibraciones MDH2, GOT y GOT2 inversa. El CI exige además `cargo fmt --check`
y `cargo clippy --all-targets -- -D warnings`.
Ver [registro](docs/validation.txt),
[GitHub Actions](https://github.com/kevxngg/NeuroGenesis/actions) y las
notas de cada versión en [Releases](https://github.com/kevxngg/NeuroGenesis/releases).

Una simulación clásica de cargas no representa electrones ligados. Una fórmula
molecular no calcula enlaces. Los eventos químicos prescritos no predicen
espontaneidad ni velocidades. Las soluciones son ideales. El HH de referencia
mantiene gradientes fijos; el nuevo modelo acoplado los actualiza con los flujos
y consume, recicla y produce ATP desde combustible con modelos efectivos.
Todavía faltan estructura/regulación de proteínas, enzimas de otras rutas, calibración,
morfología y glía.
STDP se prueba aislada y aún no modifica automáticamente el circuito.

Se conservan los experimentos originales: `cargo run` y
`python reference/demo.py`. Cada archivo nuevo o modificado tiene su propio commit.

## Calibración parcial v0.12.0

MDH1 y GPD1 incorporan restricciones de ensayos de hígado humano; MDH2 usa
un proxy y las demás etapas siguen sintéticas. El perfil se acopla a respiración,
ATP, bomba y membrana. El control MAS no sostiene síntesis de ATP en 200 ms:
es una limitación documentada, no una calibración neuronal validada.
Ver [ecuaciones, fuentes y resultados](docs/ENZYME_CALIBRATION.md).

## MDH2 y diagnóstico de MAS v0.13.0

MDH2 tiene un perfil opcional de corazón porcino con cinética reversible y pH.
Once controles explican la falta de ATP como PMF insuficiente bajo las condiciones
de arranque del modelo; aumentar solo MDH2 no basta. Sensibilidades de capacidad
conjunta y capacitancia prueban la conexión hasta bomba y voltaje, sin convertir
esas intervenciones en calibración neuronal.
Ver [fuentes, ecuaciones y diagnóstico](docs/MDH2_CALIBRATION.md).

## GOT1/GOT2 y flujo de MAS v0.14.0

GOT1 y GOT2 incorporan perfiles opcionales de ensayos humanos con cinética
reversible. La dirección inversa GOT2 conserva hipótesis sin medir. Doce controles
comprueban el flujo hasta respiración, ATP, bomba y membrana: con ambas GOT
el perfil de referencia aún no alcanza el umbral de síntesis.
Ver [datos, ecuaciones y resultados](docs/GOT_CALIBRATION.md).

## GOT2 inversa y tiempo de arranque v0.15.0

El Km inverso de Glu incorpora una medida humana a OAA finito. La capacidad
inversa sigue condicionada por datos faltantes. Al prolongar MAS a 1 s aparece
ATP hacia 383 ms: el resultado anterior de cero ATP correspondía a 200 ms.
Ver [calibración y controles](docs/GOT2_REVERSE_CALIBRATION.md).

La hoja de ruta tiene alguna implementación en **26/40 apartados (65 % de cobertura)**;
esto no estima el porcentaje de cerebro/mente completado. Ver
[estado, denominador y límites](docs/PROJECT_STATUS.md).

## Versiones y licencia

Cada versión, desde v0.2.0, tiene su etiqueta y sus notas en
[Releases](https://github.com/kevxngg/NeuroGenesis/releases).
Código bajo licencia [MIT](LICENSE).
