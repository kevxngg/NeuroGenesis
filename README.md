# NeuroGenesis v0.4.1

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

Las fuentes, ecuaciones, unidades e interfaces están en
[MODELS.md](docs/MODELS.md). El módulo de ocupaciones se detalla en
[ELECTRONIC_STRUCTURE.md](docs/ELECTRONIC_STRUCTURE.md).
El presupuesto de ATP y transporte activo se describe en
[METABOLISM.md](docs/METABOLISM.md).

## Validación y límites

v0.4.1: 64 pruebas Rust (56 de biblioteca y 8 de integración electrónica),
11 pruebas Python anteriores y un nuevo chequeo de CSV Rust.
Ver [registro](docs/validation.txt) y
[GitHub Actions](https://github.com/kevxngg/NeuroGenesis/actions).

Una simulación clásica de cargas no representa electrones ligados. Una fórmula
molecular no calcula enlaces. Los eventos químicos prescritos no predicen
espontaneidad ni velocidades. Las soluciones son ideales y los gradientes no
se agotan en HH. La membrana carece de morfología, glía y metabolismo.
STDP se prueba aislada y aún no modifica automáticamente el circuito.

Se conservan los experimentos originales: `cargo run` y
`python reference/demo.py`. Cada archivo nuevo o modificado tiene su propio commit.
