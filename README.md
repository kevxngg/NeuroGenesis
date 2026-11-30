# NeuroGenesis — Atomic Core v0.2.0

**From atoms to cognition.** Motor experimental multiescala; no es una simulacion cerebral ni una reproduccion completa de la fisica.

## Inicio rapido (Windows, Linux, macOS)

Instalar Python 3.10+ y Rust estable (https://rustup.rs/). Abrir terminal en esta carpeta.

```sh
python -m unittest discover -s reference -p 'test_*.py' -v
python reference/validate.py
python reference/demo.py
cargo run
cargo test
```

Python no requiere paquetes externos. La demo genera `output/repulsion.csv` y `output/hydrogen.csv`. Rust tampoco requiere dependencias externas. En Windows se puede necesitar el toolchain de C++ de Visual Studio para enlazar Rust MSVC. Si `python` no se reconoce, probar `py`.

## Modulos

- `constants.rs`: constantes SI CODATA 2022 (masas, carga, epsilon0, hbar).
- `particle.rs`: propiedades efectivas de proton, neutron y electron.
- `atom.rs`: composicion, numero atomico, numero masico, carga e isotopos; no garantiza estabilidad.
- `classical.rs`: cuerpos con posicion/velocidad, fuerza y energia de Coulomb, integrador velocity Verlet, energia y momento. Rechaza encuentros demasiado proximos y velocidades >=1% de c.
- `hydrogen.rs`: modelo previo 1s con nucleo fijo y referencia de ionizacion.
- `quantum.rs`: hidrogeno no relativista con masa reducida, niveles de energia y evolucion analitica de superposicion 1s/2s.
- `reference/`: implementacion matematica Python ejecutable, pruebas y experimentos CSV.
- `docs/`: limites, interfaces y ruta de desarrollo.
- `.github/workflows/ci.yml`: pruebas en GitHub Actions al subir el proyecto (no ejecutadas aun).

## Estado de validacion

Validacion local en Windows (2026-11-30): 11 pruebas Python aprobadas, normalizacion radial verificada y 19 pruebas Rust aprobadas con compilacion correcta. Ver `docs/validation.txt` para el registro original y la actualizacion local. Las suites verifican los casos incluidos; no certifican equivalencia completa entre las implementaciones Rust y Python.

## Importante

La dinamica clasica de cargas es un experimento de fuerzas, no un modelo valido de electrones ligados. No simula radiacion, spin dinamico, campos magneticos, interacciones nucleares, captura de electrones, colisiones cuanticas, enlaces, solventes ni atomos multielectronicos. El neutron es neutro en el modelo monopolar, no es una particula sin interacciones en la naturaleza. Las dos representaciones no se acoplan todavia. Los estados atomicos por conteo no garantizan que un atomo o ion sea estable. La superposicion 1s/2s es preparada matematicamente, no producida por absorcion de un foton. El paso temporal y el cutoff son parametros del experimento; requieren pruebas de convergencia.
