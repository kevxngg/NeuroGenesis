# Estructura electronica: primera entrega de v0.3.0

## Modelo e interfaz

`electronic` representa ocupaciones discretas de orbitales. Separa los numeros
cuanticos de la composicion nuclear y mantiene las unidades de carga existentes.
No calcula una funcion de onda multielectronica ni energias de enlace.

- `Orbital::new(n, l, m_l)` valida n >= 1, l < n, l <= 3 y -l <= m_l <= l.
  Se admiten etiquetas s/p/d/f, con capacidades de 2/6/10/14 electrones.
- `Spin::{Up, Down}` tiene proyecciones +1/2 y -1/2 en unidades de hbar.
- `Configuration::from_occupations` rechaza estados (n,l,m_l,spin) duplicados:
  exclusion de Pauli. Permite ocupaciones excitadas; no las declara fundamentales.
- `Configuration::for_atom` construye configuraciones de atomos neutros Z=1..20,
  H+, Na+, K+, Mg2+, Ca2+ y Cl-. Cualquier otra especie devuelve error.
- Se llenan 1s, 2s, 2p, 3s, 3p, 4s, ocupando orbitales degenerados con espines
  paralelos antes de emparejar (Hund). El orden m_l=-l..l y Up primero es una
  convencion de representacion, no una orientacion fisica privilegiada.
- `notation` entrega notacion ASCII completa; `outer_shell_electrons` cuenta
  electrones del mayor n ocupado. Este conteo no predice numero de enlaces.
  `unpaired_electrons` cuenta orbitales ocupados por un unico electron.

La composicion `AtomicState` no se modifica. Los isotopos tienen las mismas
ocupaciones en este modelo: no se calculan desplazamientos isotopicos ni se
certifica estabilidad nuclear. H+ tiene configuracion vacia.

## Referencias y procedencia

Las configuraciones neutras de H, C, N, O, Na, Mg, P, S, Cl, K y Ca en
`tests/fixtures/neutral_configurations.csv` se transcribieron de la tabla periodica
NIST de junio de 2024, expandiendo los nucleos [He], [Ne] y [Ar]. Los conteos de
capa externa y electrones desapareados se derivan de esas ocupaciones y Hund;
no son mediciones adicionales de NIST. Consulta: 2026-11-30.

- NIST, Atomic Properties of the Elements (June 2024):
  https://www.nist.gov/system/files/documents/2024/06/25/NIST_periodictable_June24_iupac.pdf
- OpenStax, Chemistry: Atoms First 2e, 3.4 (Pauli, Hund, llenado e iones):
  https://openstax.org/books/chemistry-atoms-first-2e/pages/3-4-electronic-structure-of-atoms-electron-configurations

Las configuraciones cerradas de los cinco iones metalicos/haluro se comprueban
con expectativas explicitas por especie. El modelo no usa simplemente cualquier
numero de electrones para declarar una especie estable.

## Ejecutar y verificar

```sh
cargo run --example electronic
cargo test --all-targets
python -m unittest discover -s reference -p 'test_*.py' -v
python reference/validate.py
```

Las pruebas nuevas cubren las once referencias neutras, los iones, conteo y
exclusion de Pauli en los veinte neutros, Hund en nitrogeno, limites de numeros
cuanticos, capacidades s/p/d/f, rechazo de especies no soportadas e isotopos.
La referencia Python previa sigue comprobando exclusivamente el motor v0.2;
no es una validacion independiente del nuevo modulo electronico.

## Pendiente para completar la etapa de estructura electronica

Desde v0.4.0, `screening` agrega apantallamiento empirico s/p y `catalog`
agrega primeras ionizaciones de referencia; ver `MODELS.md`. Energias
multielectronicas calculadas, correlacion, estabilidad electronica, catalogo
de isotopos y excepciones de elementos fuera de Z<=20 siguen pendientes.
No se extrapola el modelo del hidrogeno a atomos multielectronicos. No se generan
orbitales d/f fundamentales en el dominio actual, aunque sus etiquetas sean
validas para ocupaciones explicitas. No hay fuerzas nuevas, transiciones,
ionizacion dinamica ni enlaces. Antes de ello se evaluaran herramientas
Hartree-Fock/DFT y referencias NIST ASD para energias y estados.
