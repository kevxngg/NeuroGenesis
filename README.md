# Ultron

[![CI](https://github.com/kevxngg/ultron/actions/workflows/ci.yml/badge.svg)](https://github.com/kevxngg/ultron/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/kevxngg/ultron)](https://github.com/kevxngg/ultron/releases)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

El Programa Ultron tiene un objetivo: construir un cerebro, y con él una mente,
partiendo de lo más pequeño. No empieza por redes neuronales abstractas, sino
por las partículas, los átomos y la química que hacen posible una neurona, y
desde ahí sube, nivel a nivel, hasta el circuito, la región cerebral, el cerebro
completo y las funciones mentales que emergen de él.

```
partículas → átomos → moléculas → metabolismo → células → neuronas
→ sinapsis → circuitos → regiones → cerebro → percepción, memoria,
aprendizaje, emoción, razonamiento, lenguaje, identidad y conciencia
```

La regla del programa es que cada nivel se apoye en el anterior y nada se dé por
hecho. Cada mecanismo se implementa con ecuaciones y parámetros publicados y
unidades SI explícitas, y se valida de forma independiente antes de construir
encima de él. Así, cuando el modelo produzca un comportamiento, se podrá
rastrear su origen hasta la física que lo sostiene.

El motor de simulación está escrito en Rust. Un conjunto de validadores en Python,
sin dependencias externas, vuelve a leer los datos que genera Rust y recalcula
balances de masa, carga, inventarios de ATP y restricciones energéticas locales.
El cierre global de energía libre sigue pendiente. La comprobación independiente
reduce el riesgo de repetir un error de implementación.

## Estado actual

La versión v0.21.0 conserva un prototipo neuronal en el que el metabolismo y la
electrofisiología están acoplados de extremo a extremo:

```
glucosa y O2 → glucólisis, TCA y lanzaderas redox → gradiente de H+ mitocondrial
→ ATP sintasa → transporte ANT/PiC → bomba Na/K → gradientes iónicos → voltaje
```

Cada paso conserva inventarios finitos de átomos, carga y nucleótidos, y puede
bloquearse o alterarse para estudiar su efecto sobre el potencial de membrana.
Las enzimas de las lanzaderas (MDH1/2, GOT1/2, GPD1/2) incorporan restricciones
de ensayos humanos y animales donde existen datos, y documentan qué parámetros
siguen sin medir.

La auditoría de v0.18 mostró que la célula cerrada agota su O2 en unos 2 s. Un
borde opcional de O2 y glucosa mantiene O2, pero no bastó para sostener ATP
a 10 s. v0.19 añade una vía pasiva reducida H/K entre citosol y espacio
intermembrana: la nominal sostiene ATP de reposo en 2,007 mM frente a 0,357
con la vía bloqueada y permite recuperación parcial respecto al reposo.
El resultado depende de la conductancia y el reposo deriva; pH y psi siguen
fuera de una interpretación fisiológica validada. Ver
[OUTER_MEMBRANE.md](docs/OUTER_MEMBRANE.md), [auditoría v0.19](docs/AUDIT_V019.md)
y el [estudio previo](docs/SUBSTRATE_SUPPLY.md).

v0.20 audita esa versión: con la química del ATP que usa la bomba, la sintasa
de carga fija giraba contra su afinidad real en 17-94 % del tiempo según G0.
Un modo opcional de sintasa reversible usa el potencial de fosforilación real
de la matriz (síntesis, equilibrio e hidrólisis). Con él el ATP de reposo a
10 s baja un 17 % (1,666 frente a 2,007 mM), por la cinética de protones con
un espacio intermembrana alcalino y la puerta redox fija de la respiración,
no por el potencial. Ver [SYNTHASE.md](docs/SYNTHASE.md) y
[auditoría v0.20](docs/AUDIT_V020.md).

v0.21 separa dos intervenciones constitutivas con un estudio registrado de
16 trayectorias completas. A 10 s, ATP de reposo: R reversible 1,665938,
S saturación protónica reversible 1,994361, G prefactor legacy con afinidad real
1,996990 y F carga fija tras arranque común 2,007253 mM. Ambos contrastes
registrados se apoyan: S-R = 0,328422 mM y F-G = 0,010263 mM. No son una
descomposición aditiva del déficit ni parámetros fisiológicos identificados.
La recuperación iónica respecto al reposo sigue siendo parcial y hay deriva
basal. Ver [métodos y resultados](docs/SYNTHASE_FACTORIZATION.md) y
[auditoría v0.21](docs/AUDIT_V021.md). La versión publicada se consulta en
el badge Release. El [PR #1](https://github.com/kevxngg/ultron/pull/1) fue
integrado por autorización del propietario, conservando los commits por archivo.

Sinapsis, microcircuitos y plasticidad STDP existen como experimentos aislados.
El siguiente avance prioritario es estudiar la sensibilidad de la puerta
redox fija y después implementar respiración reversible con potencial real; la integración de
circuitos debe conservar esa base energética. La
[hoja de ruta](docs/ROADMAP.md) divide el
camino hasta la mente en 40 apartados, de los que 26 tienen ya una
implementación inicial o parcial. Las funciones mentales siguen siendo objetivos
de investigación, no capacidades demostradas. El detalle está en
[PROJECT_STATUS.md](docs/PROJECT_STATUS.md).

## Niveles del modelo

| Nivel | Contenido |
|---|---|
| Física atómica | Constantes CODATA, partículas, Coulomb, dinámica Verlet, hidrógeno 1s/2s |
| Estructura electrónica | Pauli, Hund, apantallamiento de Slater, ionización NIST |
| Química | Composición, isótopos y eventos que conservan carga |
| Electroquímica | Nernst, Goldman-Hodgkin-Katz, gradientes iónicos |
| Membrana | Hodgkin-Huxley con iones Na/K/Cl dinámicos y bomba Na/K dependiente de ATP |
| Bioenergética | Glucólisis, TCA, respiración, adenilato quinasa, tampón de protones, aporte difusivo de O2 y glucosa |
| Mitocondria | Fuerza protón-motriz, ATP sintasa, fuga, ANT/PiC y vía externa H/K reducida con contraión finito |
| Lanzaderas redox | Malato-aspartato y glicerol-fosfato con enzimas e intermediarios finitos |
| Red neuronal | Sinapsis por conductancia, circuitos con retardo y STDP |

## Uso

Requisitos: Rust estable y Python 3.10 o superior. No hay dependencias de Cargo
ni paquetes de Python que instalar.

```sh
cargo test --all-targets
python -m unittest discover -s reference -p "test_*.py"
```

Los experimentos de dinámica generan CSV con un ejemplo de Rust y se comprueban con su validador:

```sh
cargo run --example coupled -- output/coupled
python reference/validate_coupled.py output/coupled
```

Hay 20 ejemplos ejecutables en `examples/` y validadores en `reference/`. La
secuencia completa de reproducción es la que ejecuta el
[workflow de CI](.github/workflows/ci.yml) en cada cambio.

## Estructura

```
src/         modelos en Rust, un módulo por mecanismo
examples/    experimentos reproducibles que exportan CSV
tests/       pruebas de integración por mecanismo
reference/   implementación de referencia y validadores en Python
data/        parámetros de calibración con su fuente
docs/        ecuaciones, fuentes, resultados y limitaciones
```

## Validación

La batería actual contiene 237 pruebas de Rust, 52 de Python y la ejecución de todos los
experimentos con sus validadores independientes. El CI también exige `rustfmt` y
`clippy` sin avisos. Los resultados de cada versión se registran en
[validation.txt](docs/validation.txt).

## Documentación

- [SYNTHASE.md](docs/SYNTHASE.md): sintasa reversible con potencial matricial real, estudio registrado y atribución de la caída de ATP
- [AUDIT_V020.md](docs/AUDIT_V020.md): revisión de v0.19, hallazgos y traspaso a Codex/v0.21
- [OUTER_MEMBRANE.md](docs/OUTER_MEMBRANE.md): transporte H/K, balances, estudio registrado y límites de la retención de ATP
- [AUDIT_V019.md](docs/AUDIT_V019.md): revisión de v0.18, errores corregidos y traspaso a Claude/v0.20
- [SUBSTRATE_SUPPLY.md](docs/SUBSTRATE_SUPPLY.md): borde de O2/glucosa, estudio registrado de 10 s y causa del declive de ATP
- [AUDIT_V018.md](docs/AUDIT_V018.md): errores y aproximaciones encontrados en v0.16-v0.17
- [BASAL_PUMP.md](docs/BASAL_PUMP.md): modo reversible ATP/ADP/Pi/H, calibración basal condicional y límites de identificación

- [REPEATED_ACTIVITY.md](docs/REPEATED_ACTIVITY.md): ATP y recuperación iónica tras cinco pulsos, controles de reposo emparejados y límites de homeostasis

- [MODELS.md](docs/MODELS.md): ecuaciones, unidades, fuentes e interfaces
- [ROADMAP.md](docs/ROADMAP.md): los 40 apartados del proyecto y su estado
- [COUPLED_MEMBRANE.md](docs/COUPLED_MEMBRANE.md): integración de membrana, iones y ATP
- [MITOCHONDRIA.md](docs/MITOCHONDRIA.md) y [MITOCHONDRIAL_TRANSPORT.md](docs/MITOCHONDRIAL_TRANSPORT.md): quimiosmosis y transporte
- [REDOX_SHUTTLES.md](docs/REDOX_SHUTTLES.md) y [SHUTTLE_ENZYMES.md](docs/SHUTTLE_ENZYMES.md): lanzaderas y enzimas
- [ENZYME_CALIBRATION.md](docs/ENZYME_CALIBRATION.md), [MDH2_CALIBRATION.md](docs/MDH2_CALIBRATION.md), [GOT_CALIBRATION.md](docs/GOT_CALIBRATION.md) y [GOT2_REVERSE_CALIBRATION.md](docs/GOT2_REVERSE_CALIBRATION.md): calibración con datos de ensayo

## Limitaciones

Los modelos son efectivos: describen tasas y balances, no estructuras moleculares.
La simulación clásica de cargas no representa electrones ligados, una fórmula
molecular no calcula enlaces y las soluciones se tratan como ideales. Varios
parámetros cinéticos son hipótesis documentadas a falta de medidas, y reproducir
un ensayo enzimático no equivale a validar fisiología neuronal. El cerebro
y la mente son el destino del programa: hasta que esos niveles se construyan y
se validen, ningún resultado actual debe presentarse como uno de ellos.

## Licencia

[MIT](LICENSE). El historial de versiones y sus notas están en
[Releases](https://github.com/kevxngg/ultron/releases).
