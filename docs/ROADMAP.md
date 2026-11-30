# Ruta y contrato de desarrollo

## 0.2.0: fisica atomica inicial
Unidades SI explicitas; conservar carga y momento en interacciones aisladas; cuantificar deriva energetica; rechazar estados numericamente invalidos. El modelo cuantico usa el Hamiltoniano coulombiano no relativista con masa reducida del proton-electron. E_n = -k e^2/(2 a n^2), a = hbar^2/(mu k e^2). La densidad de una superposicion es el modulo cuadrado de la suma de orbitales con sus fases temporales. No hay mecanismo de transicion ni acoplamiento con el mundo clasico.

## 0.3.0: electrones ligados y elementos
Primera entrega implementada: numeros cuanticos s/p/d/f, espin, exclusion de
Pauli, ocupaciones con Hund para neutros H-Ca e iones H+/Na+/K+/Mg2+/Ca2+/Cl-.
Once configuraciones neutras contrastadas con la tabla NIST; pruebas en
`tests/electronic.rs` y demostracion `cargo run --example electronic`.
Ver `ELECTRONIC_STRUCTURE.md` para el alcance y las fuentes. El resto de la
etapa sigue pendiente, incluyendo energias, apantallamiento y estabilidad.

Numeros cuanticos, principio de exclusion de Pauli, espin, configuraciones de H/C/N/O/P/S/Na/K/Ca/Cl/Mg y excepciones; distinguir ocupacion de orbitales de solucion multielectronica. Validar energias y estados con tablas NIST ASD. Investigar metodos Hartree-Fock o DFT mediante herramientas cientificas existentes antes de implementar un solver propio. Los isotopos estables se consultaran en datos de referencia, no mediante simulacion de fusion.

## 0.4.0: iones y enlaces
Energias de ionizacion, afinidad electronica, conservacion de carga y materia, modelos de enlaces y geometria; no unir particulas simplemente por cercania. Validar H2, H2O y NaCl con referencias y definir condiciones ambientales.

## 0.5.0: quimica molecular
Agua, electrolitos, difusion, solventes, concentraciones, reacciones y equilibrio; modelos efectivos y fuerzas calibradas. Continuar con biomoleculas, membranas, metabolismo, canales y celulas solo tras validar interfaces.

## Principio de escalado
No simular todos los atomos de un cerebro a la vez. Los mecanismos inferiores informan modelos efectivos de escalas superiores. Cada modulo documenta ecuaciones, unidades, supuestos, datos de referencia, pruebas y limites. No inferir conciencia por complejidad.

## Referencias
- NIST CODATA 2022: https://www.nist.gov/pml/fundamental-physical-constants
- OpenStax University Physics 3, 8.1: https://openstax.org/books/university-physics-volume-3/pages/8-1-the-hydrogen-atom
- OpenMM integrators (familia Verlet; OpenMM describe leapfrog, este proyecto usa velocity Verlet): https://docs.openmm.org/latest/userguide/theory/04_integrators.html
- NIST Atomic Spectra Database (siguiente fase): https://physics.nist.gov/asd
