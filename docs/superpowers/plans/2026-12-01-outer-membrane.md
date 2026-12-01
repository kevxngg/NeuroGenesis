# Outer-membrane transport Implementation Plan

> Ejecutar con executing-plans; TDD por tarea y revisión independiente final.

**Goal:** vía opcional H/K finita que cierre A5 dentro de una aproximación
ambipolar explícita, sin prometer homeostasis.
**Architecture:** módulo de transporte; extensión 32 de RK4; exportador y
validador compartidos; experimento 10 s independiente.
**Tech Stack:** Rust sin dependencias y Python estándar.
**Spec:** ../specs/2026-12-01-outer-membrane-design.md.

## Restricciones y revisión

Un archivo por commit; no modificar registros congelados ni estados iniciales
entre intervención/control. Vigilar: ceros/NaN, casi equilibrio, flujo inverso,
agotamiento de K del IMS, cargo de capacitor mal atribuido. Tests de cada caso.

- [ ] Línea base: 217 Rust / 34 Python, CI v0.18; preservar cambios ajenos.
- [ ] Tests RED de OuterMembrane::rate_mol_s y validate, implementar módulo;
  tests de equilibrio, inversión, disipación y errores GREEN.
- [ ] Tests RED de with_outer_membrane/snapshot, integrar estado e, modificar
  reconstrucción H/K y medir IMS con e separado de carga interna; GREEN.
- [ ] Extender exportación con K_IMS, e, J, phi; actualizar balances Python
  con pruebas RED de corrupción H, K y carga, conservar validadores anteriores.
- [ ] Congelar registro independiente antes de trayectorias nuevas.
- [ ] Ejemplo outer_membrane, condición G=0, nominal, x0,1, x10 y sin O2;
  validación completa; nominal a ambos pasos. Sin ajustar constantes.
- [ ] Batería completa/CI, revisión independiente y correcciones justificadas.
- [ ] Documentar cifras/limitaciones, versión 0.19.0 y release. Auditar commits,
  integrar main, CI del commit final, tag/release Latest sin reescribir historia.
