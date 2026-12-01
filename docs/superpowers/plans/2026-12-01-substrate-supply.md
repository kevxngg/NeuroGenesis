# Plan: auditoría v0.16-v0.17 y suministro de sustratos (v0.18)

Pregunta: `docs/science-superpowers/questions/2026-12-01-substrate-supply.md`.
Registro: `docs/science-superpowers/preregistrations/2026-12-01-substrate-supply.md`.
Sólo bibliotecas estándar de Rust/Python. Un archivo por commit, sin force push.

- [x] Línea base reproducida antes de editar: 206 pruebas Rust, 26 Python,
  fmt/clippy, `repeated_activity` y `--basal` con sus validadores; cifras
  idénticas a las publicadas en v0.17.
- [x] Auditoría: termodinámica y estequiometría de la bomba, corrientes de fondo,
  clausura basal, ledgers y validadores. Hallazgos en `docs/AUDIT_V018.md`.
- [x] RED/GREEN `tests/chloride_closure.rs`: clausura con Cl intracelular que
  conserva la composición extracelular; la variante v0.17 se mantiene.
- [x] RED/GREEN `tests/substrate_supply.rs`: Fick con signo, flujo cero en el
  borde, derivación de conductancias, conductancia cero idéntica a célula
  cerrada, ledgers de combustible, eflujo de O2 y convergencia de paso.
- [x] Estado RK4 de 31 componentes; importaciones sumadas a las reservas iniciales
  de combustible en las tres ramas; columnas de importación en el CSV.
- [x] Validador químico: CHNOP y O2/glucosa incluyen importaciones del borde.
- [x] Congelar el registro antes del estudio completo de 10 s (commit bf57822).
- [x] `examples/substrate_supply.rs` + `reference/validate_supply.py`
  independiente (Fick recalculado, ledgers, protocolo, convergencia, estado).
- [x] Revisión independiente: reforzar integral de importación, recalcular
  conductancias desde constantes y convergencia sobre muestras comunes.
- [x] Batería completa local; documentación y versión 0.18.0.
- [ ] CI del commit final, integración en main y publicación.
