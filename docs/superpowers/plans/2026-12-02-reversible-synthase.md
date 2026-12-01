# Plan: auditoría v0.19 y sintasa reversible (v0.20)

Pregunta: `docs/science-superpowers/questions/2026-12-02-reversible-synthase.md`.
Diseño: `docs/superpowers/specs/2026-12-02-reversible-synthase-design.md`.
Registro: `docs/science-superpowers/preregistrations/2026-12-02-reversible-synthase.md`.
Bibliotecas estándar de Rust/Python. Un archivo por commit; sin force push.

- [x] Línea base: fmt, clippy, pruebas (bloqueos 4551 documentados) y estudio
  v0.19 `--outer` reproducido localmente.
- [x] Auditoría v0.19: ecuaciones H/K, ledgers, orden de registro/enmienda,
  K_IMS, y reanálisis de la afinidad real de la sintasa en `open_rest`.
- [x] Derivación de reacción, cociente, estado estándar, afinidad y H+/ATP.
- [x] RED: `tests/reversible_synthase.rs` (falla por API ausente).
- [x] GREEN en CI Linux de la termodinámica; integración falló por rigidez
  de la primera ley; ley acotada documentada.
- [x] CI de la ley acotada; modo `--synthase`; viabilidad de 0,05 s.
- [x] Congelar registro (`10a9ab7`); estudio de 10 s; validar.
- [x] Revisión independiente de código (8 hallazgos) y red-team de resultados
  (atribución a cinética y puerta respiratoria; M débil; T según G0).
- [x] Documentación y versión 0.20.0.
- [ ] CI del commit final, integración y publicación.
