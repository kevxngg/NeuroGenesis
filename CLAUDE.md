@AGENTS.md

## Reglas de trabajo para cometer menos errores

- Antes de tocar código, leer AGENTS.md, docs/PROJECT_STATUS.md, el AUDIT más reciente y docs/DISCOVERIES.md.
- No "corregir" los estudios ya publicados: se reproducen tal como se ejecutaron. Las correcciones van en un estudio nuevo, con el prerregistro congelado antes de mirar los resultados.
- DISCOVERIES.md solo se amplía; nunca se borra ni se reescribe.
- Todo parámetro nuevo lleva unidades SI, fuente (artículo y tabla), temperatura y especie. Si no tiene fuente, se marca como hipótesis.
- Si cambias un número en el código, búscalo con grep en README.md, docs/, data/ y reference/ y actualiza todo lo que lo cite. Los recuentos de pruebas y de ejemplos del README se desincronizan a menudo.
- Los validadores de Python tienen que seguir siendo independientes: nada de importar o copiar lógica del Rust. Se reimplementan desde la especificación.
- Un commit por cambio lógico (código, pruebas y documentación juntos); cada commit debe compilar y pasar las comprobaciones por sí solo.
- Antes de cada push, ejecutar lo mismo que el CI: cargo fmt --check; cargo clippy --all-targets -- -D warnings; cargo test --all-targets; python -m unittest discover -s reference -p "test_*.py"; y los pares ejemplo/validador afectados (ver .github/workflows/ci.yml), incluidos los jobs largos (estudios de 10 s, outer-membrane, calcio) cuyo código o validador cambie. Si algo no se pudo ejecutar, decir qué job y por qué.
- Las ediciones con scripts deben normalizar los finales de línea (CRLF) y fallar si no encuentran el texto que van a reemplazar; después, comprobar con pyflakes que ningún validador usa nombres sin definir.
- Usar el vocabulario de la escalera de evidencia de DISCOVERIES.md: no decir "reproduce" si el resultado solo es compatible.
- Borrar la rama de cada PR cuando se fusione.
