# Auditoría de v0.19.0 (realizada para v0.20.0)

Base: `9611778a0f745e8007e48f11edcb18220148b58b` (v0.19.0, igual a main).
Se leyeron AUDIT_V019, OUTER_MEMBRANE, notas v0.19, AUDIT_V018,
SUBSTRATE_SUPPLY, pregunta, diseño, plan, registro (`5968b0c`) y enmienda
(`07168d2`), MODELS, PROJECT_STATUS, ROADMAP, validation.txt, código, pruebas,
validadores y workflow. Skills aplicadas al final de este documento.

## Línea base reproducida antes de editar

Windows local (Rust 1.100.1, Python 3.13.17): fmt y clippy aprobados; 44
pruebas Python aprobadas; pruebas Rust: 154 aprobadas y binarios bloqueados
por Windows App Control (os error 4551), sin eludir la política. El estudio
`--outer` completo (30 min) reproduce exactamente v0.19: estado `supported`,
ATP de reposo nominal 2,007251e-15 mol, convergencia aprobada. Esos CSV se
conservan fuera de Git para comparar.

## Hallazgos

| # | Gravedad | Tipo | Hallazgo |
|---|---|---|---|
| B1 | Alta | Inconsistencia termodinámica | La sintasa de carga fija sintetiza con afinidad real negativa |
| B2 | Media | Aproximación no cuantificada | Potencial de fosforilación matricial real ~9 kJ/mol mayor que la carga fija |
| B3 | Media | Dependencia de parámetro | El pH invertido del IMS depende de G externa |
| B4 | Baja | Límite de horizonte | K_IMS sin vía de retorno: límite de minutos, no de 10 s |
| B5 | — | Desarrollo propio | Primera ley reversible cinéticamente rígida (corregida antes del registro) |

**B1. Síntesis contra la afinidad real.** Reanálisis de `open_rest` de v0.19
con la química que ya usa la bomba (G0 = -30,5 kJ/mol, H_ref pH 7, c0 = 1 M,
n = 8/3): A = ΔG_h + n F pmf es +8,3 kJ/mol a 0,1 s, -4,2 a 1 s, -3,2 a 2 s,
-1,6 a 5 s y -1,3 kJ/mol a 10 s. La puerta de carga fija daba +3,7 a +8,0 y
la sintasa siguió produciendo ATP (2,1e-16 mol/s a 10 s). La misma célula
trata la hidrólisis de la bomba con ΔG real y la síntesis con 50 kJ/mol fijos:
dos energías para la misma reacción. Es una inconsistencia interna: con la G0
de la bomba (-30,5 kJ/mol) la sintasa legacy gira contra su afinidad en el
94 % de las muestras (76 % del ATP sintetizado); con -27,9 kJ/mol, en el 17 %
(14 %), y por encima de ~-26 kJ/mol desaparece. Como contabilidad, parte del
ATP sintetizado en v0.19 se produjo contra la química del propio modelo; como
contrafactual, el déficit de ATP medido en v0.20 se debe sobre todo a la
cinética nueva, no al potencial (ver SYNTHASE.md). Reproducción: script de reanálisis en SYNTHASE.md; validador
`thermodynamic_audit` en `reference/validate_synthase.py`. Corrección: modo
reversible (v0.20). No se cambia la conclusión registrada de v0.19: era
válida para su modelo, que declaraba la carga fija como aproximación.

**B2.** ΔG_h matricial pasa de -43,5 kJ/mol (0,1 s) a -59,2 kJ/mol (10 s),
con ATP_m/ADP_m ≈ 4 y Pi_m 0,021 mM. La carga de 50 kJ/mol no es una
constante física sino un supuesto que el estado del modelo supera.

**B3.** Con G externa x10, el IMS termina a pH 7,17 y Pi_m 0,89 mM, frente a
8,12 y 0,021 mM en la nominal. El gradiente de pH invertido es sensible a la
conductancia nominal (estimación geométrica, D_H sin fuente primaria
verificada). v0.19 lo informa como diagnóstico; aquí se subraya que no es
una propiedad robusta del modelo.

**B4.** Hipótesis propia refutada con datos: K_IMS sólo baja de 40,0 a 37,9
fmol en 10 s. No limita la ventana registrada. Como no hay vía de retorno de
K al IMS salvo el propio intercambio, el modelo tiene un horizonte finito del
orden de minutos al ritmo final (~0,2 fmol/s): pendiente, no defecto a 10 s.

**B5.** La primera ley J = V (u - v)/(Df + v) concentraba toda la
termodinámica en el término inverso: afinidad efectiva por ATP ~1e-11 mM a
psi bajo y relajación ~1e15 s^-1; con ATP matricial inicial cero el RK4
produjo ATP negativo (3 pruebas de integración fallaron en CI Linux por esa
causa, 8 termodinámicas pasaron). Se sustituyó por una ley acotada con pesos
de voltaje logísticos (mismo patrón que ANT); ver el diseño.

## Verificado sin errores

- Clausura ambipolar H/K: fuerzas X + phi, phi = -(L_H X_H + L_K X_K)/(L_H+L_K),
  J_H = L_H L_K/(L_H+L_K)(X_H - X_K) = -J_K, disipación >= 0; signos citosol/IMS.
- Ledgers: H citosólico -e, H IMS +e, K citosólico +e, K_IMS -e; e no carga el
  capacitor interno; las tres reservas de H con tampón; PiC con 2 H; ANT carga.
- n = 8/3 en modo transporte (`MitochondrialTransport::default`); n = 4 sólo en
  el modo sin transporte explícito: no hay doble cómputo de PiC/ANT.
- Orden temporal: registro 00:21, enmienda 00:33, resultados 00:58; cada
  archivo de registro tiene un único commit.

## Pendiente

Ver la sección de pendientes de [SYNTHASE.md](SYNTHASE.md) y las notas de v0.20.

## Skills aplicadas

- Superpowers: using-superpowers, systematic-debugging (causa de la rigidez,
  del fallo de CI y de la comprobación de estado inicial antes de corregir),
  test-driven-development (RED por API ausente; GREEN en CI),
  requesting-code-review y receiving-code-review (8 hallazgos evaluados; prueba
  legacy tautológica sustituida por la fórmula legacy independiente, auditoría
  T en reposo y tren, escala K_T y capacidad registradas, límite H_m = 0),
  verification-before-completion antes de integrar y publicar.
- Science Superpowers: using-science-superpowers, preregistering-analysis
  (registro congelado antes del estudio), investigating-anomalous-results,
  requesting-red-team-review y receiving-critical-review (la revisión
  adversarial obligó a atribuir H1 a la cinética y a la puerta respiratoria,
  no al potencial; a declarar débil la regla M y a dar T en función de G0;
  todas las cifras se reprodujeron de forma independiente antes de cambiar).
- Scientific Agent Skills: scientific-critical-thinking (contrastar las
  afirmaciones de v0.19 con datos: B1-B4 y refutación de la hipótesis K_IMS),
  uncertainty-and-units (estado estándar, unidades, signos de pmf y psi).
