# Terminal presináptico: liberación de transmisor dependiente de Ca2+ (v0.23)

Primer eslabón de la etapa 5: la sinapsis deja de ser un evento de
conductancia fijo y pasa a tener calcio, un sensor de fusión y sitios de
liberación finitos. Todavía no se conecta a la postsinapsis ni a la
plasticidad. Alcance: verificación condicional del modelo, no validación
biológica.

## Modelo (`presynaptic::PresynapticTerminal`)

```text
compuerta:   dm/dt = α(V)(1 − m) − β(V) m,  α = 1,78·e^(V/23,3 mV) ms⁻¹,  β = 0,14·e^(−V/15 mV) ms⁻¹
canal (GHK): i = P·2F·x/(1 − e^(−x))·([Ca]res − [Ca]o·e^(−x)),  x = 2FV/RT;  abierto con prob. m²
nanodominio: [Ca]sensor = [Ca]res + N·m²·(−i/2F)/(4π D r)·e^(−r/λ),  λ = √(D / Σ kon,j·Blibre,j)
residual:    d[Ca]res/dt = (J_entrada − γ([Ca]res − [Ca]reposo)·Vol) / (Vol·(1 + κfijo + Σ κmóvil,j))
sensor:      estado i → i+1: (5 − i)·kon·[Ca]sensor;  i → i−1: i·koff·b^(i−1);  fusión desde i: l+·f^i
sitios:      sitios vacíos se rellenan al estado 0 con τ = 5 s; Σ estados + vacíos = 1
```

| Elemento | Valor | Fuente |
|---|---|---|
| Compuerta m² del canal de Ca2+ | α, β arriba | Borst y Sakmann 1998, tal como lo escriben Neishabouri y Faisal 2014 (PLoS Comput Biol, 10.1371/journal.pcbi.1003615) |
| Sensor alostérico | kon 1e8 M⁻¹s⁻¹, koff 4000 s⁻¹, b 0,5, f 31,3, l+ 2e-4 s⁻¹ | Lou, Scheuss y Schneggenburger 2005, Nature 435:497 (métodos, leído en el original) |
| D del Ca2+ | 0,22 µm²/ms | Reva, DiGregorio y Grebenkov, arXiv:2004.04510, tabla 1 |
| ATP como tampón móvil | 0,2 mM, kon 1e8 M⁻¹s⁻¹, koff 1e4 s⁻¹ | ídem |
| EGTA | kon 1,05e7 M⁻¹s⁻¹, koff 0,735 s⁻¹ | ídem |
| BAPTA | kon y koff 40 veces los de EGTA | Eggermann et al. 2012: on-rate ≈ 40 veces, afinidad comparable |
| Razón de tampón fijo | 40 | Helmchen, Borst y Sakmann 1997 |
| Corriente de un canal | 0,3 pA a 0 mV y 2 mM | hipótesis (orden de magnitud citado por Reva et al.) |
| Canales en el grupo / en el botón; distancia | 3 / 30; 20 nm | hipótesis; rango de nanodominio (Eggermann et al. 2012) |
| Extrusión; rellenado | 820 s⁻¹ (50 ms con razón 40); 5 s | hipótesis |

La neurona Hodgkin-Huxley admite temperatura con Q10 = 3 en todas las tasas de
compuerta (`HodgkinHuxley::with_temperature`); a 6,3 °C es idéntica byte a
byte a la anterior. No se escalan conductancias ni capacitancia, ni la cinética
del canal de Ca2+.

## Estudio C (registro `0856ffc`): neurona a 6,3 °C

| Brazo | Q1 | PPR | Ca2+ sensor máx. (µM) |
|---|---:|---:|---:|
| 0,5 / 0,75 / 1 mM | 0,898 / 0,998 / 1,003 | 0,12 / 0,011 / 0,007 | 35 / 52 / 69 |
| 2 mM | 1,003 | 0,007 | 140 |
| EGTA / BAPTA (2 mM) | 0,992 / 0,240 | 0,012 / 1,45 | 97 / 20 |

C1 **not_supported** (pendiente 0,17), C2 supported, C3 **not_supported**, C4
supported sin información. Causa investigada: la espiga del calamar a 6,3 °C
mide 1,48 ms a media altura y llega a +40 mV; abre casi todos los canales
(m² = 0,99) durante ≈ 1 ms y satura el sensor, que libera todos los sitios en
cada espiga. Q1 puede superar 1 porque los sitios se rellenan y vuelven a
liberar. No es un error de código: lo reproduce la reintegración independiente.

## Estudio D (registro `232d3c1`): neurona a 24 °C

Único cambio: Q10 de la neurona a 24 °C y GHK a 297,15 K. Registrado **después**
de ver C y una exploración no registrada, con predicciones explícitas (C1 y C3
fallarían). Espiga de 0,27 ms a media altura y +16 mV de pico.

| Brazo | Q1 | PPR | Ca2+ sensor máx. (µM) |
|---|---:|---:|---:|
| 0,5 / 0,75 / 1 mM | 0,0015 / 0,0064 / 0,0170 | 2,36 / 2,40 / 2,40 | 11 / 16 / 22 |
| 1,5 / 2 mM | 0,062 / 0,143 | 2,31 / 2,05 | 32 / 43 |
| EGTA / BAPTA (2 mM) | 0,044 / 0,00013 | 0,97 / 1,11 | 34 / 6 |
| Residual fijado (1 mM) | 0,0090 | 0,99 | 21 |

C1–C4 **supported** con la regla registrada: pendiente 3,47; BAPTA deja 0,09 %
y EGTA 31 %; PPR 2,40 a 1 mM y 2,05 a 2 mM; sin Ca2+ residual, PPR 0,99. Las
predicciones registradas para C1 y C3 quedaron refutadas. Convergencia: Q1 y Q2
a medio paso difieren 4e-5; la reintegración independiente coincide a 5e-15.

## Lo que el resultado no permite decir (red-team)

- **Ventana estrecha de temperatura.** Con el mismo código, C1 falla a 20 °C
  (pendiente 2,81; PPR 1,55 / 0,21) y pasa a 22–24 °C; hacia 30 °C la neurona
  ya no dispara una espiga real. Según el revisor, otros cambios únicos también arreglarían C
  (por ejemplo, una corriente de canal cinco veces menor a 6,3 °C). D no
  identifica la temperatura «correcta»; muestra que la cadena reproduce las
  firmas cuando la espiga no satura el sensor.
- **La pendiente es la del sensor.** Con los cinco puntos vale 3,28 y las
  pendientes locales bajan de 3,5 a 2,9 por saturación. Según el revisor, se
  mantiene igual con un solo canal, a 40 nm o con el residual fijado: refleja la cooperatividad no
  saturada del sensor de Lou, no el acoplamiento del canal.
- **La facilitación es Ca2+ residual, y su tamaño es hipotético.** Con el
  residual fijado la PPR (0,9916) coincide con 1 − Q1: puro agotamiento. La
  bajada de PPR a 2 mM se explica por agotamiento: corregida, PPR/(1 − Q1) es
  2,45 frente a 2,39. Tras una espiga quedan ≈ 1 µM de Ca2+ residual, mucho
  para un solo potencial de acción, y la PPR cambia mucho con los parámetros
  hipotéticos (según el revisor, 1,24 con 10 canales en el botón y 7,3 con
  un canal en el grupo).
  Un terminal tipo cáliz que facilita a 2 mM va contra la depresión conocida
  del cáliz.
- **EGTA no indica nanodominio aquí.** Su bloqueo del 69 % viene a partes
  parecidas de suprimir el Ca2+ residual durante la espiga y de acortar λ
  (de ≈ 105 a ≈ 52 nm). El nanodominio sólo incluye ATP 0,2 mM como tampón
  móvil, sin tampón endógeno rápido. Según el criterio habitual (Eggermann et
  al. 2012) un bloqueo así se leería como acoplamiento laxo.
- **Campo medio.** m² determinista con tres canales a la misma distancia
  subestima la liberación frente a aperturas estocásticas; la neurona HH a
  24 °C está cerca del bloqueo por calor y no es un potencial de cáliz.
- **El validador comprueba el código, no el modelo.** Reintegra las mismas
  ecuaciones desde la especificación: detecta errores de programación e
  integración, no constantes equivocadas en ambos lados ni errores de modelo.

## Estudio E (v0.24, registro `926c398`): cáliz P14 con canales estocásticos

Cambios: cada canal del grupo es una cadena de Markov C0–C1–O (probabilidad de
abierto m² en equilibrio) muestreada con SplitMix64 y semilla registrada; sin
semilla el modelo es idéntico byte a byte a v0.23. Conjunto `calyx_p14` (desde v0.26.1, `calyx_p14_study_e`) tomado
de Nakamura et al. 2015 (18 canales a 19 nm, ATP rápido, tampón fijo, 10 nM
basal), neurona a 24 °C, 200 semillas por brazo. Pregunta: ¿reproduce la
inhibición del 56 % por 10 mM de EGTA medida en el cáliz a P14?

| Brazo | Media Q1 (± EE) | PPR medio |
|---|---:|---:|
| 0,5 / 0,75 / 1 mM | 0,039 / 0,107 / 0,192 (± 0,003 / 0,008 / 0,012) | — / — / 0,82 |
| 1,5 / 2 mM | 0,364 / 0,503 (± 0,017 / 0,019) | — / 0,50 |
| EGTA / BAPTA (2 mM) | 0,403 / 0,004 | — |
| Residual fijado (1 mM) | 0,181 | 0,77 |
| Campo medio 2 mM / EGTA | 0,573 / 0,436 | — |

- E1 (primario) **not_supported**: inhibición por EGTA 0,20 (IC 95 % 0,19–0,22,
  semillas emparejadas) frente a 0,56 medido.
- E2 supported (BAPTA 0,99). E3 not_supported por la regla, pero en el límite
  (0,503 frente a 0,5; z = 0,16). E4 not_supported (pendiente 2,33, IC
  2,24–2,42), por saturación.
- Convergencia aprobada (campo medio 1e-5; media estocástica |z| = 0,6 en Q1).
  Fuera de lo registrado, Q2 difiere a medio paso con z = 2,1.
- Descriptivo: el promedio estocástico libera menos que el campo medio (0,88):
  con el sensor saturado la no linealidad reduce, no aumenta, la liberación.
  El terminal deprime (PPR < 1), como el cáliz real.

Errores de transcripción declarados (encontrados por el red-team, verificados
en la fuente): la corriente de 0,15 pA a 0 mV procede del recuento de canales
de Nakamura, no de su simulación, que usa 0,35 pA en el pico de la espiga (con
GHK, 0,15 pA a 0 mV da ≈ 0,53 pA allí); y con 10 mM de EGTA la tabla da 0,27 mM
de ATP disponible, no 0,176. El estudio E se publica tal como se ejecutó.

Al menos tres explicaciones bastan por sí solas y este estudio no las separa:
1. Los 18 canales a la misma distancia: con una rejilla tipo Nakamura y la
   misma probabilidad de liberación, la inhibición de campo medio sube a ≈ 0,44
   (cálculo del revisor).
2. Liberación cerca de la saturación (Q1 0,50 frente a una probabilidad medida
   de ≈ 0,19 en el cáliz a P14), en parte por el error de corriente: reducir la
   entrada a la mitad da ≈ 0,48 (cálculo del revisor).
3. El ATP del brazo con EGTA: 0,27 mM sube la inhibición a ≈ 0,32 (revisor).

El Ca2+ residual no explica el déficit: fijarlo la baja de 0,24 a 0,20. El
sensor de Lou 2005 difiere del de Kochubey 2009 que usó Nakamura.

## Estudio F (v0.25, registro `917a667`): un factor cada vez

Desde la configuración de E se cambió un factor cada vez, con las mismas 200
semillas: corriente corregida (−0,35 pA en V* = −43,7 mV, el voltaje del máximo
de la corriente de Ca2+), ATP 0,27 mM con EGTA, y rejilla de 3 × 6 canales con
35 nm entre vecinos y el sensor a 19 nm del borde. Los brazos base repiten E
semilla a semilla (control aprobado).

| Brazo | Inhibición por EGTA (200 semillas) | Repetición exploratoria con 2000 | Media Q1 control |
|---|---:|---:|---:|
| base | 0,200 [0,185–0,215] | 0,202 [0,198–0,207] | 0,503 |
| corriente | 0,270 | 0,275 | 0,305 |
| ATP | 0,261 | 0,265 | — |
| geometría | 0,673 [0,634–0,731] | 0,639 [0,623–0,656] | 0,019 |
| todo | 0,768 [0,742–0,809] | 0,744 [0,734–0,755] | 0,0054 |

- F1 (primario) **not_supported** por exceso (0,768 > 0,72; con 2000 semillas
  el intervalo sigue por encima). F2 **not_supported** (Q1 0,0054 < 0,05). F3
  supported (pendiente 3,31; 3,41 sin el suelo de liberación espontánea).
  Las predicciones registradas se cumplieron, incluido el orden de los factores.
- Los factores interactúan (efecto conjunto 0,04 menor que la suma); los
  efectos se dan sólo uno cada vez desde la base.
- Q1 en los brazos con geometría tiene cola pesada: pocas semillas pesan mucho,
  por eso 200 semillas sobrestimaban algo la inhibición.

Lo que el red-team obligó a corregir (verificado en la fuente):

1. **La rejilla no es la de Nakamura.** Sus 35 nm son la rejilla de los canales
   *abiertos* de su modelo fijo; su modelo estocástico usa 16 canales con 20–25
   nm entre vecinos. F mezcla ambas cosas. En exploraciones del revisor, una
   rejilla estocástica parecida a la de Nakamura da 56–59 % de inhibición con
   el mismo sensor, cerca del 56 % medido, pero con Q1 ≈ 0,02–0,03.
2. **Retiro que «el sensor sea la pieza que falta».** El sensor de Kochubey a
   P14 (tabla S2: kon 1,15e8 M⁻¹s⁻¹, koff 7900 s⁻¹, b 0,26, fusión 696 s⁻¹)
   tiene menos afinidad y una fusión máxima más lenta que el de Lou: no
   aumentaría la liberación.
3. **Anomalía abierta.** La simulación independiente del revisor coincide con
   los brazos base y geo_ctl, pero da 0,50 de inhibición con geometría y EGTA
   frente a 0,64 de Ultron. El validador de Ultron reproduce el código exacto,
   así que la diferencia está entre especificaciones, no en la programación.
   Hasta resolverla, los valores con geometría y EGTA no se dan por confirmados.
4. **La aproximación de tampón en exceso es frágil aquí:** el ATP no está en
   exceso cerca de los canales y el tampón fijo de 4 mM no llega al estado
   estacionario durante la espiga.

## Estudio G (v0.26, registro `9617a92`): geometría estocástica de Nakamura

La discrepancia abierta en F (U-2026-013) se explicó: la simulación del
revisor fijaba el Ca2+ residual del botón y Ultron lo deja subir. G usa la
geometría del modelo estocástico de Nakamura (16 canales en rejilla de 4 × 4 a
20 o 25 nm, sensor a 15 nm del borde), la corriente y el ATP corregidos de F y
2000 semillas, con el residual libre o fijado para acotar esa hipótesis.

| Brazo | Inhibición por EGTA (IC 95 % emparejado) | Media Q1 control |
|---|---:|---:|
| 20 nm, residual libre | 0,650 [0,639–0,661] | 0,031 |
| 25 nm, residual libre | 0,649 [0,637–0,660] | 0,021 |
| 20 nm, residual fijado | 0,580 [0,569–0,590] | 0,026 |
| *Medido a P14 (Nakamura 2015)* | *0,56 ± 0,05 (EEM, n = 13)* | *Pv de todo el cáliz ≈ 0,19* |

- G1 y G2 supported: la inhibición queda en la ventana registrada y es
  **compatible** con la medida; la variante con el residual fijado está en el
  centro y la libre en el borde superior del intervalo experimental. La
  ventana registrada (0,40–0,72) es unas tres veces más ancha que la
  incertidumbre experimental, y la posición del sensor se eligió después de
  exploraciones que daban ≈ 0,56: no es una reproducción independiente.
- G3: el residual libre sube la inhibición (0,65 frente a 0,58).
- G4 not_supported: Q1 0,031 < 0,05. La comparación con Pv ≈ 0,19 no es
  directa: 0,19 es la del cáliz entero y el propio modelo de Nakamura necesita
  ≈ 26 canales por racimo para alcanzarla (≈ 0,02–0,03 con uno solo).
- Los intervalos cubren sólo el ruido de simulación, no la incertidumbre de
  los parámetros. La inhibición se mantiene (0,62–0,67) en cada estrato de
  número de canales abiertos: no depende de la cola de semillas raras.

Salvedades del red-team: los canales abren con la cinética HH (≈ 0,22 abiertos
a la vez) y no con la probabilidad fija de 0,175 de Nakamura; un sensor en una
sola posición del borde, no promediado sobre el perímetro; el control no lleva
0,1 mM de EGTA como el experimental. El tampón fijo dinámico no explicaría una
liberación baja (la reduciría aún más). Candidatos para Q1: número de canales,
posición del sensor, forma de la espiga y modelo del sensor.

## Límites

Un compartimento, tampón rápido en equilibrio para el Ca2+ residual, nanodominio
estacionario lineal (válido porque se equilibra en µs), canales deterministas y
temperaturas mezcladas (canal sin escalar). Falta conectar la liberación a la
conductancia postsináptica, el reciclado de vesículas dependiente de ATP y la
plasticidad derivada del Ca2+.
