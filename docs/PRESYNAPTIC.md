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

## Límites

Un compartimento, tampón rápido en equilibrio para el Ca2+ residual, nanodominio
estacionario lineal (válido porque se equilibra en µs), canales deterministas y
temperaturas mezcladas (canal sin escalar). Falta conectar la liberación a la
conductancia postsináptica, el reciclado de vesículas dependiente de ATP y la
plasticidad derivada del Ca2+.
