# Suministro de O2 y glucosa y recuperación a 10 s (v0.18)

La auditoría de v0.16-v0.17 ([AUDIT_V018.md](AUDIT_V018.md)) mostró que la
célula cerrada agota su O2 dentro de la ventana de 2 s. v0.18 añade un borde
físico opcional para glucosa y O2 y mide, con un diseño registrado antes de
observarlo, si eso sostiene el ATP y la recuperación iónica durante 10 s.

## Mecanismo

`CoupledNeuron::with_substrate_supply` añade dos extensiones firmadas al estado
RK4 (31 componentes): glucosa y O2 importados. Cada etapa evalúa

```text
J = G (C_borde - C_celda)        G = D_eff A / L        (positivo hacia dentro)
G_O2  = D_O2(T) A / L
G_glc = alpha D_glc(T) / lambda^2 · A / L
D(T)  = D(25 °C) · (T/298,15 K) · (eta_25 / eta_T)     (Stokes-Einstein)
```

Con A = 1e-9 m², L = 15 µm (Tsai et al. 2009), alpha = 0,2 y lambda = 1,6
(Syková y Nicholson 2008), D(25 °C) = 2,10e-9 m²/s para O2 y 6,73e-10 m²/s
para glucosa (Longsworth 1953), y viscosidad del agua 0,8900/1,463 mPa·s:
G_O2 = 7,98e-14 m³/s y G_glc = 2,00e-15 m³/s. Los bordes valen 0,2 mM de O2 y
1 mM de glucosa (Silver y Erecińska 1994), iguales al fixture inicial: el flujo
empieza en cero y sólo repone lo consumido. Las importaciones se suman a las
reservas iniciales de combustible y todas las ecuaciones existentes de consumo
siguen igual. No se exportan CO2, piruvato ni lactato; no se modelan GLUT ni
sangre. Con conductancia cero el modelo coincide bit a bit con la célula cerrada.

Fuentes: [Tsai 2009](https://doi.org/10.1523/JNEUROSCI.3287-09.2009),
[Syková y Nicholson 2008](https://doi.org/10.1152/physrev.00027.2007),
[Silver y Erecińska 1994](https://doi.org/10.1523/JNEUROSCI.14-08-05068.1994),
[Longsworth 1953](https://doi.org/10.1021/ja01118a065). El valor de D(O2) no
pudo verificarse contra una fuente primaria; por eso se registró G_O2 x0,01.

## Diseño registrado

[Pregunta](science-superpowers/questions/2026-12-01-substrate-supply.md),
[plan](superpowers/plans/2026-12-01-substrate-supply.md) y
[registro](science-superpowers/preregistrations/2026-12-01-substrate-supply.md)
congelado en el commit `bf57822` antes de ejecutar el estudio. Fixture
`basal_healthy` v0.17; cinco pulsos de 0,2 A/m² desde 100 ms; 10 s, dt 2,5 µs,
muestras cada 1 ms; pareja `supplied` repetida a 1,25 µs.

```sh
cargo run --release --example substrate_supply -- output/substrate_supply
python reference/validate_supply.py output/substrate_supply
```

## Resultado del criterio principal: no apoyado

| Componente registrado | Resultado |
|---|---|
| P1: ATP de reposo a 10 s >= 50 % de su máximo | **No**: 0,357 mM frente a máximo 1,99 mM |
| P1: ATP a 10 s mayor que en la célula cerrada | Sí: 0,357 frente a 0,329 mM |
| P2: \|delta\| Na_i y K_o decrecen 0,35 -> 2 -> 10 s | Sí, ambos |
| P2: f10 mayor que en la célula cerrada | Sí, ambos (diferencias pequeñas) |
| Convergencia (dVm, pools) | Sí: 3,1e-11 V; 2,9e-8 |

**Estado registrado: `not_supported`.** El borde mantiene el O2 en 0,196-0,2 mM,
pero el ATP cae igual que en la célula cerrada: el O2 no era el limitante
principal después de ~2 s. No se cambiaron parámetros, umbrales ni duración.

| Pareja | delta Na_i 0,35/2/10 s, mM | delta K_o 0,35/2/10 s, mM | f10 Na_i | f10 K_o | tau ef. Na/K, s | ATP reposo 10 s, mM |
|---|---|---|---:|---:|---|---:|
| closed | 0,7189 / 0,7091 / 0,6651 | 0,7131 / 0,6897 / 0,5911 | 7,49 % | 17,10 % | 124 / 51 | 0,329 |
| supplied | 0,7189 / 0,7092 / 0,6626 | 0,7131 / 0,6897 / 0,5888 | 7,84 % | 17,42 % | 118 / 50 | 0,357 |
| supplied_icl | 0,7189 / 0,7093 / 0,6637 | 0,7131 / 0,6902 / 0,5936 | 7,68 % | 16,76 % | 121 / 53 | 0,357 |
| supplied_no_o2 | 0,7181 / 0,7035 / 0,8004 | 0,7123 / 0,6846 / 0,7125 | -11,46 % | -0,03 % | — | 0,074 |
| supplied_low_o2 | 0,7189 / 0,7092 / 0,6626 | 0,7131 / 0,6897 / 0,5888 | 7,83 % | 17,42 % | 118 / 50 | 0,357 |

La tau efectiva -(9,65 s)/ln(|delta10|/|delta0,35|) cae en el intervalo
anticipado por la linealización registrada (50-150 s; f10 de 5-20 %): la
recuperación está limitada por la reserva cinética de la bomba casi saturada,
no por la ventana. Con borde sin O2 el tren empeora la desviación a 10 s.
Con G_O2 x0,01 el O2 mínimo es 0,09 mM y nada cambia: la conclusión no depende
del valor no verificado de D(O2). La clausura de Cl intracelular restablece la
electroneutralidad extracelular (+33,7 mM frente a -179,6 mM) con efecto
pequeño en recuperación; no altera el resultado principal.

## Causa del declive de ATP (exploratorio, no registrado)

Instrumentando `supplied_rest` por etapas (columnas del CSV):

- El H+ libre del espacio intermembrana cae de 1e-4 a 4e-7 mol/m³ (pH ~9,4)
  mientras el citosol se acidifica (1e-4 a 1,76e-4 mol/m³; tampón 10 -> 12,8 mM).
  La hidrólisis de ATP libera H+ en el citosol y su síntesis consume H+ en el
  lado mitocondrial; el modelo no tiene vía de H+ entre citosol e IMS (en la
  célula real la membrana externa/VDAC los equilibra).
- PiC importa Pi con 2 H+ del IMS: sin protones en el IMS se detiene y el Pi
  matricial cae de 0,02 a 1,8e-5 mM. Sintasa y TCA dependen de él.
- psi alcanza 357 mV (no fisiológico) mientras la pmf queda en 0,228 V, el límite
  de la puerta redox de respiración: la cadena queda en equilibrio sin consumo.
- En paralelo el NAD citosólico cae a 0,003 mM (NADH_c 0,997 mM): MAS/GPS no
  reoxidan suficiente y la LDH está desactivada, de modo que la glucólisis cesa.

Estas firmas ya existen a 2 s en la trayectoria publicada de v0.17 (IMS 2,7e-7
mol/m³, Pi matricial 4,5e-4 mM, NAD_c 0,057 mM). Son hipótesis causales con
evidencia descriptiva, no confirmadas por un experimento registrado. La
siguiente intervención debe registrarse antes de comprobarse.

## Verificación

`validate_supply.py` recalcula cada tasa de Fick desde concentraciones y
parámetros exportados, comprueba que las importaciones son la integral de sus
tasas, extiende CHNOP y los balances de O2/glucosa a la frontera abierta,
verifica cinética y afinidad de la bomba, corrientes, clausura basal, electrodo,
emparejamiento y convergencia. Residuos de carga máximos 1,7e-22 C (plasma) y
4,0e-28 C (membrana interna). Las primeras 2 s de `closed` son idénticas bit a
bit a `basal_healthy` publicado en v0.17 en todas las columnas previas.
Verificación del modelo, no validación fisiológica.
