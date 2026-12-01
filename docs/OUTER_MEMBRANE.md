# Intercambio H/K citosol–IMS y ATP a 10 s (v0.19)

La vía H/K nominal satisface el criterio registrado de retención de ATP y
recuperación iónica parcial respecto al reposo emparejado. Es una verificación
de un fixture determinista con conductancias condicionales, no validación
fisiológica ni demostración de homeostasis sostenida.

## Mecanismo y balances

`outer_membrane::OuterMembrane` añade dos vías pasivas de H+ y K+ y elimina
su potencial eléctrico mediante corriente externa cero. No es un antiportador
molecular H/K ni una implementación completa de VDAC. Para j=H,K, los
subíndices c e i de la ecuación siguiente designan citosol e IMS:

```text
X_j = ln(c_c,j / c_i,j)
L_j = G_j logmean(c_c,j, c_i,j)         G: m³/s; L: mol/s
J_j = L_j (X_j + phi)                 phi = F(V_c - V_i)/RT
J_H + J_K = 0
phi = -(L_H X_H + L_K X_K)/(L_H + L_K)
J_H = L_H L_K/(L_H + L_K) (X_H - X_K) = -J_K
disipación = RT J_H (X_H - X_K) >= 0
```

La media logarítmica es (a-b)/(ln a-ln b), con límite a cuando a=b. Hay
tratamiento numérico de casi igualdad, pesos extremos y vías bloqueadas.
No se impone igualdad de pH. `with_outer_membrane` sólo se selecciona antes
de avanzar y requiere reservas matriciales explícitas.

Una extensión RK4 adicional e=integral J_H dt lleva el estado a 32 componentes:

```text
H_total_c = balance citosólico anterior - e
H_total_IMS = balance IMS anterior + e
H_total_m = balance matricial anterior (sin e)
K_c = balance citosólico anterior + e
K_IMS = K_IMS,0 - e
K_c + K_extracelular + K_IMS = constante
```

H_total incluye H libre y ligado al tampón finito. H y K intercambian cargas
iguales: e no carga directamente el capacitor interno ni el plasmático.
La cinética se evalúa en cada etapa RK4 con el nuevo H del IMS y K citosólico;
afecta PMF, PiC, sintasa, lanzaderas, Nernst y bomba. No hay resets ni recortes
de inventarios; un paso inválido deja intacto el estado anterior.

En el CSV `transferred_H` es el cambio neto de H del IMS, por ambas membranas;
el transporte interno es `transferred_H - outer_H`. `transfer_charge` sigue
siendo sólo la carga del capacitor interno. Se exportan `ims_K`, `outer_H`,
`outer_H_rate` y `outer_phi`; snapshot también expone la configuración.

## Parámetros, alcance y fuentes

Estimación geométrica congelada: esfera de V_m+V_IMS=3e-16 m³, poros de
radio 1 nm y longitud 5 nm, densidad 5000/µm²; G=D N pi r²/L.
D_H=9,3e-9 y D_K=1,95e-9 m²/s se escalan por
0,6·(279,45/298,15)·(0,8900/1,463). Resultan:

- G_H=2,1661939907520674e-12 m³/s.
- G_K=4,542019658028528e-13 m³/s.
- K_IMS inicial=4e-14 mol, 400 mM; se incluye también en el control bloqueado.

Son parámetros condicionales, sin calibración neuronal. D_H es un valor acuoso
convencional sin comprobación primaria directa aquí; aplicar el escalado de
viscosidad a conducción protónica es una aproximación. Sensibilidades x0,1 y
x10 se fijaron antes de observar resultados y no sustituyen la nominal.

Fuentes consultadas:

- [Choudhary et al. 2010](https://doi.org/10.1016/j.jmb.2009.12.006): modelo PNP,
  D_K y disminución de difusión intraporo, no permeabilidad H neuronal medida.
- [Gonçalves et al. 2007](https://doi.org/10.1016/j.jmb.2007.03.063): distribución
  heterogénea de VDAC en membrana nativa de levadura; no densidad neuronal única.
- [Layton et al. 2004](https://doi.org/10.2144/04374BI01): AFM de membrana externa
  y contexto de dimensiones/densidades de poros; geometría reducida no medida
  directamente en el fixture.
- [Porcelli et al. 2005](https://doi.org/10.1016/j.bbrc.2004.11.105): mediciones
  de pH IMS/citosólico diferentes; no justifica fijarlos idénticos ni trasladar
  sus valores entre especies, temperaturas y preparaciones.

phi es el potencial eliminado del subsistema H/K. ANT/PiC/AGC aún acceden a
metabolitos citosólicos sin reservas IMS de esos solutos; sus corrientes
externas no se incluyen en esta clausura. Tampoco se modelan Cl del IMS,
tampones móviles, Donnan, crestas, gating de VDAC ni osmótica. La nueva reserva
K necesita contracargas basales no resueltas a nivel de especies: se conserva
la carga de los incrementos, no se demuestra electroneutralidad absoluta.

## Diseño registrado y reproducción

[Registro](science-superpowers/preregistrations/2026-12-01-outer-membrane.md)
congelado en `5968b0c`; [enmienda de verificación](science-superpowers/preregistrations/2026-12-01-outer-membrane-verification-amendment.md)
en `07168d2`, antes de examinar endpoints de la intervención. Ambos permanecen
inmutables. Fixtures originales v0.18 intactos; todas las ramas usan
`supplied_icl`, con Cl intracelular, mismos metabolitos y mismo K_IMS inicial.

Doce trayectorias de 10 s, cinco pulsos de 0,2 A/m² y 1 ms separados 50 ms
desde 100 ms. Rest/train: blocked, open, low, high y borde O2=0. Nominal a
dt=2,5 y 1,25 µs; muestras 1 ms, 10001 por trayectoria. No ajuste posterior.

```sh
cargo test --all-targets
python -m unittest discover -s reference -p 'test_*.py' -v
cargo run --release --example substrate_supply -- output/outer_membrane --outer
python reference/validate_outer_membrane.py output/outer_membrane
```

El argumento numérico opcional acorta sólo smoke runs; no cumple el protocolo
ni permite declarar un resultado a 10 s. El CI conserva metadatos, análisis y
las doce trayectorias como `outer-membrane-evidence` durante siete días.
El informe cuantitativo adjunto a la Release permanece disponible después.

## Resultado registrado: supported en la nominal

| Condición | ATP reposo 10 s, mM | ATP final/máximo | f10 Na_i | f10 K_o | pH IMS | Pi matriz, mM | psi, mV |
|---|---:|---:|---:|---:|---:|---:|---:|
| Bloqueada | 0,356696 | 17,92 % | 7,6825 % | 16,7572 % | 9,3953 | 0,00008779 | 357,46 |
| Nominal | 2,007251 | 99,73 % | 8,0542 % | 17,0048 % | 8,1232 | 0,02140790 | 282,47 |
| G x0,1 | 0,552652 | 27,71 % | 8,8575 % | 17,8242 % | 8,7282 | 0,00162419 | 320,15 |
| G x10 | 2,017200 | 100,00 % | 8,1648 % | 17,0561 % | 7,1728 | 0,88931615 | 236,18 |
| Borde O2=0 | 0,062216 | 4,82 % | −12,2733 % | −1,3626 % | 6,9402 | 1,48665315 | 11,34 |

La nominal mantiene >=50% de su máximo ATP (2,012744 mM), supera al control,
y reduce ambas desviaciones tren−reposo entre 0,35 y 10 s. Los cuatro
componentes registrados pasan, al igual que convergencia. El control x0,1
falla retención ATP: el resultado no es robusto a toda la incertidumbre de G.

**Recuperación parcial no es retorno al estado inicial.** En la nominal,
delta Na_i pasa de +0,718930 a +0,661026 mM y delta K_o de +0,713092 a
+0,591832 mM. Su reposo final deriva −0,632458 y −0,551613 mM respecto al
inicio; por eso el tren termina cerca de las concentraciones iniciales
(+0,028568 y +0,040219 mM) sin eliminar su exceso respecto al reposo.
El control bloqueado termina en reposo +0,061120/+0,073351 mM; su excursión
máxima absoluta fue 0,310380/0,275921 mM. No confundir máximo con delta final.

La mejora nominal frente blocked en f10 es sólo +0,3717 puntos porcentuales
para Na y +0,2476 para K. low tiene f10 mayor con ATP peor. La intervención
también cambia pH, K y operación de transportadores: no demuestra que ATP
sea el mediador exclusivo ni una mejoría monótona de recuperación con G.
Todos los trenes generan cinco picos, sin picos espontáneos en sus reposos.

En el tren nominal ATP final=2,006302 mM, producción acumulada=3,740644e-15
mol y consumo neto por bomba=2,502723e-15 mol. El consumo de O2 es
5,920066e-16 mol; esos acumulados incluyen todo el protocolo, no coste por
potencial de acción. La tasa PiC de reposo final sube de 9,436e-19 a
2,231e-16 mol/s. NAD citosólico nominal final=0,249017 mM frente a 0,003107
en blocked: su colapso anterior ya no describe la nominal saludable.

El borde O2=0 empieza con O2 celular 0,2 mM y además lo extrae por Fick
(~1,9296e-16 mol exportados en reposo). Es desafío con sumidero de oxígeno,
no prueba de consumo metabólico de todo el O2 inicial retenido.

## Verificación y límites de la conclusión

Las trayectorias iniciales proceden del [CI 46583414801](https://github.com/kevxngg/ultron/actions/runs/46583414801),
simulador `22852fe`; se revalidaron desde los CSV descargados con el validador
corregido `c823603`, sin cambiar el simulador ni parámetros. El CI enlazado
en la Release identifica la verificación del commit final publicado.

Las doce trayectorias completan los pasos. Convergencia nominal, máximo
delta Vm: 1,11e-15 V en reposo y 3,10e-11 V en tren; diferencia normalizada
máxima de pools 4,73e-9, muy por debajo de 0,001. Python verifica CHNOP, K total,
tres H con tampones, ATP/ADP/Pi, cinéticas, Nernst, electrodos y capacitores,
ley H/K, corriente cero, disipación, integral y protocolo. El fixture de
referencia evita cambios compartidos de parámetros e inventarios.

La cuadratura de frontera usa una estimación explícita de resolución a 1 ms,
válida bajo monotonía intrabin; no certifica oscilaciones no muestreadas.
Datos truncados se preservan y clasifican sin éxito ficticio. Ver auditoría
de pruebas y revisión en [AUDIT_V019.md](AUDIT_V019.md).

El pH IMS 8,123 sigue mayor que el matricial 7,091: el gradiente químico está
invertido respecto a la acidificación normal del IMS. psi 282 mV sigue alto.
La sintasa conserva carga fija 50 kJ/mol y operación sólo directa; no se ha
cerrado energía libre matricial/global. El resultado de ATP depende de esa
estructura y de G, además de temperatura/especie/Mg/actividades no conciliadas.
No se demostró estabilidad a decenas de segundos ni homeostasis sostenida.

**Prioridad propuesta para v0.20:** preregistrar sintasa reversible con
potencial ATP/ADP/Pi/H matricial y balances energéticos, manteniendo controles
comparables. LDH/exportación de lactato sigue siendo una intervención separada
para limitación de oxígeno; no asumir que NAD es ahora el cuello de botella
demostrado en la nominal. Auditar estos resultados antes de elegir el avance.
