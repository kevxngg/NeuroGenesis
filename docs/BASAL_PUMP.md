# Bomba Na/K reversible y clausura basal condicional (v0.17)

El modo opcional `CoupledNeuron::with_pump_model` añade una reacción reversible
3Na/2K/ATP, con corrientes pasivas Na/K explícitas. Los constructores anteriores
conservan sus ecuaciones y parámetros. No se restauran concentraciones durante
integración. La inversión sintetiza ATP gastando gradientes, ADP, Pi y protones.

## Ecuaciones y procedencia

Vm es interior-exterior, c0=1000 mol/m³ (1 M), aw=[agua]/55000 mol/m³:

```
W = F (3 ENa - 2 EK - Vm)
Q = ([ADP][Pi]/([ATP] c0)) ([H+]/H_ref) / aw
A = -G0_ref - RT ln Q - W
J+/J- = exp(A/RT), J = J+ - J-, J*A >= 0
```

La reacción representativa es ATP4- + H2O -> ADP3- + HPO4²- + H+. H_ref=1e-4
mol/m³ (pH 7). La pendiente de un protón se aplica sólo a esos representantes,
no a una suma real de especies protonadas/Mg. G0_ref=-30,5 kJ/mol es una
**hipótesis condicional**, no una medición a 6,3°C. No se corrigieron entropía
térmica, Mg ni coeficientes de actividad. La procedencia y supuestos están en
[pump_thermodynamics.json](../data/pump_thermodynamics.json).

El numerador directo u es (Na_i/KNa)^3 (K_o/KK)^2 (ATP/KATP) aw. El inverso v
es (Na_o/KNa)^3 (K_i/KK)^2 (ADP/KATP) (Pi/c0) (H/Href)
exp((G0_ref-F Vm)/RT). Se usa un denominador compartido Df+v, con
Df=(1+Na_i/KNa)^3 (1+K_o/KK)^2 (1+ATP/KATP) (1+[agua]) / 55000;
la última suma utiliza el valor de agua en mol/m³ y la semisaturación heredada
de 1 mol/m³. J+=capacidad*u/(Df+v), J-=capacidad*v/(Df+v). Ambos están acotados;
el límite de afinidad muy favorable recupera las saturaciones anteriores.
Es una aproximación reversible, no el mecanismo multestado de Post-Albers medido.

Logaritmos y `expm1` evitan cancelación cerca del frenado y pérdida de flujos
representables con capacidades extremas. Si un producto direccional es cero,
no se declara afinidad finita; el flujo sigue definido. ATP cero puede permitir
inversión, con sustratos inversos y energía iónica. RK4 reevalúa todo en cada
etapa y rechaza estados inválidos sin modificar el estado comprometido.

Sensibilidad analítica registrada: para G0_ref=-27,9/-30,5/-33,5 kJ/mol, la
afinidad inicial de baja energía es -6,093/-3,493/-0,493 kJ/mol; en la referencia
de energía alta es +4,021/+6,621/+9,621 kJ/mol. No son intervalos de confianza.

## Calibración basal y no identificación

Un reposo de cada especie exige INa+3Ip=0, IK-2Ip=0 e ICl=0; la cancelación de
corriente total no basta. Conservando canales HH y compuertas de reposo:

```
Ip = (IK_HH + gK_background*(Vm-EK))/2
gNa_background = (-3Ip-INa_HH)/(Vm-ENa)
capacidad = (Ip/F) / flujo_reversible_por_unidad_de_capacidad
ECl = Vm inicialmente
```

Se rechazan conductancias negativas, afinidad no favorable y capacidad ajustada
no positiva/no representable. gK_background es libre: el experimento usa el
miembro mínimo cero de una familia no identificada. Esto es una clausura
algebraica condicional, no conductancias medidas ni ajuste de velocidades crudas.
Vm solo no identifica densidad de bombas, permeabilidades o constantes cinéticas.

La condición ECl=Vm cambia Cl extracelular inicial de aproximadamente 381,365
a 594,718 mM, con Cl_i=40 mM: diferencia 213,353 mM. La intervención combina
ese inventario inicial, conductancia de Na y capacidad de bomba. Su efecto no
puede atribuirse sólo a la bomba ni implica igualdad de inventarios entre
condiciones. Cada pareja reposo/tren sí tiene inventarios idénticos y finitos.

## Protocolo y validación

El [registro previo](science-superpowers/preregistrations/2026-11-30-basal-pump.md)
se congeló antes de observar las trayectorias; el
[plan](superpowers/plans/2026-11-30-basal-pump.md) documenta alternativas.

```sh
cargo test --all-targets
python -m unittest discover -s reference -p 'test_*.py'
cargo run --release --example repeated_activity -- output/repeated_activity
cargo run --release --example repeated_activity -- output/basal_pump --basal
python reference/validate_basal_pump.py output/basal_pump output/repeated_activity
```

Doce trayectorias de 2 s: reposo/tren de legacy v0.16, bomba reversible con
energía baja, energía alta sin clausura, basal de energía alta y basal sin O2;
la pareja basal se repite a mitad de paso. Cinco pulsos 20 Hz de 1 ms y 0,2 A/m²
desde 100 ms, dt 2,5/1,25 µs, muestras cada 0,5 ms. La referencia alta prescribe
ATP=0,8, ADP=1,22, Pi=4,22 mM: conserva adenilatos/P respecto al estado bajo,
pero no H/O. No se simula ni se oculta un evento de recarga entre esos estados.

El criterio principal exige menor máxima deriva de Na_i/K_o en reposo y mayores
fracciones recuperadas frente a energía equivalente sin clausura, entre 350 ms
y 2 s. H0 y cargas indeterminadas se informan, no hacen fallar el software.
Una convergencia fallida sí invalida la interpretación y conserva su informe.
Python verifica química, ciclos firmados, afinidad, corrientes de cada ion,
parámetros congelados, igualdad entre brazos y convergencia. La pareja legacy
debe preservar exactamente sus CSV frente al experimento anterior en la misma
plataforma. `analysis.json`, `pump.csv`, `activity.csv` y metadatos se archivan
como evidencia de CI; las trazas extensas permanecen fuera de Git.

TDD y revisión independiente detectaron cancelación cerca del frenado, capacidad
ajustada nula y verificaciones faltantes entre condiciones. Las pruebas cubren
inversión aislada, protones/agua, rechazo transaccional, límites de sustratos,
concentración estándar y balance detallado. Se aplicaron Skills reales de
planificación/TDD/depuración/revisión/verificación de Superpowers, formulación,
literatura y registro de Science Superpowers y `scientific-critical-thinking`.

## Límites y fuentes

La bomba es consistente con su reacción representativa. La red completa aún no
tiene cierre termodinámico: la sintasa conserva carga fija, los ensayos mezclan
condiciones, y electroneutralidad absoluta, Mg, glía, perfusión, osmótica y volumen
dinámico siguen pendientes. Una célula cerrada con reservas finitas no puede
mantener actividad indefinidamente. Dos segundos no prueban homeostasis crónica
ni capacidades mentales. Windows puede bloquear ejecutables (4551); CI Linux
reproduce las comprobaciones sin cambiar esa directiva.

Fuentes: [Roux 2025](https://doi.org/10.1021/acs.jpcb.5c04069),
[IUPAC 1994](https://doi.org/10.1351/pac199466081641),
[Rosing y Slater 1972](https://doi.org/10.1016/0005-2728(72)90116-8),
[Hodgkin y Huxley 1952](https://doi.org/10.1113/jphysiol.1952.sp004764).

## Resultados verificados y criterio principal

[CI Linux aprobado](https://github.com/kevxngg/ultron/actions/runs/46560563946),
código `783208360f9b3fd5f33200900e55ea86f3d8e126`: 206 pruebas Rust, 26 Python,
todos los ejemplos/validadores previos y las doce trayectorias nuevas.
La pareja legacy conserva exactamente sus CSV. Se archivaron los parámetros,
recuentos y `analysis.json` en el artefacto `basal-pump-evidence` del mismo CI.

Las derivas son máximas desviaciones absolutas en reposo respecto al estado
inicial. Las fracciones recuperadas usan la diferencia tren-reposo entre
350 ms y 2 s; no son porcentajes de recuperación del cerebro ni de validación.

| Condición | Deriva Na_i, mM | Deriva K_o, mM | Fracción Na recuperada | Fracción K recuperada | ATP final del tren, mM |
|---|---:|---:|---:|---:|---:|
| Legacy v0.16 | 2,642656 | 1,628875 | 5,1796 % | 5,7797 % | 0,816837 |
| Reversible, energía baja | 2,180359 | 1,225794 | 6,9535 % | 7,4017 % | 0,912222 |
| Energía alta sin clausura | 2,595537 | 1,590744 | 5,4542 % | 6,0287 % | 1,597804 |
| Basal de energía alta | 0,119935 | 0,109500 | 1,3590 % | 3,2695 % | 1,934210 |
| Basal sin O2 | 0,060859 | 0,055510 | 2,0905 % | 3,9522 % | 0,988836 |

**El criterio principal registrado NO se cumple:** se reduce la deriva basal
de ambos iones, pero no aumenta su fracción recuperada. Frente a energía alta
sin clausura, la deriva disminuye 95,379 % en Na_i y 93,116 % en K_o. La
capacidad condicionada resulta 5,414533e-7 mol/(m² s), con gNa_background
0,467786 S/m² y gK_background=0; no se cambian después de observar los resultados.

El impacto absoluto persistente del tren también es menor: a 2 s, delta Na_i
es 0,709149 frente a 0,772838 mM y delta K_o 0,689746 frente a 0,755015 mM.
Eso no rescata la hipótesis principal: la carga a 350 ms también era distinta,
y la fracción eliminada y el bombeo adicional posterior son menores. Los ciclos
adicionales de bomba entre 350 ms y 2 s son 6,736676e-18 mol frente a
1,517338e-17 mol en el control sin clausura. Un punto basal correcto no identifica
la reserva dinámica de bombeo ni su curva de activación por Na_i.

El modo reversible de energía baja produce un pico en reposo y seis durante
el protocolo, frente a cinco y cero en las otras condiciones. Muestra un
transitorio del estado inicial energético/iónico, no actividad cognitiva.
Sin O2 hay ATP de reservas y fosforilación a nivel de sustrato, pero síntesis
respiratoria cero; el inventario inicial alto y 2 s no prueban tolerancia sostenida
a anoxia. No se ocultaron estos controles ni se ajustaron parámetros para mejorarlos.

La mitad de paso reproduce la conclusión: diferencia máxima de Vm 3,955e-10 V,
máxima diferencia normalizada de pools 9,818e-8; ambos límites registrados pasan.
También pasan química, carga, protones, ATP/Pi, cinéticas, corrientes y disipación
de la bomba. Son verificaciones del modelo, no validación biológica externa.

Siguiente prioridad: restringir conjuntamente conductancias pasivas, capacidad
y sensibilidad al Na_i de la bomba con datos de condiciones compatibles y
medidas fuera del punto basal. No escoger un miembro de la familia de clausuras
por producir una mejor curva de recuperación. La recuperación sostenida y el
cierre termodinámico de toda la red permanecen pendientes.
