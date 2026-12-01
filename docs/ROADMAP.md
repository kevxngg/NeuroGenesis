# Programa Ultron: de los fundamentos al cerebro y la mente

## Objetivo y método

Construir y estudiar mecanismos físicos, químicos, celulares y neuronales para
experimentar con funciones cognitivas y conducta. El alcance incluye percepción,
atención, memoria, aprendizaje, emoción, motivación, razonamiento, lenguaje,
identidad y metacognición. Una función en esta lista es un objetivo de
investigación, no una capacidad ya implementada.

El sistema será multiescala: los niveles inferiores aportan restricciones y
parámetros a modelos efectivos superiores. Actualmente existen experimentos
por escala, no una simulación unificada desde partículas hasta cognición.

## Estado real de v0.22.0

v0.22 muestra con dos estudios registrados que la energía de la respiración
no limita el ATP del modelo: puerta fija 210–230 kJ/mol, 0,31 %; puerta con
potenciales redox reales, +0,007 % ([RESPIRATION.md](RESPIRATION.md)). En v0.21
la sintasa reversible y sus controles separaron dos intervenciones de
cinética/energética: S-R = 0,328422 mM y F-G = 0,010263 mM a 10 s.
La recuperación Na/K sigue siendo parcial y el reposo deriva; no hay
homeostasis sostenida demostrada ni cierre termodinámico global. Desde v0.23
la prioridad es la neurona y la sinapsis (puntos 4 a 6 del orden de
continuación), con un modelo efectivo de ATP derivado del metabolismo
detallado. Resultados y límites en
[SYNTHASE_FACTORIZATION.md](SYNTHASE_FACTORIZATION.md).

**Inicial**: mecanismo ejecutable con pruebas en un dominio limitado.
**Parcial**: sólo existe una parte del apartado. **Pendiente**: sin implementación.
Ningún apartado equivale a una reproducción biológica completa.

El proyecto está en fase de prototipo científico, principalmente de bioenergética
y electrofisiología celular. La cadena metabolismo → ATP → bomba → gradientes →
voltaje ya se ejecuta y verifica. Sinapsis, microcircuitos y STDP existen como
experimentos limitados, todavía separados de esa cadena metabólica. No hay
regiones cerebrales funcionales, tareas cognitivas ni funciones de mente demostradas.
26 de los 40 apartados (65 %) tienen alguna implementación inicial o parcial.
Es una medida de cobertura; el porcentaje global de terminación no está definido.
Los apartados no tienen igual tamaño y muchos objetivos aún requieren definir y
contrastar modelos científicos. Ver [porcentajes y criterios](PROJECT_STATUS.md).


| # | Apartado | Estado | Evidencia actual / trabajo restante |
|---:|---|---|---|
| 1 | Constantes físicas | Inicial | SI y CODATA |
| 2 | Partículas subatómicas | Parcial | Propiedades efectivas; sin fuerzas nucleares |
| 3 | Electroestática | Inicial | Coulomb, signos y simetría |
| 4 | Dinámica de partículas | Inicial | Verlet, conservación y errores transaccionales |
| 5 | Mecánica cuántica | Parcial | Hidrógeno 1s/2s; falta solver multielectrónico |
| 6 | Orbitales y configuraciones | Parcial | Pauli/Hund y Slater s/p; faltan funciones espaciales generales |
| 7 | Elementos e isótopos | Parcial | Conteo isotópico y once referencias; falta estabilidad |
| 8 | Ionización y afinidad | Parcial | Primera ionización NIST; faltan afinidades y procesos dinámicos |
| 9 | Enlaces | Pendiente | Elegir HF/DFT o potenciales calibrados; validar energías y geometrías |
| 10 | Moléculas | Parcial | Composición y balance; sin formación dinámica de enlaces |
| 11 | Agua y electrolitos | Parcial | Nernst/GHK, trazador y flujos Na/K/Cl acoplados; falta solvente molecular |
| 12 | Aminoácidos | Parcial | Asp/Glu en transaminación finita; faltan otros aminoácidos, estructura y regulación |
| 13 | Proteínas y enzimas | Parcial | Actividad MDH/GOT/GPD y transportadores E·kcat; faltan estructura, unión, expresión y regulación |
| 14 | Lípidos | Pendiente | Composición y organización de membranas |
| 15 | Carbohidratos | Parcial | Glucosa y glucólisis agregada; faltan enzimas y otras rutas |
| 16 | ADN y ARN | Pendiente | Expresión y regulación |
| 17 | ATP y metabolismo | Parcial | Consumo, reciclaje y producción desde combustible/O2; faltan complejos y calibración |
| 18 | Membranas | Parcial | Voltaje, canales, gradientes y bomba acoplados; sin bicapa molecular |
| 19 | Orgánulos | Parcial | ATP/ADP/Pi, NAD, Q, intermediarios MAS/GPS y enzimas cinéticas; faltan estructura, complejos y calibración |
| 20 | Células biológicas | Parcial | Compartimentos iónicos fijos, ATP y diagnóstico de recuperación tras trenes; faltan homeostasis completa y volumen dinámico |
| 21 | Neuronas y glía | Parcial | Membrana HH; faltan morfología, tipos y glía |
| 22 | Canales iónicos | Parcial | Compuertas efectivas Na/K; faltan Ca y canales estocásticos |
| 23 | Impulsos eléctricos | Inicial | Disparo, hiperpolarización y bloqueo de Na |
| 24 | Neurotransmisores | Pendiente | Síntesis, liberación, difusión y recaptación |
| 25 | Receptores | Parcial | Conductancia efectiva; sin unión molecular ni cascadas |
| 26 | Sinapsis | Parcial | Eventos con reversión; faltan vesículas y calcio |
| 27 | Neuroplasticidad | Parcial | STDP aislada; falta acoplarla al circuito |
| 28 | Microcircuitos | Inicial | HH con retardo, excitación e inhibición |
| 29 | Redes neuronales biológicas | Parcial | Motor pequeño; falta escalado y homeostasis |
| 30 | Regiones cerebrales | Pendiente | Corteza, hipocampo, ganglios basales y cerebelo con tareas |
| 31 | Sistemas cerebrales | Pendiente | Sistemas sensoriales, motores, regulación y sueño |
| 32 | Sensación, percepción y atención | Pendiente | Codificación, discriminación y selección |
| 33 | Memoria | Pendiente | Retención y recuperación medidas; STDP sola no basta |
| 34 | Aprendizaje | Parcial | Regla local aislada; faltan tareas y evidencia de mejora |
| 35 | Emoción y motivación | Pendiente | Hipótesis ligadas a homeostasis, valoración y conducta |
| 36 | Pensamiento, lenguaje y razonamiento | Pendiente | Representaciones, tareas y evaluación |
| 37 | Creencias y personalidad | Pendiente | Definir mecanismos y constructos contrastables |
| 38 | Identidad y metacognición | Pendiente | Seguimiento del estado propio e incertidumbre |
| 39 | Conducta autónoma y social | Pendiente | Entorno, acción, consecuencias y adaptación |
| 40 | Investigación de conciencia | Pendiente | Hipótesis y mediciones; no inferir experiencia por complejidad |

## Orden de continuación

1. Energía, cinética y concentraciones: ionizaciones sucesivas, afinidades,
   reacciones reversibles y transporte con conservación.
2. Ampliar la bomba Na/K y su presupuesto de ATP con termodinámica, cinética,
   energía libre reversible, complejos respiratorios y transporte de otros metabolitos,
   ampliando las rutas efectivas de combustible y las condiciones de compartimentos.
   El gradiente protón-motriz y la ATP sintasa efectivos ya están conectados;
   ATP/ADP/Pi y protones de matriz/citosol ya están separados con ANT/PiC.
   NAD/NADH locales y MAS/GPS efectivos ya conectan el poder reductor citosólico
   con la respiración. Ocho pasos enzimáticos/de transporte e intermediarios
   finitos ya se integran opcionalmente. Faltan regulación, estructura de proteínas,
   Q compartida por todos los complejos y calibración cinética neuronal conjunta.
   MDH1/GPD1 tienen restricciones parciales de ensayos hepáticos; MDH2 tiene
   una opción de corazón porcino con pH, manteniendo el proxy antiguo como control.
   El perfil MAS no sostiene ATP en el control de 200 ms; falta contrastar
   MDH2 humana, demás etapas, abundancias, arranque y capacitancia antes de inferir
   función fisiológica. El diagnóstico causal está en [MDH2](MDH2_CALIBRATION.md).
   Ver [calibración parcial](ENZYME_CALIBRATION.md).
   GOT1/GOT2 tienen perfiles humanos parciales: faltan afinidades inversas GOT2,
   PLP y conciliación entre condiciones; el perfil conjunto aún queda bajo el
   umbral de ATP a 200 ms. La restricción inversa GOT2 mejora con un Km humano;
   al extender a 1 s aparece ATP hacia 383 ms. Ver
   [arranque y GOT2 inversa](GOT2_REVERSE_CALIBRATION.md).
3. Ampliar el acoplamiento de `coupled` con termodinámica, volumen y tampones,
   y conectar sus células al motor de circuitos. La conservación, positividad
   y convergencia de la primera versión ya se comprueban; HH fijo sigue como control.
4. Calcio, receptores y liberación; conectar STDP al circuito especificando
   retardos y eventos simultáneos.
5. Plasticidad corta, homeostasis, glía y compartimentos neuronales.
6. Tareas de circuitos antes de nombrar las capacidades memoria o atención.

En paralelo, evaluar herramientas científicas existentes para estudios
moleculares localizados antes de desarrollar un solver propio. Disponer de
HH no completa enlaces, proteínas ni células.

## Contrato de las entregas

Documentar ecuaciones, unidades, datos, supuestos, interfaces y límites.
Comprobar referencias independientes y convergencia cuando corresponda.
Incluir controles de mecanismo, como bloquear sodio o desconectar sinapsis.
Publicar experimentos reproducibles y un commit por archivo modificado.
