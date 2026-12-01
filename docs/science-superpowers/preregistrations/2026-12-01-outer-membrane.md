# Preregistro: vía H/K externa y ATP a 10 s (v0.19)

Congelación: primer commit individual de este archivo; no modificarlo después.
Pregunta: ../questions/2026-12-01-outer-membrane.md.
Diseño: ../../superpowers/specs/2026-12-01-outer-membrane-design.md.
Plan: ../../superpowers/plans/2026-12-01-outer-membrane.md.

## Hipótesis y comparación

H1: la vía H/K externa pasiva sostiene ATP de reposo y permite recuperación
parcial de Na_i y K_o a 10 s. H0: alguno de esos componentes no se cumple.
No implica recuperación completa, validación fisiológica ni cierre global.
Fixture supplied_icl v0.18 en todas las ramas; misma clausura Cl intracelular,
enzimas y bomba. K_IMS inicial=[K]_c,0 V_IMS también en control G=0.
Sin LDH ni ajustes de bomba/sintasa/energía a partir de los resultados.

## Protocolo fijo

10 s, RK4 dt=2,5 µs, muestras 1 ms; cinco pulsos 0,2 A/m² de 1 ms a
100/150/200/250/300 ms. Rest/train para blocked (ambos G=0), open (nominal),
low (ambos G x0,1), high (ambos G x10), no_o2 (nominal con borde O2 cero;
mismo O2 inicial). Repetir open rest/train a 1,25 µs: doce trayectorias.
Sin selección posterior de condiciones ni parada anticipada por éxito.

Nominal: esfera de volumen V_m+V_IMS; A=4 pi (3V/(4pi))^(2/3).
N=A ·5000e12 m^-2, r_poro=1e-9 m, longitud=5e-9 m.
D_H=9,3e-9 y D_K=1,95e-9 m²/s multiplicados por
0,6 ·(279,45/298,15)·(0,8900/1,463); G_j=D_j N pi r²/longitud.
Estimaciones condicionales con evidencia heterogénea y D_H no verificado
en fuente primaria; low/high exploran incertidumbre sin elegir el ganador.

## Decisión exacta

Criterio principal open frente blocked:
P1: ATP_rest(10 s) >= 0,5 max_t ATP_rest(t) y > ATP_blocked_rest(10 s).
P2: para Na_i y K_o, |train-rest| a 10 s < a 0,35 s, con carga a 0,35 s
>1e-24 mol. No exige mejorar fracción frente blocked: se evalúa sostener
energía con recuperación parcial, no acelerar la bomba. Informar aparte
la diferencia de fracciones entre ramas, sin reinterpretarla como primaria.
Supported sólo con P1/P2 y verificaciones/convergencia aprobadas;
not_supported si falla un componente medido; indeterminate si falta endpoint
sin otro fallo medido; unverified_convergence si falla convergencia.

Convergencia en todas las muestras comunes: max |delta Vm| <0,2 mV;
max diferencia normalizada de todos los pools químicos, seis pools iónicos
y K_IMS <0,001; denominador max(inicial, ambos valores actuales, 1e-24 mol).
Un paso rechazado conserva prefijo/failure y cuenta como incompleto, nunca
como recuperado. Guardar informe incluso con hipótesis no apoyada.

## Verificación y secundarios

Python recalcula ley, disipación, corriente H/K cero, integral de e,
K_i+K_o+K_IMS, tres reservas H con tampones, CHNOP, carga y capacitores,
cinéticas existentes, frontera, protocolo y parejas. Comprobar G contra
derivación y parámetros fijos. Tests construidos de signos, corrupción H/K
y clasificación. No hay p-valores ni réplicas biológicas: modelo determinista.

Secundarios descriptivos: pH de los tres compartimentos, Pi matricial, psi,
phi H/K (no potencial OMM completo), NAD citosólico, ATP tren, f2/f10,
tau efectiva, consumo O2/ATP y tasa PiC. low/high/no_o2 sólo sensibilidad.

Factibilidad: las doce trayectorias v0.18 de igual duración/dt se ejecutaron
(~20 min); tests/recorridos cortos verifican el nuevo integrador sin inspeccionar
endpoints nuevos antes de congelar. Si hay rigidez/pasos rechazados se informa;
no retocar parámetros registrados. Toda desviación se documenta aparte y
vuelve exploratoria la parte afectada. Registros anteriores permanecen intactos.
