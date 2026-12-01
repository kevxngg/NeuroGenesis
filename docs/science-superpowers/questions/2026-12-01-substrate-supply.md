# Suministro de O2/glucosa y recuperación iónica

## Pregunta
¿Un borde físico de O2 y glucosa (intercambio de Fick agrupado, sin reinicios)
mantiene el suministro de ATP de la célula basal v0.17 durante 10 s, y permite
que la desviación tren-reposo de Na_i y K_o siga disminuyendo después de 2 s,
mientras la célula cerrada agota su O2?

## Hallazgo de auditoría que la motiva
En las trayectorias publicadas de v0.16 y v0.17 el O2 citosólico cae de 0,2 mM
a 1e-5 mM (referencia v0.16) y a 0,0054 mM (basal v0.17) en 2 s, y el ATP ya
disminuye después de ~1 s. La LDH está deshabilitada (lactato cero), por lo que
sin O2 no hay regeneración anaerobia de NAD. Los informes no lo mencionan: las
fracciones de recuperación se midieron mientras el suministro energético colapsaba.
Una célula cerrada no puede sostener ATP más allá de ~2 s con estos recursos.

## Mecanismo y alternativas
J = G (C_borde - C_celda), con G = D_eff A / L. Alternativas: (1) ampliar las
reservas iniciales (desplaza el agotamiento, no lo resuelve); (2) fijar O2
(es un reinicio encubierto); (3) borde difusivo con parámetros físicos (elegido).
Se mueven sólo glucosa y O2, a favor de su gradiente; no se exportan CO2,
piruvato ni lactato, y no se modelan GLUT ni la sangre.

## Fuentes primarias y alcance
- Tsai et al. 2009, J Neurosci 29:14553, DOI 10.1523/JNEUROSCI.3287-09.2009:
  distancia media soma-microvaso ~15 µm en corteza murina (L).
- Syková y Nicholson 2008, Physiol Rev 88:1277, DOI 10.1152/physrev.00027.2007:
  fracción extracelular ~0,2 y tortuosidad ~1,6 (glucosa en el espacio extracelular).
- Silver y Erecińska 1994, J Neurosci 14:5068, DOI 10.1523/JNEUROSCI.14-08-05068.1994:
  glucosa extracelular cerebral del orden de 1-2 mM; justifica el borde de 1 mM.
- Longsworth 1953, J Am Chem Soc 75:5705, DOI 10.1021/ja01118a065: difusión
  de azúcares a 25 °C (D glucosa ≈ 6,73e-10 m²/s; valor no verificado aquí
  contra el texto completo).
- D(O2, 25 °C) ≈ 2,10e-9 m²/s: valor habitual; la fuente primaria no pudo
  verificarse en esta sesión. Por eso se registra una sensibilidad G_O2 x0,01.
- Escalado de Stokes-Einstein a 279,45 K con viscosidad del agua 0,8900/1,463
  mPa·s (IAPWS 2008); se sabe que O2 se desvía de Stokes-Einstein.

El borde O2 de 0,2 mM coincide con la reserva inicial del fixture y supera el O2
tisular cerebral (~0,03-0,05 mM); no es una medida de esta célula. Con la
semisaturación de 0,01 mM ambos valores saturan la respiración.
Unidad: trayectoria determinista. Sin p-valores. No es validación fisiológica.
