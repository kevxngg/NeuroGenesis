# ATP e iones durante actividad repetida

## Pregunta y diseño
¿El modelo celular v0.15, sin cambiar capacidades enzimáticas, reduce después
de cinco pulsos la desviación de Na intracelular y K extracelular respecto a un
control de reposo con idénticos recursos y tiempo transcurrido?

Unidad: una trayectoria determinista, no un animal ni una réplica biológica.
H0: al menos una desviación no disminuye; H1: disminuyen ambas. Medir cantidades
en mol, concentraciones en mol/m³ (numéricamente mM), ENa/EK en V, ATP citosólico
y matricial, producción acumulada, ANT y ciclos de bomba. No equiparar
repolarización eléctrica con recuperación de inventarios.

## Contexto y alternativas
El motor ya integra RK4, iones finitos, bomba dependiente de ATP, glucólisis,
respiración, protones, sintasa, ANT/PiC y lanzaderas con GOT2 inversa parcial.
Alternativas: (1) medir ese sistema con reposos emparejados; (2) ajustar bomba o
capacidades; (3) añadir reservorios externos/glía. Se adopta (1): permite detectar
límites existentes sin confundir un ajuste con una predicción. (2) requiere datos
compatibles aún ausentes; (3) cambia el sistema físico e introduce flujos de borde.

## Literatura primaria y alcance
- Hodgkin y Huxley 1952, DOI 10.1113/jphysiol.1952.sp004764:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC1392413/
  Mantener las tasas originales a 6,3 °C; no interpretar como neurona humana.
- Gulledge et al. 2013, DOI 10.1523/JNEUROSCI.0220-13.2013:
  https://pubmed.ncbi.nlm.nih.gov/23926257/
  La bomba contribuye a la respuesta posterior a actividad en neuronas piramidales.
  Motiva separar carga iónica y voltaje; no aporta aquí una constante para calibrar.
- Rangaraju, Calloway y Ryan 2014, DOI 10.1016/j.cell.2013.12.042:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC3955179/
  La actividad impone demanda y reposición local de ATP en terminales sinápticas.
  Nuestro modelo omite Ca, vesículas y regulación metabólica dependiente de Ca;
  no debe reproducir cuantitativamente esos tiempos ni costes sin implementarlos.

No hay tamaño de efecto transferible a esta célula sintética; se informa el
efecto determinista y convergencia, sin p-valores ni potencia estadística.
Confusores: arranque mitocondrial, deriva basal, reservas iniciales, estímulo
electródico externo y condiciones heterogéneas de calibración. Controlar mediante
reposos emparejados, registro completo de reservas y carga inyectada; reconocer
que no existe cierre termodinámico global ni homeostasis basal calibrada.

Autorización: la solicitud del usuario define el objetivo y pide ejecución
autónoma. Las decisiones técnicas anteriores son del implementador. El borrador
pendiente en el checkout antiguo se preserva usando el checkout limpio de Ultron.
