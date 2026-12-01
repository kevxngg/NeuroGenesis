# Puentes causales entre escalas

Las disciplinas no se estudian por separado: cada escala entrega a la
siguiente variables físicas concretas, y cada flecha es un punto de
intervención. Bloquear o fijar la variable de origen debe suprimir el efecto
de destino; si no lo hace, el puente no existe en el modelo.

Etiquetas: **[U]** ya implementado en Ultron, **[B]** apoyado por la
literatura y pendiente, **[S]** hipótesis especulativa pero comprobable.

## Cadena principal

```
física y química (potenciales redox, ΔG, constantes)                      [U]
  → metabolismo y bioenergética (ATP, NADH, pmf)                           [U]
  → bomba Na/K, gradientes iónicos, potencial de membrana                  [U]
  → excitabilidad y fiabilidad del potencial de acción                     [U]
  → entrada de Ca, liberación de transmisor (reciclado limitado por ATP)   [B]
  → plasticidad dependiente de Ca                                          [B]
  → consolidación dependiente de síntesis proteica y energía               [B]
  → memoria                                                                [B]
  → estado interno: impulso interoceptivo (energía) y neuromoduladores     [B]
  → aprendizaje de tres factores, confianza y modelos propio/ajeno         [B]
```

## Ramas que la cadena principal no cubre

| Puente | Variable que cruza | Predicción comprobable | Etiqueta |
|---|---|---|---|
| Metabolismo → voltaje → expresión génica | ATP → Vmem → Ca y transcripción | Bajar el aporte de ATP desplaza fronteras de destino celular | [S] |
| Metabolitos → cromatina | acetil-CoA, NAD+/NADH, SAM | El estado redox cambia la estabilidad de atractores génicos | [S] |
| Gradientes + red génica → tipo celular → canales | morfógenos → identidad → repertorio de canales | El desarrollo determina los parámetros HH en vez de elegirlos | [B] |
| Actividad espontánea + plasticidad → cableado | ondas retinianas → mapas | Barajar las ondas destruye la topografía | [B] |
| Maduración E/I → periodo crítico | conductancia GABA | La ventana de plasticidad se desplaza con GABA | [B] |
| Termodinámica → límites de precisión | producción de entropía, TUR | La precisión de gradientes y decodificación está acotada por la energía disipada | [S] |
| Coste energético → capacidad de memoria | ATP por consolidación | Hay un máximo de memoria consolidada por unidad de energía | [S] |
| Escasez de energía → codificación | ATP → corrientes AMPA | Menos ATP: frecuencia conservada, selectividad más ancha (Padamsey 2022) | [B] |

## Uso

Cada puente nuevo se implementa con su intervención de control desde el
principio. Los puentes [S] son candidatos naturales a contribuciones propias
si superan la [escalera de evidencia](../DISCOVERIES.md).
