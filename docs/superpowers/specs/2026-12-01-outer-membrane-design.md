# v0.19: transporte pasivo citosol–IMS con contraión finito

## Alcance y decisiones

Atender A5 de AUDIT_V018 sin cambiar LDH, lanzaderas, sintasa ni calibración
energética. La autorización del usuario para desarrollo autónomo cubre las
decisiones de implementación; no se interpreta como aprobación biológica.

Se compararon (1) igualar pH algebraicamente, (2) añadir un capacitor externo
y flujos iónicos independientes, (3) eliminar el potencial externo mediante
una clausura ambipolar de corriente cero. Se adopta (3): conserva transporte
finito y evita resolver la escala eléctrica rápida de la membrana externa.
(1) impondría equilibrio; (2) requiere geometría/capacitancia y más especies no
identificadas. No se representa VDAC como un antiportador molecular H/K.

## Ecuaciones y contrato

Dos vías pasivas de H+ y K+ con potencial externo eliminado. Para cada ion:
L_j = G_j logmean(c_c,j,c_i,j), X_j = ln(c_c,j/c_i,j),
J_j = L_j (X_j + phi), phi = -(L_H X_H + L_K X_K)/(L_H+L_K).
Por tanto J_H = L_H L_K/(L_H+L_K) (X_H-X_K) = -J_K.
G tiene unidades m³/s; J mol/s; phi=F(V_c-V_i)/RT es adimensional.
logmean(a,b)=(a-b)/(ln a-ln b), con límite a cuando a=b.
La disipación RT J_H(X_H-X_K) es no negativa. Es una reducción de
Nernst–Planck con medias logarítmicas, no una cinética medida de VDAC.

Un estado RK4 adicional, e=integral J_H dt, se suma a H total del IMS y K
citosólico, y se resta a H total citosólico y K del IMS. K_IMS comienza como
[K]_c,0 V_IMS, una reserva adicional declarada. Matriz, capacitor interno y
carga plasmática no reciben e: cada flujo externo intercambia cargas iguales.
Los tres tampones siguen su equilibrio finito existente. Todos los estadios
RK4 usan las nuevas reservas. Rechazar agotamiento, no recortar ni reiniciar.

API: OuterMembrane {proton_conductance_m3_s, potassium_conductance_m3_s,
initial_potassium_mol}; validate y rate_mol_s(h_c,h_i,k_c,k_i).
CoupledNeuron::with_outer_membrane, sólo antes de avanzar y con transporte
matricial explícito. Snapshot expone configuración/estado/tasa/potencial
eliminado mediante Option<OuterMembraneSnapshot>. Opción ausente conserva
v0.18; G=0 conserva todas las trayectorias previas.

## Parámetros y fuentes

No hay una permeabilidad H+ de VDAC calibrada para este fixture a 279,45 K.
El estudio usa una estimación geométrica condicional, no parámetros medidos
en neurona: membrana esférica rodeando V_m+V_IMS, poros cilíndricos r=1 nm,
longitud=5 nm, densidad=5000/µm². D_K(298 K)=1,95e-9 m²/s,
D_H(298 K)=9,3e-9 m²/s; ambos escalados por T/298,15 ·0,8900/1,463 y por
0,6 dentro del poro. G=D N pi r²/longitud. Se registran factores 0,1 y 10
como incertidumbre; ningún factor se elige según ATP observado.

Choudhary et al., *The electrostatics of VDAC: implications for selectivity and
gating*, J Mol Biol (2010), https://doi.org/10.1016/j.jmb.2009.12.006:
modelo PNP y D_K; reducción de difusión intraporo. Hoogenboom et al.,
*The supramolecular assemblies of voltage-dependent anion channels in the
native membrane*, J Mol Biol (2007), https://pubmed.ncbi.nlm.nih.gov/17439818/:
organización heterogénea; no establece densidad neuronal uniforme.
Porcelli et al. (2005), https://doi.org/10.1016/j.bbrc.2004.11.105:
IMS y citosol pueden tener pH diferente. D_H es valor acuoso convencional
sin comprobación primaria directa aquí: fuente de incertidumbre explícita,
no dato neuronal. Temperatura de difusión protónica no obedece necesariamente
Stokes–Einstein. Se exportan todos los parámetros; no se afirma calibración.

Limitaciones: sólo H/K; sin Cl externo, Donnan/macromoléculas, movilidad de
tampones, heterogeneidad de crestas o gating de VDAC. Electroneutralidad local
es clausura de incrementos, no solución de electroneutralidad absoluta.
phi es sólo el potencial eliminado del subsistema H/K: ANT/PiC/AGC siguen
accediendo directamente a metabolitos citosólicos sin reservas IMS explícitas.
Sus corrientes externas no se resuelven aquí: no se afirma cierre físico
completo de la membrana externa ni cierre energético global.

## Verificación y análisis

TDD: equilibrio, sentido inverso, flujo nulo sin contraión, disipación,
conservación H/K, corriente cero, acoplamiento a Nernst/PiC, rechazo atómico
y convergencia. Python recalcula ley, tres balances protónicos, K total
incluido IMS y ambos capacitores; prueba mediante perturbaciones deliberadas.
Estudio emparejado 10 s, protocolo v0.18 y clausura Cl intracelular en todas
las ramas. Congelar criterio antes de nuevos resultados. Ejecutar todos los
ejemplos/validadores existentes y nuevos en CI. Un commit por archivo.
