---
name: tesis_capitulo8_figuras
description: Las 8 figuras del Capítulo 8 (precesión + deflexión) generadas en Python y Mathematica (15-09-2026): parámetros usados, metodología, archivos entregados, desviación deliberada de los parámetros por defecto del proyecto.
type: project
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---

## Qué se pidió
Tras dar ideas de gráficos para el Capítulo 8 (que solo tenía 2 de sus 4
pruebas anunciadas y cero figuras), el usuario pidió: "hazlos todos, en
python con las especificaciones ya sabidas, sin grid, con fuente Garamound
etc, tambien quiero un notebook de wolfram mathematica .nb con los mismos
gráficos". Luego, a mitad de la generación, pidió que las figuras Python se
entreguen en PDF (vectorial) además de PNG, para poder editar trazos en
Illustrator.

## Parámetros usados -- DESVIACIÓN DELIBERADA de [[tesis_parametros_defecto]]
El default del proyecto (M=1,Q=0.8,gamma=0.05,q=0.5,Qe=0.48,Qm=0.64) es
para el caso DIÓNICO general. El Capítulo 8 entero exige Q_m=0 (BH
puramente eléctrico, Q≡Qe) para que el movimiento sea exactamente
ecuatorial con cualquier q -- así que los valores diónicos del default no
aplican tal cual aquí. Además, la fenomenología central de las figuras de
precesión (ventana de estabilidad acotada por dos radios inestables, a
diferencia de Schwarzschild) es el ejemplo de campo débil que el propio
capitulo8.tex ya trae verificado en el texto: M=1, Q=0.3, gamma=0.001,
J=3.6, q=0 (con q variado en {-0.2,...,0.2} en las Figuras 4 y 5 para
mostrar el efecto de la carga). Usé ese mismo set (M=1,Q=0.3,gamma=0.001)
para las 8 figuras completas, por continuidad y porque con gamma=0.05
(default) el termino de quintaesencia es mucho más fuerte y no
necesariamente preserva la misma estructura de ventana de estabilidad. Si
el usuario prefiere las 8 figuras con los parámetros diónicos por defecto
(interpretando Q=0.8 como Qe con Qm=0), avisó para regenerarlas.

## Las 8 figuras (Python: matplotlib, EB Garamond para texto, mathtext cm
para fórmulas, sin grillas, minus ASCII en vez de unicode -- ver
`fig8_common/style.py`)
1. `fig1_potencial_efectivo` -- V_+(r) con las 3 órbitas circulares
   (4.45 inestable, 9.16 estable, 36.92 inestable) y la ventana sombreada.
2. `fig2_delta_phi_vs_r0` -- Delta_phi(r0) cerrada (ec. 8.7) vs. puntos de
   integración numérica directa de la órbita perturbada (dE=1e-5); acuerdo
   <0.1% en los 3 puntos que convergieron.
3. `fig3_trayectoria_precesion` -- órbita (x,y) con dE=1e-3 (excentricidad
   visible), 5.4 períodos radiales, coloreada por parámetro afín.
4. `fig4_frecuencias_epiciclicas` -- Omega_phi, Omega_r vs r0 en la rama
   estable para q en {-0.2,...,0.2}.
5. `fig5_deflexion_vs_b` -- delta_phi(b) para varios q, con b_C marcado
   por curva y la referencia clásica 4M/b.
6. `fig6_raices_vs_b` -- r_D,r_F,r_f,r_4 vs b, colisión en b_C=5.140
   (q=0; b_C(q) también reportado en Fig.5, coincide con 3sqrt(3)M en el
   límite Schwarzschild puro a precisión de máquina).
7. `fig7_trayectoria_foton` -- trayectorias (x,y) deflectadas, q=0 vs
   q=0.15, con evento de parada en el punto de retorno (u'=0).
8. `fig8_verificacion_deflexion` -- forma cerrada F(psi,k) vs cuadratura
   numérica regularizada (r=r_D+t^2); diff máxima ~1e-5, igual orden que
   verify10b_deflection_fixed_integration.py.

Todas las fórmulas usadas ya estaban verificadas en la revisión del
15-09-2026 (ver [[tesis_revision_matematica_15sep]]); durante la
implementación de las figuras se detectó y corrigió un bug latente NO
reportado antes: `delta_phi_precesion`/`DeltaPhiFun` usaban E0=0
hardcodeado en vez de E0=V_+(r0,...) real -- inofensivo mientras q=0 (el
término E0 se multiplica por q en R''(r0)), pero incorrecto si se
reutilizara con q!=0 sin pasar E0 explícito. Corregido en ambos lenguajes
con una guarda que aborta si q!=0 y no se pasa E0.

## Notebook Mathematica
`cap8_figuras_wolfram.nb`, escrito a mano (sin wolframscript disponible
para ejecutarlo), 28 celdas (Title/Text/Section/Input), balance de
paréntesis/llaves/strings verificado con un checker propio que sí maneja
comillas anidadas correctamente (el `check_wolfram_syntax.py` de la skill
da falsos positivos con comillas escapadas dentro de BoxData -- limitación
conocida de esa herramienta, no del notebook). Corrige un error real que
casi se cuela: usar `E` (energía) como nombre de variable colisiona con la
constante protegida de Mathematica `E` (Euler) -- renombrado a `En` en
todo el notebook. b_C se calcula vía `Resultant[P4,P4',r]==0` (discriminante)
en vez de portar a mano el escaneo+bisección de Python -- validado contra
sympy que da los mismos b_C que Python (incl. límite 3sqrt(3) para
Schwarzschild).

## Entregado
`cap8_figuras.zip` (8 figuras en .pdf+.png+.py, `fig8_common/{physics,style}.py`
compartido, `cap8_figuras_wolfram.nb`) vía SendUserFile, más el .nb suelto.
