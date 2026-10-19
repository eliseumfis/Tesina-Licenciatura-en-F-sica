---
name: tesis_flujo_trabajo
description: Hoja de ruta completa (fases 0-10 + continuación Fase 6 + notebooks companion de fotones y de partículas cargadas + figuras OFK/OSK 2D y 3D con y sin quintaesencia + visualización 3D del cono de Poincaré) de la tesis de geodésicas/órbitas de partículas cargadas en agujero negro magnéticamente cargado con quintaesencia — TODO COMPLETADO, incluyendo el caso hiperelíptico general vía Lauricella F_D, dos notebooks Mathematica companion (fotones y partículas cargadas), figuras de órbitas OFK/OSK (2D y 3D con condición del cono), y script .wls de visualización 3D del cono θ_c. Leer antes de cualquier cálculo analítico o cuando se pregunte por el plan/estado de la tesis.
type: project
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---

## Título de trabajo
Geodésicas y órbitas de partículas cargadas en un agujero negro magnéticamente cargado con quintaesencia.

## ESTADO GLOBAL: TODO COMPLETADO, incluyendo el caso hiperelíptico general (2026-08-16/17)
Las 11 fases del roadmap original (0-10) están completas, entregadas y guardadas en el repo del
usuario (D:\Escritorio\github\Tesina Licenciatura en Física), cada una con: documento .tex/.pdf
compilado, script .wls de respaldo Mathematica (no ejecutado — no hay wolframscript instalado
en este entorno de trabajo, se entregan sin ejecutar para que el usuario los corra), y figuras
Python (desde la Fase 5 en adelante, por pedido explícito del usuario). Adicionalmente se
completó el trabajo que había quedado abierto al cierre de la Fase 6: el caso general
hiperelíptico (m≠0,K≠0) de 𝒫₅(r), en un documento "Fase 6 — Continuación"
(`fase6_continuacion_*`, prefijo distinto porque no es una fase numerada nueva sino el cierre
de un pendiente de la Fase 6). Con esto, **no queda ningún cálculo central pendiente**; sólo
quedan los apéndices opcionales listados abajo (Noether, Jacobi, sombra/deflexión, QNM, GW),
que son extensiones, no huecos en el argumento principal. Además se construyeron dos notebooks
companion de Mathematica (fotones y partículas cargadas), figuras companion de órbitas
OFK/OSK 2D y 3D para el caso general, y scripts de visualización 3D del cono de Poincaré — ver
secciones dedicadas más abajo.

## Documento maestro de la tesis (main.pdf / main_1.pdf)
El PDF principal que el usuario sube para revisión (`main_1.pdf` en el repo) compila varios de
los `faseN_*.tex` en capítulos consecutivos. Estructura vigente observada (2026-08-19): Cap. 1
Introduction (aún vacío, placeholder), Cap. 2 Geometría de Fondo (= fase0_1), Cap. 3 Dinámica de
partículas cargadas (fusiona Hamilton-Jacobi + Euler-Lagrange = fase2_3, sin subtítulo "Parte I"
en la versión más reciente), Cap. 4 Vector conservado de Poincaré (= fase4, EXTENDIDO por el
usuario con una sección nueva 4.3 "El cono invariante θ_c" — ver abajo), Cap. 5 Movimiento
angular θ (= fase5, renombrado desde "Fase 5" a capítulo numerado normal). El Apéndice A y la
Dedicatoria/Abstract/Acknowledgements siguen con el texto placeholder de la plantilla Overleaf
sin editar; la bibliografía tiene "Villanueva ..., 2026?" con año sin confirmar. Front matter
(Introducción, Abstract, Dedicatoria) sigue pendiente de redactar.

## Sección nueva 4.3 "El cono invariante θ_c" (agregada por el usuario/asesor, verificada 2026-08-19)
El usuario extendió el Cap. 4 con la derivación explícita del cono de Poincaré generalizado a
esta métrica (análogo directo del cono del dyón de Poincaré 1896 en espacio plano, cf. figura de
"Magnetic monopoles and dyons revisited"): a partir de r̂·L⃗=0 (identidad geométrica pura) y
𝒥⃗=L⃗-qQr̂ constante, se obtiene r̂·𝒥⃗=-qQ=cte, es decir cos θ_c=-qQ/𝒥 (eq. 4.19),
θ_c=arctan(-K/(qQ)) (eq. 4.20). Con el eje polar alineado con 𝒥⃗, J'=𝒥+qQ (eq. 4.21). Verificado
simbólicamente en `verificacion_Poincare.wls` (ya existente en el repo) y ahora también con una
visualización 3D completa (ver siguiente sección). El Cap. 5 nuevo deriva Ξ(ξ)=-𝒥²ξ²-2qQ𝒥_zξ+
(K²-𝒥_z²) (eq. 5.5) y sus raíces ξ±→θ_{1,2} (eq. 5.6-5.7): θ_1,θ2 son la banda de oscilación de
θ(τ) medida desde el eje z del agujero negro (NO desde 𝒥⃗); θ_c queda siempre estrictamente
entre θ1 y θ2. Ambas descripciones (cono exacto respecto a 𝒥⃗ vs. banda oscilante respecto a z)
son la MISMA física vista desde dos ejes distintos — ver script de visualización.

## Script de visualización 3D del cono de Poincaré — `cono_poincare_visualizacion.wls` (2026-08-19)
A pedido explícito del usuario ("quiero que hagas un código de Wolfram Mathematica para poder
visualizar algo como el gráfico que te mandé" — refiriéndose a la Fig. 2 de "Magnetic monopoles
and dyons revisited", un cono semitransparente con la órbita del dyón confinada a su superficie),
se construyó `cono_poincare_visualizacion.wls` (no ejecutado, no hay wolframscript en este
entorno — igual que el resto de los .wls de la tesina). Parámetros de referencia: M=1,Q=0.8,
γ=0.05,m=1,q=-1,K=1,J_HJ=-0.4 (el signo de q se eligió solo para que θ_c salga agudo ~51° y la
figura sea más clara; CUALQUIER signo/magnitud de q es igualmente válido físicamente). Rango
permitido de J_HJ para que existan θ1,θ2 reales: |J_HJ-qQ|≤𝒥=√(K²+q²Q²) (si no se cumple, ξ±
salen complejos — bug encontrado y corregido durante la construcción: un primer intento con
J_HJ=1.2 quedaba fuera de rango y daba discriminante negativo).

Integra la órbita completa r(τ),θ(τ),φ(τ) en tiempo propio τ con el patrón robusto ya establecido
en el resto de la tesina: r''=-Veff'(r)/2, y CRUCIALMENTE θ'' se toma DIRECTAMENTE de la ecuación
de Euler-Lagrange (3.30) tal cual — d/dτ(r²θ̇)=r²sinθcosθφ̇²+qQsinθφ̇ despejada a θ''=sinθcosθφ̇²+
qQsinθφ̇/r²-2ṙθ̇/r — SIN necesidad de tiempo de Mino ni de dividir por θ̇ (a diferencia de lo que
parecía necesario a primera vista); este es el mismo patrón ya usado en
`verificacion_Poincare.wls` líneas 140-149 del repo. Esto es más simple que introducir tiempo de
Mino para esta visualización puntual (aunque el resultado geométrico es idéntico, solo cambia la
parametrización/"velocidad" con la que se recorre la curva, no la forma 3D).

Con energía E muy cercana a la barrera de potencial (E=0.9995·E_barrier) y arrancando cerca del
punto de retorno radial externo r_b, la partícula da varias vueltas en φ antes de reflejarse
(mismo fenómeno ya documentado para las figuras OFK/OSK). Se corta la integración con
`WhenEvent[r[τ]>0.9 r_++, "StopIntegration"]` antes de que la partícula escape hacia la Zona IV
(r>r_++), donde B(r)<0 y la dinámica diverge sin cota (r→∞ genuino, no es un bug: V_eff→-∞ por
el término -γr dominante, confirmado con integración en Python que efectivamente diverge a
r~10^6 si no se corta a tiempo).

**Verificación numérica exhaustiva ANTES de entregar el .wls** (siguiendo la práctica ya
establecida en esta tesina de verificar en Python antes de escribir la celda Mathematica): se
integró la órbita completa en Python/scipy con rtol=1e-11, se reconstruyó 𝒥⃗(τ)=L⃗-mqQr̂ en cada
punto usando las velocidades EXACTAS del estado del integrador (no diferencias finitas — un
primer intento con diferencias finitas sobre arrays guardados daba un error de ~1e-4, que bajó a
~1e-7 al usar las velocidades reales del ODE state vector), y se verificó cos(ángulo entre r̂(τ) y
𝒥⃗)-cos(θ_c) con desviación máxima ~2×10⁻⁷ a lo largo de TODA la órbita (miles de puntos) — la
órbita está exactamente sobre el cono, no aproximadamente. Se generó además un panel de
verificación cuantitativa 2D (ρ=√(x'²+y'²) vs r en el marco rotado alineado con 𝒥⃗, que debe
caer exactamente sobre la recta ρ=r·sinθ_c) — desviación máxima ~2.4×10⁻⁶, prueba gráfica
inequívoca sin ambigüedad de perspectiva 3D (la primera versión de la figura, solo con el cono
sólido semitransparente y la curva pequeña, generó dudas justificadas del usuario sobre si la
órbita realmente estaba sobre el cono; se resolvió con este panel cuantitativo adicional).

El script entrega 3 figuras al correrlo en Mathematica real: `cono_poincare_3D.png` (cono exacto
en el marco alineado con 𝒥⃗, análogo directo de la Fig. 2 de "Magnetic monopoles and dyons
revisited"), `cono_poincare_verificacion.png` (el panel cuantitativo ρ vs r), y
`cono_poincare_banda_z.png` (la MISMA órbita vista desde el eje z del agujero negro, acotada
entre los dos conos θ1,θ2 del Cap. 5 — deja explícita la relación entre ambas descripciones).
Se entregó también una vista previa ya renderizada en Python (`cono_poincare_preview_python.png`,
con los 3 paneles equivalentes) para que el usuario no tenga que esperar a correr Mathematica —
commiteada junto con el .wls en la raíz del repo (sin prefijo `faseN_`, mismo criterio que
`cono_theta_c_check.png` y `verificacion_Poincare.wls` ya existentes, por ser un artefacto
complementario del Cap. 4/5, no una fase nueva).

## Figuras OFK/OSK 3D con condición del cono — `bh_3d_ofk_osk_visualizacion.wls` (2026-08-19)
El usuario pidió, en el mismo hilo del script del cono, "un gráfico tridimensional del agujero
negro con órbitas OSK y OFK, con la condición del cono" — es decir, la versión 3D COMPLETA de
las figuras OFK/OSK 2D ya existentes (`OFK_OSK_particulas_cargadas_gamma.png`), que hasta ahora
solo mostraban el sector radial en "el plano orbital invariante" (θ constante/proyectado, sin
mostrar la inclinación cónica real). Se construyó `bh_3d_ofk_osk_visualizacion.wls` reutilizando
EXACTAMENTE los mismos parámetros de fondo y las mismas fracciones de E_barrier que las figuras
2D previas (M=1,Q=0.8,γ=0.05,m=1,q=0.5,K=7; OFK: E/E_barrier={0.965,0.980,0.992,0.9995}; OSK:
E/E_barrier={1.001,1.02,1.08,1.25}) — el sector radial es IDÉNTICO porque Veff(r) no depende de
J_HJ (eq. 3.17), así que las mismas energías siguen dando el mismo comportamiento OFK
(scattering, rebota antes de r_+, escapa cruzando r_++) y OSK (plunge, cruza r_+ y r_-). La
diferencia es que ahora se integra también θ(τ),φ(τ) con un J_HJ propio por órbita (8 órbitas,
J_HJ∈{-6,-5,-3,-2,2,3,5,6} elegidos para dar inclinaciones/bandas [θ1,θ2] visualmente distintas
y así mostrar la "condición del cono" de forma explícita), usando el mismo patrón robusto (θ''
desde Euler-Lagrange 3.30, sin Mino) validado en el script del cono. Se dibuja el horizonte de
eventos r_+ como esfera negra semitransparente y r_- como esfera gris de referencia; se agregó
también una malla tenue con la banda θ1,θ2 de una órbita OFK y una OSK representativas, como
prueba visual explícita de que cada trayectoria respeta su condición angular. Checkpoint
numérico incluido en el .wls: verifica que el rango de θ(τ) observado en cada una de las 8
órbitas cae dentro de su banda teórica [θ1,θ2] calculada por fórmula cerrada — validado primero
en Python (rango de θ observado para las 8 órbitas siempre estrictamente dentro de la banda
teórica, con margen razonable ya que la órbita no siempre alcanza ambos extremos de la banda en
el tiempo de integración disponible antes de escapar/plunge).

Entregado como `bh_3d_ofk_osk_visualizacion.wls` (no ejecutado, sin wolframscript) +
`bh_3d_ofk_osk_preview.png` (vista previa en dos paneles — vista general con el escape de las
OFK, y vista cercana al horizonte mostrando el confinamiento cónico — generada en Python con las
mismas ecuaciones, commiteada junto al .wls en la raíz del repo).

## Métrica de fondo
ds² = -B(r) dt² + dr²/B(r) + r²(dθ² + sin²θ dφ²)
B(r) = 1 - 2M/r + Q²/r² - γr

Notación fija: M (masa BH), Q (carga magnética del BH), γ_q (parámetro de quintaesencia — antes
llamado simplemente γ; renombrado γ_q en el documento de Fase 6-continuación para no chocar con
λ, ver abajo), m (masa partícula de prueba — parámetro de normalización 0/1, no dimensional:
E,J,K,q son "por unidad de masa"), q (carga eléctrica partícula de prueba), E (energía
específica), J (momento angular azimutal canónico = Π_φ), K (constante tipo Carter, = |L⃗| el
momento angular orbital ordinario, Fase 4), λ (tiempo de Mino — antes llamado γ en las Fases
5-9; renombrado λ en el documento de Fase 6-continuación porque ahí aparecen γ_q y el tiempo de
Mino simultáneamente en las mismas fórmulas, lo cual exige notación distinta. En las Fases 0-9
originales el símbolo γ se sigue usando para ambos sin ambigüedad práctica, ya que el contexto
basta para distinguirlos).

Gauge de Dirac: el de `gamma.pdf` (parche norte, A_φ = Q(1-cosθ)).

Tres casos límite en cada fase: (i) m=0 fotón (ref. 17, Jelvez-Olivares-Pincheira-Villanueva,
"Photon paths in a magnetically charged black hole immersed in a quintessence field" — abreviado
JOPV, usado como plantilla estructural explícita desde la Fase 6, archivo en `Referencias/Photon
paths...pdf`), (ii) m≠0,q=0 (Schwarzschild-quintaesencia), (iii) m≠0,q≠0 (caso general).

## Corpus de 25 referencias
`Analisis_Referencias_Tesina.pdf` (subido por el usuario, no está en su repo — solo en esta conversación). Puntos clave:
- Refs. 11/12 (González et al., GHS stringy) y refs. 21/22 (Sun-Liu-Qian-Yue) son duplicados — citar una vez cada par.
- Ref. 9 (Olivares-Saavedra-Villanueva-Leiva, RN-(A)dS): plantilla HJ directa (Fases 2-3, 6).
- Ref. 17 (JOPV): guía estructural completa desde Fase 6 — horizontes, potencial efectivo, P₄(r), raíces de cuártica (Apéndice A), Jacobi sn²(κφ), método de Lauricella F_D citado para el caso hiperelíptico masivo neutro análogo (esta es la vía que se siguió y completó en Fase 6-continuación).
- Refs. 11/12: análogo estructural para Weierstrass (Fase 6 K=0) y contraste de Lense-Thirring (Fase 8, no nulo ahí vs. nulo aquí).
- Ref. 13 (Nam 2018), Ref. 19 (Benavides-Gallego): origen de w_q=-2/3 (Fase 1).
- Ref. 15 (Khan et al., Noether): verificación adicional recomendada, NO desarrollada (apéndice futuro).
- Ref. 16 (Ali et al., taxonomía z,w,v + GW): extensión recomendada para Fase 9, NO desarrollada.
- Ref. 8 (Das-Ghosh-Guha, Jacobi metric): verificación independiente recomendada, NO desarrollada.
- Adamchik & Jeffrey (2003, "Polynomial Transformations of Tschirnhaus, Bring and Jerrard"); Hermite (1858); Klein (1884, "Vorlesungen über das Ikosaeder") — citadas en Fase 6-continuación para la teoría del radical de Bring/quíntico, sin rederivar su álgebra explícita (se cita la existencia y se usa raíz numérica en la práctica).
- NO hay razón para cambiar el procedimiento central (HJ+Lagrangiana+Poincaré+elípticas/hiperelípticas).

## Aportes originales de la tesina (no en gamma.pdf ni en las 25 referencias)
1. |L⃗|=K exactamente (Fase 4): la constante de Carter es la magnitud del momento angular ordinario.
2. 𝒥=√(K²+q²Q²), 𝒥_z=J-qQ (Fase 4): forma cerrada que cierra el cruce HJ↔Poincaré exactamente.
3. θ(γ)=arccos{ξ0+𝒜cos[𝒥(γ-γ0)]} (Fase 5): solución cerrada trigonométrica, NO elíptica.
4. 𝒫₅(r) de grado 5 (Fase 6), con dos checkpoints fuertes: reducción exacta a JOPV en m→0 (algebraica Y cinemática, dφ=Kdγ) y reducción exacta a Weierstrass en K=0.
5. φ(γ) en forma cerrada elemental (arcotangentes, Fase 7) — sector angular completo sin funciones elípticas, a diferencia del sector radial.
6. Ausencia de precesión nodal tipo Lense-Thirring como corolario EXACTO y estructural (no aproximado) de d𝒥⃗/dτ=0 (Fase 8), contrastado con refs.11/12.
7. Corrección de error de signo tipográfico en `gamma.pdf` ecs.55-56 (Fase 2-3).
8. Solución cerrada completa λ(r) del movimiento radial general (m≠0,K≠0) vía la
   función hipergeométrica de Lauricella F_D^(4) (Fase 6-continuación): derivación explícita,
   paso a paso, de ∫dt/√∏(t-eᵢ) = 2√[(r-e₁)/∏(eᵢ-e₁)]·F_D^(4)(½;½,½,½,½;3/2;x₂,x₃,x₄,x₅), aplicada
   a 𝒫₅(r)=a₅∏(r-eᵢ); verificada numéricamente contra cuadratura directa (error ~1e-6 a 1e-12) y
   contra integración independiente de la EDO robusta r''(λ)=𝒫₅'(r)/2 (error ~4e-4, limitado por
   la regularización cerca del punto de retorno). Checkpoints de degeneración estructural
   verificados: m→0 (F_D^(4)→F_D^(3)~elíptica, colapso visualmente confirmado en figura) y K=0
   (raíz doble en r=0 ⟹ género 2→1, consistente con la reducción de Weierstrass ya obtenida en
   Fase 6 por método directo).
9. cos θ_c=-qQ/𝒥 (Cap. 4.3, agregado por el usuario/asesor): cono de Poincaré exacto respecto al
   eje del vector conservado 𝒥⃗ (no del eje z del agujero negro) — generalización directa del
   cono del dyón de Poincaré (1896) en espacio plano al caso con gravedad+quintaesencia,
   verificado numéricamente a ~1e-7 (ver scripts de visualización arriba).

## Trabajo pendiente / futuro (todo lo central está resuelto; sólo quedan extensiones/apéndices)
- Front matter del documento maestro: Introducción (Cap. 1, vacío), Abstract, Dedicatoria,
  Acknowledgements siguen con placeholder de Overleaf sin editar; Apéndice A idem; año de la
  referencia Villanueva et al. sin confirmar en la bibliografía ("2026?").
- Depresión de Tschirnhaus **cuadrática** a la forma de Bring-Jerrard x⁵+px+q=0 y expresión
  explícita del radical de Bring en términos hipergeométricos (Hermite/Klein) para los
  coeficientes concretos de esta tesina: citada y justificada como posible (Adamchik-Jeffrey
  2003), pero NO desarrollada en detalle simbólico — se usa raíz numérica (numpy.roots) en la
  práctica, igual que JOPV hacen con su cuártico en sus figuras.
- Expansión simbólica completa de t(σ) para K=0 (Fase 7): estructura cerrada (suma de 3 términos ζ,σ_℘ de Weierstrass) pero expansión final larga, dejada para la redacción de tesis.
- Precesión de perihelio para el caso cargado general q≠0,K≠0 (Fase 8): el método epicíclico se generaliza sin cambios conceptuales, ahora que el caso hiperelíptico de Fase 6 está resuelto (Fase 6-continuación).
- Álgebra explícita del límite m→0 de F_D^(4)→F_D^(3) (Fase 6-continuación): la consistencia
  estructural está verificada numéricamente pero no rederivada símbolicamente paso a paso.
- Apéndices opcionales: Noether (ref.15), Jacobi (ref.8), sombra/deflexión (refs.3,21), QNM (ref.20), GW y taxonomía z,w,v (ref.16).

## Las tres decisiones metodológicas centrales
1. Hamilton-Jacobi (Fase 2) como punto de partida, Lagrangiano SOLO como verificación cruzada (Fase 3).
2. Polinomio radial de grado 5 (Fase 6), no 3 ni 4 — resultado central, no nota al margen.
   Reducido exactamente a JOPV (m→0) y Weierstrass (K=0); caso general hiperelíptico resuelto en
   Fase 6-continuación vía Lauricella F_D^(4).
3. Anulación de Lense-Thirring por argumento estructural de Poincaré (Fases 4 y 8) — aporte original junto con el cono θ_c, θ(γ) trigonométrica, φ(γ) en arcotangentes, y 𝒫₅(r).

## Entregables por fase (todos en el repo del usuario, prefijo `faseN_`)

**Fase 0+1** (`fase0_1_*`): acción S=∫√-g[R/16π-F²/16π]+S_quintessence; Einstein tensor derivado; ansatz de Kiselev derivado (no citado); B(r)=1-2M/r+Q²/r²-γ_w/r^{3w_q+1} general, w_q=-2/3 da el término lineal -γr.

**Fase 2+3** (`fase2_3_*`): corrección de signo en gamma.pdf (55)-(56): -qA_μ es correcto (verificado 3 formas); separación HJ completa; demostración directa dK²/dτ=0 sin asumir separabilidad.

**Fase 4** (`fase4_*`): 𝒥⃗=L⃗-qQr̂ conservado por sustitución directa Euler-Lagrange; |L⃗|=K; 𝒥=√(K²+q²Q²); cruce HJ↔Poincaré cerrado. EXTENDIDO por el usuario con sección 4.3 "El cono invariante θ_c" (ver arriba).

**Fase 5** (`fase5_*`, incluye figuras Python): Ξ(ξ) cuadrática, raíces ξ± (D=K²(𝒥²-𝒥_z²)≥0), θ(γ) cerrada, período ω_θ=2π/𝒥. Verificado numéricamente (error ~1e-11 rad). Ahora aparece como Cap. 5 "Movimiento angular θ" en el documento maestro, con la derivación de Ξ(ξ) y θ1,θ2 (eq. 5.5-5.7).

**Fase 6** (`fase6_*`, figuras Python): 𝒫₅(r)=m²γr⁵+(E²-m²)r⁴+(2m²M+K²γ)r³-(m²Q²+K²)r²+2MK²r-K²Q². Checkpoint m→0 exacto contra JOPV (algebraico+cinemático). K=0 reducido a Weierstrass (error numérico ~5e-15). Caso general: hiperelíptico género 2, resuelto en Fase 6-continuación (ver abajo).

**Fase 6-continuación** (`fase6_continuacion_*`, figuras Python, 8 páginas PDF): cierra el
pendiente de la Fase 6. Parte I: depresión de Tschirnhaus del quíntico (fórmulas c₃,c₂,c₁,c₀
CORREGIDAS respecto a un primer intento erróneo — ver "notas técnicas" abajo — verificadas
numéricamente a precisión de máquina vía composición polinomial `numpy.poly1d`); discusión
honesta de Abel-Ruffini vs. Bring-Jerrard/hipergeométrico (Adamchik-Jeffrey, Hermite, Klein,
citados sin rederivar) y adopción de raíz numérica como ruta práctica; clasificación extendida
(E,K)→#raíces reales positivas de 𝒫₅. Parte II: derivación completa y original de
λ(r)-λ(e₁)=(2/√a₅)√[(r-e₁)/∏(eᵢ-e₁)]·F_D^(4)(½;½,½,½,½;3/2;x₂,x₃,x₄,x₅) vía sustitución afín
t=e₁+(r-e₁)s y comparación con la representación integral de Euler de F_D^(4); checkpoints m→0
y K=0. 4 figuras Python: fig_depresion_tschirnhaus.png (roots directas vs. deprimidas,
error~2e-12), fig_lambda_r_FD.png (F_D^(4) vs. cuadratura directa vs. EDO 2do orden,
error~1e-6/4e-4), fig_checkpoint_m0_FD.png (convergencia visual m→0 hacia curva cuártica JOPV),
fig_clasificacion_extendida.png. Parámetros de referencia usados en las figuras 2-3: M=1,Q=0.3,
γ_q=0.005,m=1,K=6,E≈1.2241 (elegidos para que 𝒫₅ tenga sus 5 raíces reales, condición necesaria
para poder comparar Lauricella contra cuadratura directa sin aritmética compleja).

**Fase 7** (`fase7_*`, figuras Python): φ(γ) cerrada vía fracciones parciales A=J/2,B=(J-2qQ)/2 en ξ y arctan estándar (Gradshteyn-Ryzhik 2.553); checkpoint q→0 da φ=Jγ. t(σ) para K=0 reducido a 3 polos simples sobre horizontes (residuos r_i³/D'(r_i), estructura análoga a JOPV A+,B+,C+), cada uno vía ζ,σ_℘ de Weierstrass (Whittaker-Watson §20.53).

**Fase 8** (`fase8_*`, figuras Python): Ω_nodal≡0 exacto (corolario de Fase 4, verificado numéricamente ~1e-5, limitado por diferenciación finita). Precesión de perihelio vía frecuencias epicíclicas (Veff''(r0) con J² fijado por condición circular); checkpoint Schwarzschild exacto Ω_r²=Ω_φ²(1-6M/r0) y reducción a 6πM/r0 en campo débil. Verificación geométrica directa: precesión medida 5.917 vs predicha 5.909 rad/órbita (~0.14% error).

**Fase 9** (`fase9_*`, figuras Python): integración completa del sistema HJ en tiempo de Mino (ecuaciones de 2do orden robustas, mismo patrón que Fases 5-7), sin usar formas cerradas parciales. Trayectoria 3D confirma cono de Fase 4 (theta range observado coincide con predicción de Fase 5). Caso D=0 (esférico) verificado a 4.6e-13 rad incluso integrando el sistema completo. Clasificación de 𝒫₅(r) en el plano (E,K) y familia de V_eff(r).

**Fase 10** (`fase10_*`): documento de consolidación — mapa fase→capítulo de la tesis final, lista de aportes originales, trabajo pendiente, y bibliografía consolidada de referencias efectivamente citadas (no cálculo nuevo). NOTA: este documento fue escrito ANTES de la Fase 6-continuación, así que su sección "trabajo pendiente" todavía lista el caso hiperelíptico como abierto — está desactualizado en ese punto respecto al estado real (ver este archivo de memoria para el estado vigente).

## Notebook companion: fotones (geodésicas nulas, m=0,q=0) — `fotones_Fotones_MQgamma.nb`
El usuario subió un notebook de su asesor (profesor Marcos Olivares), `MQw_BH_Null_mod.nb`
(~5.5MB, ~100k líneas, con figuras cacheadas), que trata las geodésicas NULAS (fotones) para
la MISMA métrica de esta tesina (f(r,M,Q,γ)=1-2M/r+Q²/r²-γr, notación idéntica). Estructura del
notebook original: 01) constantes/horizontes (casos extremos, solución analítica vía Cardano
trigonométrico), potencial de fotones V(r)=f(r)L²/r² y su punto de inflexión, 02) definiciones
extra de V(r), 03) geodésicas nulas: puntos de retorno de P₄(r,b) (cuártico, resuelto vía Ferrari
+ resolvente cúbica con rama hiperbólica ArcCosh), deflexión (JacobiSN), geodésicas de 2ª clase,
zona de captura (JacobiCN), órbita crítica (Cosh, asintótica a la fotosfera), geodésicas radiales
+ coordenada tortuga r_*(r) (fracciones parciales, residuos=1/(2×gravedad superficial)), 4 zonas
tipo-Penrose (I:0<r<r₋, II:r₋<r<r₊, III:r₊<r<r₊₊, IV:r>r₊₊), y "cono de avoidance" Ψ(r) (ángulo
entre geodésica radial y dirección al centro cerca de la fotosfera r_U).

A pedido del usuario ("crea un .nb con el desarrollo análogo... para fotones en la misma
métrica"), se construyó desde cero (NO copiando el original, que es extremadamente largo y con
gráficos cacheados) un notebook nuevo `Fotones_MQgamma.nb` (145 celdas, 81 Input cells, ~29KB,
sin ejecutar por falta de wolframscript) que reproduce la MISMA estructura analítica y las
mismas fórmulas (verificadas celda por celda contra el original extraído con un parser Python
casero de boxes Mathematica → texto lineal, ya que no hay sympy/mpmath/wolframscript en este
entorno). El generador (`/home/claude/tesina/fotones_nb/gen_nb.py`) usa constantes numéricas
DE REFERENCIA M0=1, Q0=0.8, γ0=0.05 (definidas en la Sec. 1.1 del notebook), y **estos son
justamente los valores que el usuario confirmó/pidió explícitamente en un mensaje posterior**
(junto con m=1,q=0.5 que no aplican al caso fotón) — por lo que el notebook, al regenerarse y
reentregarse en esa instancia posterior de la conversación, ya cumplía el pedido sin cambios.
Contiene, con celdas de graficación reales (`Plot`, `PolarPlot`) listas para correr: gráfico de
f(r) con y sin quintaesencia mostrando horizontes; barrido de horizontes vs Q (Sec. 1.5); V(r)
con líneas de energía crítica/sub/super-crítica; deflexión Θ(ξ) vs energía con NMinimize del
mínimo de deflexión; trayectorias polares deflectantes, de 2ª clase, zona de captura, y órbita
crítica; panel de coordenada tortuga con verificación cruzada vía NIntegrate; y el gráfico del
cono de avoidance Ψ(r) en grados.

## Notebook companion: partículas cargadas (caso general m≠0,q≠0) — `cargadas_Particulas_Cargadas_MQgamma.nb`
Tras entregar el notebook de fotones, el usuario corrigió explícitamente el pedido: "pero me
refería a que quiero el caso de partículas cargadas en el .nb" — el notebook de fotones NO era
lo pedido; lo pedido era el caso general de la tesina (partícula masiva y cargada, m≠0,q≠0). Se
construyó entonces `Particulas_Cargadas_MQgamma.nb` (76 celdas, 35 Input cells, ~20.5KB, sin
ejecutar por falta de wolframscript), consolidando en un solo notebook el formalismo YA
establecido en las Fases 0-10 + Fase 6-continuación. Contenido: constantes/horizontes, vector de
Poincaré y cono θ_c, 𝒫₅(r) con checkpoint m→0 y reducción K=0, depresión de Tschirnhaus,
Lauricella F_D^(4) vía NIntegrate, φ(γ), t(σ) K=0, observables (precesión de perihelio con
checkpoint Schwarzschild verificado primero en Python a ~14 cifras). NOTA: este notebook usa
M,Q,γ de referencia distintos (0.3, 0.005) a los del notebook de fotones (0.8, 0.05), a los de
las figuras OFK/OSK del caso general (0.8, 0.05), y a los del script de visualización del cono
puntual (M=1,Q=0.8,γ=0.05 pero K=1,q=-1,J=-0.4, elegidos para maximizar claridad visual del cono,
no por consistencia con los demás) — si en el futuro el usuario pide consistencia total de
parámetros entre todos los artefactos, hay que regenerarlos con un único set común. Las figuras
OFK/OSK 3D (`bh_3d_ofk_osk_visualizacion.wls`) SÍ reutilizan el mismo set (M=1,Q=0.8,γ=0.05,
m=1,q=0.5,K=7) que las figuras OFK/OSK 2D, así que esos dos artefactos son mutuamente consistentes.

## Figuras companion: órbitas OFK/OSK del caso general (partícula cargada) — 2D y 3D
A partir de la Fig. 12 del notebook/paper del profesor (órbitas OSK — "Orbits of Second Kind" —
para geodésicas nulas con distinto E, cruzando r_- y r_+), el usuario pidió el análogo OFK/OSK
(primera y segunda especie) para el caso general de partícula cargada. Las figuras 2D originales
integran numéricamente (patrón robusto de 2do orden r''(τ)=-V_eff'(r)/2, φ'(τ)=K/r², mismo
patrón que Fases 2-9) las órbitas en el plano orbital invariante usando V_eff(r)=f(r)(m²+K²/r²)
— el diccionario L→K documentado arriba. La carga q NO aparece en ninguna de las dos figuras
2D (sólo entra vía K, no vía el sector radial). La versión 3D (`bh_3d_ofk_osk_visualizacion.wls`,
ver sección dedicada arriba) SÍ integra también θ,φ y por lo tanto muestra la inclinación cónica
real de cada órbita.

**Versión 1, γ=0** (`orbitas_osk_ofk.py` → `OFK_OSK_particulas_cargadas.png`): M=1.5, Q=√2, γ=0
(da r_-=1, r_+=2 exactamente, igual que la Fig. 12), m=1, K=6.0 (V_eff con barrera+pozo,
E_barrier=1.1044 en r_barrier=3.88, r→∞ es el "infinito" real ya que γ=0). OFK: E=1.01,1.035,
1.06,1.09 (scattering puro). OSK: E=1.12,1.20,1.35,1.60 (plunge cruzando r_+,r_-).

**Versión 2, γ≠0, PARÁMETROS FINALES CORREGIDOS por el usuario** (`orbitas_osk_ofk_gamma.py` →
`OFK_OSK_particulas_cargadas_gamma.png`): el usuario dio primero M=1,Q=0.05,γ=0.05,m=1,q=0.5, y
luego corrigió explícitamente ("anteriormente me equivoqué con los valores numéricos") a
**M=1, Q=0.8, γ=0.05, m=1, q=0.5** — estos últimos son los vigentes y los que quedaron graficados
en la versión final entregada. K=7.0 (elegido por mí, el usuario no especificó K; con Q=0.8 este
mismo K=7 sigue dando una barrera clara, igual que con Q=0.05). Con estos parámetros los tres
horizontes (raíces de -γr³+r²-2Mr+Q²=0) son: r_-=0.397391, r_+=1.810343, r_++=17.792266. Barrera:
r_barrier=2.8482, V_barrier=1.649427, E_barrier=1.284300. El signo de f(r) alterna por zona
exactamente como en las 4 zonas tipo-Penrose ya documentadas en el notebook de fotones (Zona I:
0<r<r_-, f>0; Zona II: r_-<r<r_+, f<0; Zona III: r_+<r<r_++, f>0 — región estática donde se
integra la órbita; Zona IV: r>r_++, f<0, dinámica diverge). Nota de comportamiento observado:
las curvas con E muy cercano a E_barrier dan varias vueltas alrededor de r_barrier antes de
cruzar el evento de escape/plunge — mismo fenómeno reutilizado deliberadamente en los scripts
de visualización del cono y OFK/OSK 3D para lograr órbitas con varias vueltas visibles.

**Versión 3, 3D con condición del cono** (`bh_3d_ofk_osk_visualizacion.wls` →
`bh_3d_ofk_osk_preview.png`, ver sección dedicada arriba): mismos M,Q,γ,m,q,K y mismas fracciones
de E_barrier que la Versión 2, con J_HJ∈{-6,-5,-3,-2,2,3,5,6} (uno por órbita) para dar
inclinaciones cónicas visualmente distintas. Agrega el horizonte de eventos como esfera 3D.

## Notas técnicas recurrentes (para futuras sesiones)
- LaTeX: babel spanish da un warning no-fatal ("Unknown option 'spanish'") en cada compilación — no bloquea, se ignora.
- `\wp` es un comando LaTeX built-in (símbolo de Weierstrass) — NO redefinir con \newcommand, causa error "Command already defined".
- matplotlib mathtext: `\mathcal P_5(r)` (con espacio, sin llaves) causa ParseFatalException — SIEMPRE usar `\mathcal{P}_5(r)` con llaves explícitas. Ocurrió repetidamente en Fases 6,7,9 y de nuevo en Fase 6-continuación; revisar todos los strings con `\mathcal` antes de correr un script de figuras.
- matplotlib: el glifo unicode 𝒥 (MATHEMATICAL SCRIPT CAPITAL J, U+1D4A5) NO está en la fuente DejaVu Sans por defecto — genera un warning y un glifo faltante (recuadro) en títulos/labels; usar "J" plano en vez de 𝒥 en figuras matplotlib, o cargar una fuente que lo soporte.
- Mathematica: NO hay wolframscript instalado en este entorno — los .wls/.nb se escriben y entregan sin ejecutar, verificados por consistencia cruzada con los cálculos de Python/numpy (o, en el caso de los notebooks de fotones/partículas cargadas, contra el notebook original del profesor extraído con un parser Python casero de boxes→texto lineal, y contra verificaciones numéricas independientes en Python antes de fijar cada fórmula). Antes de entregar cualquier .wls nuevo, verificar balance de corchetes/llaves/paréntesis programáticamente (conteo simple de caracteres) como chequeo mínimo de sintaxis.
- Al generar un .nb desde cero programáticamente (sin frontend de Mathematica): usar celdas `Cell[BoxData["código lineal"], "Input"]` (string plano, sin RowBox/SuperscriptBox) — es válido y mucho más simple que construir boxes 2D a mano. CUIDADO: un string de Mathematica NO puede contener un salto de línea crudo — hay que escapar cada `\n` real como la secuencia de dos caracteres `\n` en el string, o el .nb queda con sintaxis inválida. Para scripts .wls (no .nb) este problema no existe — son texto plano UTF-8 normal, más simple y más robusto de generar que un .nb a mano; preferir .wls sobre .nb hecho a mano cuando el contenido no requiere secciones/Text cells elaboradas.
- mpmath NO está instalado y pip no tiene acceso a PyPI en este entorno (403), tampoco sympy — las verificaciones simbólicas se hacen por vía numérica directa o con parsers Python caseros, NO simbólicamente.
- **Cuidado con fórmulas "de memoria" para depresión de Tschirnhaus/transformaciones polinomiales**: un primer intento de escribir c₂,c₁,c₀ de memoria (Fase 6-continuación) tenía errores en los coeficientes binomiales (ej. 6a₄³/(25a₅²) en vez del correcto 4a₄³/(25a₅²)) — SIEMPRE verificar estas fórmulas numéricamente por composición polinomial directa antes de darlas por buenas, no confiar en la memorización.
- Patrón robusto para EDOs cerca de puntos de retorno: SIEMPRE convertir (dx/dt)²=f(x) a x''=f'(x)/2 (2do orden) en vez de x'=±√f(x) (evita el problema de signo indefinido de la raíz en los turning points). Para la ecuación ANGULAR específicamente, es preferible tomar θ'' directamente de la ecuación de Euler-Lagrange original (d/dτ(r²θ̇)=r²sinθcosθφ̇²+qQsinθφ̇, despejada a θ'') en vez de derivar r⁴θ̇²=Θ(θ) respecto a τ (esto último requiere dividir por θ̇ y es singular en los puntos de retorno angulares) — lección aprendida al construir los scripts de visualización del cono y OFK/OSK 3D; se reutilizó el mismo patrón en ambos.
- Condiciones iniciales para EDOs de 2do orden tipo x''=f'(x)/2: si x(0) es un punto de retorno real (f(x(0))=0), usar x'(0)=0 EXACTAMENTE (no hace falta epsilon de arranque si la ecuación de segundo orden no requiere dividir por x'); si x(0) es un punto genérico (no turning point), x'(0) debe calcularse como ±√f(x(0)) — NO asumir x'(0)=0 salvo en el punto de retorno exacto.
- Para funciones de Lauricella F_D^(n): sin mpmath ni sympy, se implementan vía cuadratura 1D directa (`scipy.integrate.quad`) de su representación integral de Euler — funciona bien (error ~1e-10 a 1e-6) pero puede emitir IntegrationWarning cerca de los extremos t→0,1; no es fatal.
- Antes de fijar una fórmula física nueva en una celda Mathematica, conviene primero derivarla y verificarla numéricamente en Python de forma independiente, y sólo después traducirla a Mathematica. Para checkpoints vectoriales (p.ej. conservación de 𝒥⃗ a lo largo de una órbita integrada numéricamente), usar las velocidades EXACTAS del vector de estado del integrador ODE (scipy solve_ivp con dense_output, o el InterpolatingFunction' de NDSolve) en vez de diferencias finitas sobre el array de posiciones guardado — la diferencia de precisión es de ~3 órdenes de magnitud (1e-4 con diferencias finitas vs 1e-7 con el estado exacto), y puede ser la diferencia entre una verificación convincente y una que genera dudas razonables al usuario.
- Al construir una figura 3D destinada a probar que una curva vive EXACTAMENTE sobre una superficie (p.ej. el cono de Poincaré): un cono sólido semitransparente con una curva corta puede verse ambiguo por efectos de perspectiva incluso cuando el resultado numérico es correcto. Agregar SIEMPRE un panel de verificación cuantitativa 2D sin ambigüedad de perspectiva (p.ej. graficar la distancia perpendicular al eje vs. la distancia radial, que debe caer exactamente sobre una recta) — resolvió una duda razonable del usuario sobre la primera versión de esta figura. Para figuras con MÚLTIPLES órbitas 3D alrededor de una esfera central (p.ej. OFK/OSK 3D), un panel de vista general (para contexto/escape) + un panel de vista cercana (para el detalle del confinamiento cónico junto al horizonte) es más legible que un único panel.
- Al buscar el máximo local (barrera de potencial) de V_eff(r) numéricamente, buscar cambios de
  signo de V_eff'(r) en una grilla fina y verificar el signo ANTES/DESPUÉS con un offset no
  demasiado chico (≥5e-2, no 1e-4) porque cerca de extremos muy planos un offset minúsculo puede
  quedar dentro del ruido de redondeo y dar falsos negativos.
- Con γ≠0, r²f(r)=0 es CÚBICA (no cuadrática) → usar `numpy.roots` sobre
  `[-γ, 1, -2M, Q²]` para hallar los 3 horizontes (r_-,r_+,r_++), no la fórmula cuadrática de RN
  puro. Si Q es muy chico relativo a M,γ, r_- puede salir casi cero.
- Para elegir J (constante de Hamilton-Jacobi) de forma que existan θ1,θ2 reales dado K,q,Q: el
  rango permitido es |J-qQ|≤𝒥=√(K²+q²Q²); fuera de ese rango el discriminante de Ξ(ξ) es negativo
  y no hay solución física (banda angular vacía). El sector radial (horizontes, barrera, r_a,r_b)
  NO depende de J — se puede reutilizar el mismo E_barrier/r_barrier ya calculado para 2D al
  extender una figura a 3D con distintos J por órbita.
- Más allá del horizonte cosmológico-like r_++ (Zona IV, B(r)<0), la dinámica radial NO está
  acotada: V_eff(r)→-∞ por el término -γr dominante a r grande, así que E²-V_eff(r)→+∞ y una
  partícula que cruza r_++ escapa a r→∞ genuino (no es un artefacto numérico) — SIEMPRE cortar la
  integración numérica antes de cruzar r_++ (WhenEvent o evento equivalente) si el objetivo es
  graficar una órbita acotada y legible.
- El usuario puede corregirse a sí mismo sobre valores numéricos ya usados en turnos anteriores
  ("anteriormente me equivoqué con los valores") — cuando esto pase, regenerar TODOS los
  artefactos afectados (figuras Y notebooks) con los valores corregidos, no sólo el próximo que
  se entregue, y dejar registrado en memoria cuál era el valor incorrecto y cuál el corregido
  para no reintroducir el error si se regenera algo más tarde en la conversación.
