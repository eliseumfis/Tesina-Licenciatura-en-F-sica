---
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---
# Capítulo 8 — Observables y pruebas astrofísicas (02-09-2026)

Nuevo capítulo (no apéndice) generalizando cuatro pruebas astrofísicas
clásicas a la partícula masiva cargada en RN+quintaesencia, incluyendo la
carga eléctrica q. Restricción física clave: Qm=0 (sin carga magnética de
fondo) para mantener el movimiento exactamente en el plano ecuatorial
para cualquier q (θ_c=π/2 siempre, cf. Apéndice B.1.1) — necesario porque
con Qm≠0 y q≠0 el movimiento vive en un cono, no en un plano, y el
formalismo estándar de órbitas casi-circulares no aplica directamente.

## Las cuatro pruebas

- **Precesión del periastro**: marco de frecuencias epicíclicas Ω_φ, Ω_r
  a partir de R(r)=(E-qQ/r)²-B(r)(m²+J²/r²). Fórmula
  Δφ=2π(J/(r0²√(-R''(r0)/2))-1) — el factor B(r0)/(E0-qQ/r0) se cancela
  exactamente entre Ω_φ y Ω_r incluso con q≠0. Verificado numéricamente
  contra integración directa de órbita perturbada: error relativo 1.3e-6.
  Recupera 6πM/r0 (PPN) en el límite q=Q=γ=0, r0≫M.
  HALLAZGO: con quintaesencia, a diferencia de Schwarzschild puro (órbitas
  estables para todo r0>6M), existe una VENTANA ACOTADA de estabilidad
  entre dos radios inestables (verificado con M=1,Qe=0.3,γ=0.001: región
  estable solo entre r0~4.45 y r0~36.9).
- **Deflexión ultrarelativista (m→0)**: ecuación de órbita cerrada
  (du/dφ)²=1/b²+(γ-2EqQ/J²)u+(q²Q²/J²-1)u²+2Mu³-Q²u⁴, generalizando la
  ecuación fotónica estándar con q≠0. Ángulo de deflexión vía integral
  exacta (evaluada numéricamente, quadratura). Verificado: converge a
  4M/b (Schwarzschild) y a 15πM²/4-4Q² (corrección RN estándar) en el
  límite de campo débil.
- **Esfera de fotones / ISCO**: condición algebraica para el radio
  crítico de fotones (independiente de b): 4Q²u_ph³-6Mu_ph²+2u_ph-γ=0.
  Se reduce a u_ph=1/(3M) (Q=γ=0) y a la fórmula RN estándar
  r_ph=(3M+√(9M²-8Q²))/2 (γ=0). Para la ISCO (m≠0): sistema R=R'=R''=0;
  también acotada por la quintaesencia (dos ISCOs, interior y exterior,
  fuera de las cuales no hay órbitas circulares estables).
- **Retardo de Shapiro**: integral exacta Δt=∫(E-qQ/r)/[B(r)√(...)]dr,
  verificada contra la fórmula clásica 2M ln(2R/r0)+2M.

## Actualización (03-09-2026): notebook .nb + hallazgo en el límite de Shapiro

El usuario subió el PDF del capítulo (`capitulo8_observables.pdf`, 9
páginas, mismo contenido que arriba) y pidió explícitamente "un notebook
con gráficos de todo esto" — a diferencia de la entrega anterior (un
`.wls`, script plano sin estructura de notebook), esta vez se construyó
un `.nb` real (`Capitulo8_Graficos.nb`, con secciones, celdas de texto y
gráficos, generado por `gen_capitulo8_graficos.py`, mismo patrón que los
capítulos 4-6) con las 4 figuras del capítulo y TODOS los valores
numéricos impresos (pedido explícito del usuario: "también con los
valores numéricos de todo"). Antes de escribirlo se re-verificó todo en
Python desde cero (`verificacion_capitulo8.py`, independiente del
`verificacion_observables_cap8.py` anterior), reproduciendo exactamente
los mismos números ya documentados arriba (r0∈{4.454,9.156,36.918},
R''(r0 estable)=-1.102e-3, Δφ=5.2106 rad, r_ph=3M y fórmula RN, Jisco≈3.40,
risco≈6.0M) más una verificación cruzada nueva: integración NO lineal
completa de la órbita perturbada (no solo la fórmula epicíclica) confirma
Δφ=5.2107±0.0003 rad, coincidiendo con (8.7).

**HALLAZGO NUEVO (no detectado en la entrega anterior)**: el límite
clásico de Shapiro citado en el texto, "Δt≈2M ln(2R/r0)+2M" (para
q=Q=γ=0, r0≪R), tiene la constante aditiva incorrecta. La verificación
numérica muestra que la fórmula estándar de Weinberg/PPN

  Δt = 2M ln[(R+√(R²-r0²))/r0] + M√((R-r0)/(R+r0))  → 2M ln(2R/r0) + M

(constante "+M", NO "+2M") coincide con la integración directa de la ec.
8.14 con un error que decrece como O(M²/r0) al crecer r0 (r0=1000M:
diff~0.0098; r0=30M: diff~0.35; r0=10M: diff~1.2 — escalamiento
consistente ~M²/r0 en los tres casos), mientras que comparar contra
"+2M" deja un residuo de ~0.35-1.1 que NO se achica al crecer r0/M
(no converge a cero). Esto NO afecta las figuras ya entregadas (construidas
con la fórmula exacta 8.14, que sigue siendo correcta y da los mismos
valores ~65.55-65.80 ya graficados en el capítulo), solo el límite
asintótico citado en el texto de la Sección 8.6 — recomendado confirmar
con el asesor antes de dar el capítulo por cerrado. Documentado en el
docstring de `verificacion_capitulo8.py` y en la Sección 4/5 del notebook.

## Verificación y entrega

Verificado con sympy (derivación simbólica de R,R',R''), scipy
(integración de órbitas, cuadratura para deflexión/Shapiro, root-finding
para órbitas circulares/ISCO/esfera de fotones). Cuatro figuras generadas
con parámetros representativos (M=1, Qe=0.3, γ=0.001 — nota: los
parámetros por defecto del proyecto, γ=0.05, Qe=0.48, q=0.5, resultaron
demasiado fuertes para sostener órbitas casi-circulares estables lejos
del horizonte; se usó un régimen de campo más débil, típico de estas
pruebas astrofísicas).

Archivos entregados y commiteados al repo
(D:\Escritorio\github\Tesina Licenciatura en Física):
- `capitulo8_observables.tex` (raíz) + `fases/capitulo8_observables.pdf`
  (10 páginas, numeración Capítulo 8 con \setcounter{chapter}{7} y
  \renewcommand de theequation/thesection/etc a 8.x).
- `fases/fig_precesion_periastro.pdf`, `fig_deflexion.pdf`,
  `fig_esfera_fotones.pdf`, `fig_shapiro.pdf`.
- `python/verificacion_observables_cap8.py`,
  `python/figuras_observables_cap8.py`.
- `wolfram/wls/verificacion_observables_cap8.wls` (no ejecutado, sin
  wolframscript disponible en el proyecto).
- (03-09-2026) `python/verificacion_capitulo8.py`,
  `wolfram/gen_capitulo8_graficos.py`, `wolfram/Capitulo8_Graficos.nb`
  (notebook real con gráficos, ver actualización arriba).

Citas: Cardenas2021 (metodología de 4 pruebas), Kiselev03, Chandrasekhar1983,
Schutz2009, Villanueva (fotones, placeholder sin confirmar en el .bib
del usuario).
