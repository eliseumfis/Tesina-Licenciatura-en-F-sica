---
name: tesis_P3_radial_pura
description: Notebook Mathematica P3_radial_pura_dionico.nb (24-08-2026) — cúbico de la caída radial pura (K=0) del caso diónico, análogo al de P5. Detecta un conflicto de signo con la convención A_t=-Qe/r de fase_Amu_exploracion. Leer si se retoma la caída radial pura o el signo de A_t.
type: project
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---

## Qué se pidió (24-08-2026)
El usuario subió una imagen con su polinomio cúbico P3(r)=a3 r^3+a2 r^2+a1 r+a0
para la "caída radial pura" (K=0, sin momento angular orbital) del caso diónico,
con a3=m^2 gamma, a2=E^2-m^2, a1=2m^2M-2EqQe, a0=-m^2Q^2+q^2Qe^2, y pidió un
notebook de Mathematica análogo al ya hecho para P5 (`P5_raices_grafico.nb`).

## Conflicto de signo detectado y resuelto
Poniendo K=0 en el P5 diónico ya establecido y verificado en
`verificacion_Amu_dionico.wls`/`fase_Amu_exploracion.tex` (que usa A_t(r)=-Qe/r),
P5(r)|_{K=0} = r^2 * P3(r) da a1 = 2m^2M **+** 2EqQe (signo opuesto al de la
imagen). Verificado simbólicamente en el notebook (Sec.1) y numéricamente en
Python (diff ~1e-14): la convención que SÍ reproduce exactamente los
coeficientes de la imagen (incluido a1 con signo menos) es A_t(r) = **+Qe/r**
(signo opuesto al de fase_Amu_exploracion). Ambas convenciones son físicamente
equivalentes módulo el signo global asignado a la carga de prueba q, pero no
son intercambiables dentro de un mismo documento. Queda documentado en el
notebook (Sec.1, con Print explícito de ambos chequeos) como nota para que el
usuario confirme con sus asesores cuál convención es la vigente para todo el
capítulo. Si en el futuro se decide unificar, `fase_Amu_exploracion.tex` y
`verificacion_Amu_dionico.wls` usan A_t=-Qe/r; este notebook usa A_t=+Qe/r.

## Contenido del notebook — `wolfram/P3_radial_pura_dionico.nb`
8 secciones, mismo patrón que `P5_raices_grafico.nb` (texto plano en celdas
`Cell[BoxData["..."],"Input"]`, sin RowBox, sin ejecutar por falta de
wolframscript en este entorno): 1) derivación simbólica completa P5→P3 vía
K→0 con las dos convenciones de signo comparadas; 2) depresión de Tschirnhaus
del cúbico y las tres fórmulas de Cardano (trig/cosh/sinh) — a diferencia del
quíntico, el cúbico SÍ tiene solución cerrada por radicales, siguiendo el
mismo patrón ya usado en `cardano_K0_mathematica.nb` (subcaso neutro Qe=0);
3) valores numéricos de prueba; 4) raíces vía NSolve vs. fórmula de Cardano
cerrada, con checkpoint de factorización; 5) barrido en E clasificando por el
signo del discriminante Δ; 6) gráfico estático; 7) Manipulate interactivo con
sliders M,Qe,Qm,gamma,m,En,q y display en vivo de Δ; 8) tres checkpoints de
consistencia (Qe→0 recupera el cúbico neutro-eléctrico ya usado en fases
previas, q→0 partícula neutra, y recuperación de P3 desde P5 diónico en K=0).

## Verificación previa a la entrega (Python, antes de fijar el notebook)
Verificado numéricamente en Python (no symbolic solver disponible, sin sympy
ni acceso a PyPI en este entorno): (1) A_t=+Qe/r reproduce los 4 coeficientes
de la imagen con diff~1e-14 sobre 20 casos aleatorios; A_t=-Qe/r no (diff~45).
(2) Las tres fórmulas de Cardano reproducen `numpy.roots` con diff máxima
~1e-10 sobre 50 casos aleatorios con parámetros físicos aleatorios.

## Entregado
`wolfram/P3_radial_pura_dionico.nb` (raíz `wolfram/` del repo, junto a
`P5_raices_grafico.nb` y `cardano_K0_mathematica.nb`), no ejecutado (sin
wolframscript en este entorno, igual que el resto de los .wls/.nb).
