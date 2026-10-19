---
name: tesis_revision_matematica_15sep
description: Segunda revisión matemática completa (15-09-2026) sobre los .tex individuales (Introduccion, Cap.2-8, Apéndices 1-2) — confirma que los 3 errores del 29-08 ya están corregidos; encuentra 3 inconsistencias menores nuevas (ninguna afecta resultados finales) y un hallazgo estructural importante: Capítulo 8 incompleto (falta esfera de fotones/ISCO y Shapiro). Leer antes de dar la tesina por cerrada o de tocar Cap.6 (sector temporal), Cap.8 (deflexión) o Apéndice 2.
type: project
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---

## Contexto
El usuario pidió opinión general sobre toda la tesina (ya no planea agregar más capítulos)
y una revisión de consistencia matemática de TODAS las expresiones, subiendo los .tex
individuales de Introducción, Cap.2-8, Apéndice 1 y 2, más template.tex y front matter.
Se hizo una verificación nueva y mucho más amplia que la del 29-08 (esa cubrió sobre todo
Cap.2-7; esta cubrió además el Apéndice 2 completo, el sector temporal del Cap.6, y el
Capítulo 8 completo incluyendo la derivación de deflexión con q≠0, la más larga de la tesis).

## HALLAZGO ESTRUCTURAL MÁS IMPORTANTE: Capítulo 8 incompleto
`capitulo8.tex` se titula "Observables y pruebas astrofísicas" y anuncia CUATRO pruebas en su
primer párrafo (precesión, deflexión, esfera de fotones/ISCO, retardo de Shapiro), pero el
archivo tal como fue subido SOLO desarrolla las dos primeras (precesión y deflexión
ultrarelativista). Las otras dos (esfera de fotones/ISCO, Shapiro) fueron desarrolladas y
verificadas en sesiones anteriores (ver [[tesis_capitulo8_observables]], con notebook .nb y
4 figuras ya generadas) pero no están integradas a este .tex. Como template.tex incluye este
archivo tal cual, hay una discrepancia entre lo que el capítulo promete y lo que entrega.
Pendiente: que el usuario decida si integra las 2 secciones faltantes (ya existe el desarrollo)
o si reescribe la introducción del capítulo para acotarlo a 2 pruebas.

## Otras faltantes/observaciones de completitud
- Front matter (dedicatoria, declaración, agradecimientos, abstract) sigue con texto genérico
  de plantilla Overleaf en inglés, sin redactar.
- El Apéndice C (cuantización de Dirac, [[tesis_apendiceC_dirac]]) y la sección de horizontes
  extremos (R,χ) para el paper de Villanueva ([[tesis_extremos_Rchi_villanueva]]) NO están
  entre los archivos de la tesina ni en template.tex — confirmar con el usuario si son
  intencionalmente parte de otro documento (el segundo es explícitamente para un paper
  separado) o si faltan incluir en la tesina.
- Año de la referencia Villanueva et al. en el .bib sigue sin confirmar.

## Estado de los 3 errores del 29-08: LOS TRES YA ESTÁN CORREGIDOS
1. Ec. g2 de Weierstrass (Cap.7, K=0): ahora SÍ lleva el signo menos (g2=-Yk), verificado
   algebraicamente con sympy contra la reducción completa.
2. Condición de horizonte triple (Cap.2): ahora da Q_1=2√3M/3 Y γ_1=1/(6M) juntos, y usa Q
   (no Q_e).
3. Reducción fotónica m→0 (Ap.1): ahora sí incluye el término +2Mb²r en P4(r).

## 3 inconsistencias nuevas confirmadas (ninguna afecta resultados finales/figuras)
(a) Apéndice 1, "Límite m→0: fotones": el recuadro de P5|_{m=0}=P4(r) se presenta diciendo
    solo "tomando m=0", pero sustituir m=0 SOLA (con q libre) en el P5 general deja un residuo
    qQe·r²(qQe-2Er) que no se anula — la fórmula solo vale tomando m=0 Y q=0 juntos. El texto
    aclara esto recién en la oración SIGUIENTE al recuadro ("en el límite q=0, necesario para
    m=0"), lo cual es tarde: da la impresión de que el resultado sigue de m→0 solo. Recomendado
    mover la aclaración física (fotón=partícula neutra⇒q=0 necesario) antes del recuadro.
(b) Capítulo 6, sector temporal: la fórmula intermedia de R(r) (el resto de la división
    N(r)=D(r)Q(r)+R(r)) tiene el signo global invertido respecto al resultado exacto de la
    división polinómica (verificado con sympy: R(r)_texto = -R(r)_exacto en sus 3 coeficientes).
    NO se propaga: los residuos Res_-,Res_+,Res_++ y la fórmula final de dt/dλ SÍ están
    correctos (verificados independientemente). Recomendado invertir el signo de esa línea.
(c) Apéndice 2, comentario tras eq:momento_general: describe el coeficiente del término j=1
    (k=1) como "2/2" cuando debería ser 2/3=1/(j+1/2) con j=1 — el propio Capítulo 6 usa
    correctamente 2/3 en su I_1(r) (que es justamente el caso que ese comentario resume). Es
    solo una errata puntual en el Apéndice 2, no en la fórmula general (verificada correcta)
    ni en su uso real en Cap.6.

## Verificación nueva realizada (todo PASS salvo lo anotado arriba)
Metodología: sympy (álgebra exacta/simbólica) + numpy/scipy (numérico, incl. comparación
directa contra numpy.roots y cuadratura de integrales elípticas con sustitución r=rD+t² para
remover la singularidad de punto de retorno). Verificado por primera vez en esta sesión:
- Apéndice 2: sustitución afín general (K_N, C_N) para N=3..7 (no solo N=5) — PASS; fórmula
  general de momentos con potencia ϱ^k (eq:momento_general) para N=3, k=0,1,2 contra cuadratura
  directa — PASS.
- Capítulo 6 azimutal: solución cerrada φ(λ) completa (con qQ_m) rederivada por diferenciación
  numérica directa del recuadro final (no solo del integrando) — PASS (~1e-10).
- Capítulo 6 temporal: D(r), D'(r_i), división polinómica N=DQ+R, Res_i, dt/dλ — todo PASS
  salvo (b) arriba.
- Capítulo 7 K=0: Y,Z,g2,g3 (con signo) y las 3 raíces de Cardano trigonométricas comparadas
  contra numpy.roots con los parámetros de referencia del proyecto (M=1,Q=0.8,γ=0.05,Qe=0.48,
  Qm=0.64) — PASS exacto.
- Capítulo 8 precesión: R''(r0) y cancelación exacta de B(r0)/(E0-qQ/r0) entre Ω_φ,Ω_r —
  PASS simbólico.
- Capítulo 8 deflexión (la cadena más larga de la tesis): c3,c2,c1,c0 → E,T,G (Ferrari) →
  η2,η3 (cúbica resolvente) → Λ → U(cosh/cos) → α,β,ξ → raíces → δφ vía integral elíptica.
  Verificado end-to-end: (i) las fórmulas explícitas largas en M,Q,q,b,J,γ,E coinciden con
  las fórmulas cortas vía c3,c2,c1,c0 en ~30 casos aleatorios (diff relativa <1e-6); (ii) las
  raíces r_D,r_F,r_f,r_4 vía la fórmula cerrada coinciden con numpy.roots en campo débil,
  fuerte (con par de raíces complejas) y Schwarzschild — diff <1e-6; (iii) δφ cerrado vs
  integral numérica directa (con sustitución r=rD+t² para la singularidad) — diff <1e-5,
  incluyendo el límite clásico 4M/b. TODO PASS, sin errores.
- Apéndice 1: especializaciones q→0, γ→0, Q→0, Schwarzschild+Binet, precesión clásica 6πM/r0
  — todo rederivado con sympy, PASS (salvo la imprecisión de exposición (a) arriba).

## Entregables (15-09-2026)
- `revision_tesina_15sep2026.pdf` (5 páginas, LaTeX standalone, compilado con pdflatex) —
  resumen ejecutivo, hallazgo del Cap.8 incompleto, tabla de estado de errores previos, detalle
  de las 3 inconsistencias nuevas, tabla resumen por capítulo, opinión general. Entregado vía
  SendUserFile (no commiteado al repo del usuario en esta sesión — sesión sin device_bash).
- `verificacion_consistencia_completa.py` (script consolidado, sympy+numpy+scipy, 8 bloques
  de chequeo con salida PASS/FAIL) — entregado vía SendUserFile.

## Ver también
[[tesis_revision_matematica_29ago]] (primera revisión), [[tesis_capitulo8_observables]]
(desarrollo original de las 4 pruebas, incluidas las 2 que faltan integrar al .tex),
[[tesis_apendiceC_dirac]], [[tesis_extremos_Rchi_villanueva]] (contenido no incluido en el
template.tex actual).
