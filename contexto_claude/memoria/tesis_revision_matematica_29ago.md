---
name: tesis_revision_matematica_29ago
description: Revisión matemática completa del PDF maestro (29-08-2026, Tesina_Mauro_Jelvez_3.pdf, 71 pág.) vía sympy+scipy — dos errores confirmados en Cap.7 (ec.7.35 y 7.19) y una imprecisión menor en ec.2.39. Leer antes de tocar la reducción m→0 (P4 fotones) o la reducción de Weierstrass K=0.
type: project
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---

## Qué se hizo (29-08-2026)
El usuario pidió revisar matemáticamente TODOS los capítulos del PDF maestro subido
(`Tesina_Mauro_Jelvez_3.pdf`, 71 páginas — versión con el tratamiento diónico completo Qe,Qm ya
integrado en el cuerpo principal, no solo en documentos de exploración separados). Se hizo
recomputación simbólica completa (sympy: Christoffel, Ricci, Einstein, EM stress tensor) más
integración numérica de alta precisión (scipy solve_ivp rtol/atol~1e-12/1e-14) de la trayectoria
completa (HJ+Euler-Lagrange) para contrastar cada fórmula cerrada de los Capítulos 2-7 contra la
física real, no solo contra álgebra aislada. Reporte completo entregado al usuario como
`revision_matematica_tesina.md` vía SendUserFile.

## Errores CONFIRMADOS (requieren corrección antes de la defensa)

1. **Ec. (7.35)**, reducción m→0 al polinomio de fotones P₄(r): falta el término +2Mb²r (equiv.
   +2MK²r antes de dividir por E²). Verificado sustituyendo m=0,q=0 directamente en el P₅(r)
   general (ec. 7.7, ya confirmado correcto) — sale P₅|_{m=0,q=0}=E²r⁴+K²γr³-K²r²+2MK²r-K²Q²,
   con el término +2MK²r que NO aparece en la (7.35) impresa. Confirmado también cruzando con la
   ec. (7.39) posterior (V(r) vía factorización de horizontes), que SÍ es correcta y sí contiene
   implícitamente el término M (a través de B(r)) — es decir la (7.35) es una transcripción
   algebraica incompleta de un resultado que en otra forma (7.39) ya está bien. Pendiente:
   revisar si las fórmulas de Ferrari r_D,r_F,r_f,r4 (ecs. 7.46-7.55) ya usaban internamente el
   P4 correcto o el incompleto — no se pudo confirmar de forma concluyente por la complejidad de
   la resolvente cuártica reconstruida ad hoc en la verificación.

2. **Ec. (7.19)**, fórmula explícita de g₂ en la reducción de Weierstrass (K=0, caso masivo): la
   relación g₂=-𝒴k está bien declarada, pero la expresión explícita que sigue omite el signo
   menos (queda +𝒴k en vez de -𝒴k). Confirmado que 𝒴 (7.16) y 𝒵 (7.17) están correctas, que
   g₃=-𝒵 (7.20) SÍ propaga el signo bien, y que g₂=-𝒴k es la única relación consistente con
   (dx/ds)²=4x³-g₂x-g₃ dado a₃k³=4. Afecta cualquier gráfico/código Wolfram de la función ℘ de
   Weierstrass de esa sección si se usó el g₂ con signo incorrecto.

## Imprecisión menor (no bloqueante)

3. **Ec. (2.39)**, condición de horizonte triple r+=r++=r-=2M: el texto dice "Qe=2√3M/3 y
   fijando γ" pero verificado numéricamente que también requiere γ=1/(6M) específicamente (no
   cualquier γ fijo arbitrario — con Q=2√3M/3 pero γ=0.1 los horizontes NO coinciden). Además
   debería decir Q (carga total, Q²=Qe²+Qm²) en vez de Qe específicamente, ya que B(r) solo
   depende de Q². La condición análoga (2.40) para horizonte doble r+=r++ (γe en función de Q,M)
   SÍ se verificó exacta sin objeciones.

## Todo lo demás: verificado CORRECTO
Cobertura casi completa de Cap. 2-7 (>30 ecuaciones distintas puestas a prueba): Christoffel,
Ricci, Einstein tensor (sympy, exacto); invariante EM F²  y T^{EM,t}_t (exacto); horizontes
Cardano trigonométrico 2.34-2.38 (exacto contra numpy.roots); HJ + potencial V±(r) completando
cuadrado (exacto); Euler-Lagrange θ y conservación de K² (exacto simbólico + numérico,
dK²/dτ=0 a precisión de máquina); vector de Poincaré 𝒥⃗ conservado y cono θ_c (numérico a lo
largo de órbita completa, desviación ~1e-14); θ(λ) cerrada Cap.5 (numérico ~1e-11, limitado por
integrador); φ(λ) fracciones parciales y fórmula de Gradshteyn-Ryzhik Cap.6 (antiderivada
confirmada por diferenciación; el desajuste de tramo completo es solo el problema de unwrap de
rama ya documentado, no un error real); D(r), D'(r_i), residuos y dt/dλ Cap.6 (exacto,
~1e-11); P₅(r) general y sus coeficientes a0-a5 Cap.7 (exacto); reducción K=0→P₃(r) (exacto);
𝒴,𝒵 de la depresión de Tschirnhaus y g₃=-𝒵 (exacto).

## Estado de front matter
Cap.1 (Introducción), Cap.8 (Observables) y Apéndice A siguen con texto placeholder de Overleaf
sin desarrollar — no había contenido matemático que revisar ahí. Bibliografía: año de Villanueva
et al. sin confirmar ("2026?"), varias entradas sin arXiv id.

## Ver también
[[tesis_flujo_trabajo]] para el estado general del proyecto (todas las fases 0-10 completadas
antes del 22-08). Esta revisión es sobre el documento LaTeX maestro tal como lo redactó el
usuario, distinto de los scripts Python/Wolfram de verificación ya entregados en fases previas.
