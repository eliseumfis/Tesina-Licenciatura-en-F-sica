---
title: Revisión completa — Tesina_Mauro_Jelvez_Oficial 1.pdf (versión "casi final")
fecha: 2026-09-20
---

# Revisión matemática completa de la versión "casi final" de la tesina

Archivo revisado: `Tesina_Mauro_Jelvez_Oficial 1.pdf` (121 páginas), título "Movimiento de partículas cargadas en un agujero negro diónico rodeado por quintaesencia".

Metodología: se dividió el documento en 9 tramos (Caps. 1-2, Cap. 3, Caps. 4-5, Cap. 6, Cap. 7, Cap. 8, Apéndices A, B, C+bibliografía) y cada uno se revisó con un agente dedicado que releyó cada ecuación y, en los puntos críticos, la rederivó de forma independiente con SymPy/NumPy/mpmath (no solo lectura visual) y la contrastó contra valores citados en pies de figura. Se prestó atención especial a los 6 problemas ya detectados en revisiones anteriores (29-ago y 15-sep-2026) para confirmar si seguían presentes en esta versión.

## Hallazgos CRÍTICOS (corregir antes de entregar)

1. **Ec. 7.34, p.58 — término `-γr` fuera de la raíz.** El potencial efectivo del caso K=0 está impreso como `V₊(r) = qQe/r + m√(1-2M/r+Q²/r²) - γr`, con `-γr` FUERA de la raíz. Es inconsistente con la propia definición de B(r) (ec. 7.4) y con las ecs. 7.35/7.36 y con la Fig. 7.2 (r_U≈5.417, V₊(r_U)≈0.662 solo se reproducen con `-γr` DENTRO de la raíz). Corrección: `V₊(r) = qQe/r + m√(1-2M/r+Q²/r²-γr)`. Probablemente un problema de tipografiado (el símbolo radical no se extendió).

2. **Apéndice A, recuadro ec. A.47, p.90 — reducción 𝒫₅|_{m=0}=𝒫₄ mal etiquetada.** El recuadro y la frase que lo introduce dicen solo "tomando m=0", pero la reducción real requiere m→0 **y** q→0 simultáneamente (verificado simbólicamente: con solo m→0 sobreviven términos `-2EQeq r³ + Qe²q² r²` que no están en 𝒫₄). La aclaración correcta sí existe en el texto, pero aparece DESPUÉS del recuadro, no antes/junto a él. Es el mismo defecto de presentación detectado el 15-sep-2026 — sigue sin corregirse. Sugerencia: reescribir el recuadro como `𝒫₅(r)|_{m→0, q→0} = 𝒫₄(r)` y mover la aclaración justo antes o al lado del recuadro.

3. **Bibliografía, pp.111-112 — 5 entradas incompletas.**
   - Villanueva et al.: año sigue como "2026?" (sin resolver), faltan revista/volumen/página e iniciales de Villanueva y Pincheira.
   - Ali et al.: sin año, revista, volumen ni página.
   - Chen et al.: sin año, revista, volumen ni página (el texto la cita como "2025" pero el año no está en el .bib).
   - Hasnain: entrada casi vacía, solo el apellido.
   - Gradshteyn & Ryzhik: el campo de autores principales está vacío (la entrada empieza con una coma); solo aparecen los editores de la 7ª edición (Jeffrey, Zwillinger) en su lugar.

## Hallazgos MENORES

4. **Cap. 1, "Objetivos", p.7** — dos ítems de la lista de objetivos específicos son prácticamente el mismo objetivo (las 4 ecuaciones desacopladas vía HJ) repetido con redacción distinta. Eliminar uno de los dos.
5. **Cap. 8, figuras (pp.68-79)** — siguen usando Q=0.3, γ=0.001 en vez de los defaults del proyecto (Q=0.8, γ=0.05), sin justificación textual explícita. Verificación propia: con γ=0.05 no se encontró ninguna órbita circular estable en el rango físico — la elección parece físicamente necesaria, pero conviene decirlo en el texto (una oración en 8.1 o en el pie de la Fig. 8.1/8.2).
6. **Bibliografía** — 2 nombres de revista vacíos (Das et al. 2017, Juraeva et al. 2021) y 4 entradas con notas de depuración residuales filtradas ("No arXiv eprint id found" ×3, "arXiv preprint / published version" ×1) que deben limpiarse.
7. **Apéndice B, p.102** — el desarrollo de K_N, C_N y las fórmulas B.9/B.11/B.13 asumen implícitamente que el polinomio P_N es mónico (a_N=1) sin decirlo; confirmar contra el P₅(r) real de los Caps. 6-7 o agregar una aclaración de una línea.
8. **Apéndice A** — orden de subsecciones inconsistente entre A.1 (radial, angular, azimutal, temporal) y A.3 (angular, radial, azimutal, temporal). No es error matemático, solo falta de uniformidad editorial.
9. **Apéndice B, Tabla B.1, p.105** — I₁(r) y Π_i(r) listan ambos "6.48" como ecuación de referencia; confirmar si es intencional o debería ser una referencia distinta por fila.

## Hallazgos COSMÉTICOS

10. p.4 — typo "componenete" → "componente".
11. p.53 (intro Cap. 7) — redacción sugiere que 𝒫₅(r) ya se derivó en el Cap. 3, cuando en realidad se deriva en la sección 7.1 de este mismo capítulo.
12. p.67 (intro Cap. 8) — referencia cruzada LaTeX rota: "Como se estableció en el apéndice ," (falta el número/letra, sin hipervínculo, a diferencia de la referencia correcta "apéndice A.3" tres líneas más abajo).
13. p.105 (Ap. B) — la palabra "casos" queda partida por una tabla flotante (artefacto de maquetación).
14. pp.34-35 (Cap. 4) — un par de frases podrían ser más explícitas (relación J=𝒥 solo en el marco alineado; signo de qQm ↔ límite de θc).

## Confirmado CORRECTO / RESUELTO (buenas noticias)

- Los 3 errores de la revisión del 29-ago-2026 (falta +2Mb²r en reducción fotónica de 7.35, falta signo menos en g₂ de Weierstrass, condición de horizonte triple mal escrita con "Qe" en vez de "Q") **siguen corregidos** en esta versión.
- La errata del signo de R(r) en la división polinómica N=DQ+R del Cap. 6 (sector temporal), detectada el 15-sep-2026, **ya no está presente** — reconstrucción simbólica completa con SymPy, paso a paso, sin discrepancias.
- La errata "2/2 vs 2/3" del Apéndice B **ya no está presente** — el texto dice correctamente "2/3" y es el único valor matemáticamente correcto.
- La discrepancia "Cap. 8 promete 4 pruebas pero entrega 2" **está resuelta**: la introducción ahora promete exactamente 2 pruebas (precesión y deflexión), con 8.1 (órbitas casi-circulares) presentada como maquinaria previa, no como prueba en sí. No quedan vestigios de esfera de fotones/ISCO ni de Shapiro.
- El conflicto de convención de signo de A_t(r) (±Qe/r) que existía entre un documento de exploración aparte y las figuras de caída radial pura **no aplica a esta versión final**: Cap. 3 (ec. 3.8-3.9), Cap. 6-7 (uso consistente de qQe/r en V±) y Apéndice C (ec. C.1) usan todos, de forma consistente, `A_t(r) = -Qe/r` en todo el documento.
- El Apéndice C es efectivamente la versión CORTA que el usuario eligió el 16-sep-2026 (sin la derivación electrodinámica extensa del origen de Qe, Qm; solo se la menciona de pasada como fuera de alcance).
- Ecuaciones de campo de Einstein-Maxwell-Kiselev, tensor de Einstein, B(r), horizontes y condición de horizonte triple (Cap. 2): verificadas de forma independiente con SymPy, correctas.
- Condición de capa de masa y verificación cruzada Hamilton-Jacobi vs. Euler-Lagrange (Cap. 3): coinciden exactamente, ecuación por ecuación.
- Vector conservado de Poincaré, cono invariante θc, solución θ(λ) y período (Caps. 4-5): verificados simbólicamente, sin errores.
- Polinomio radial 𝒫₅(r) y reducción a Weierstrass con invariantes g₂, g₃ de signo correcto (Cap. 7): verificados con SymPy.
- Fórmulas de precesión del periastro y deflexión, incluyendo el límite clásico 4M/b (Cap. 8): verificadas numérica y simbólicamente.
- Funciones de Lauricella F_D y evaluación de integrales radiales (Apéndice B): verificadas numéricamente con mpmath contra cuadratura directa, error ~10⁻²¹.
- Cuerda de Dirac, cuantización de Dirac y condición de Schwinger-Zwanziger (Apéndice C): álgebra verificada correcta.

## Prioridad sugerida antes de entregar

1. Corregir ec. 7.34 (γr dentro de la raíz) — es una fórmula recuadrada con un error real, aunque de tipografiado.
2. Completar las 5 entradas bibliográficas críticas (Villanueva et al. sobre todo, por ser la referencia más citada del proyecto).
3. Reescribir el recuadro A.47 para que diga m→0 y q→0 juntos.
4. Arreglar la referencia cruzada rota en p.67 y limpiar las notas de depuración en la bibliografía.
5. El resto (duplicación de objetivos, typos, justificación de parámetros del Cap.8, orden de subsecciones) son pulido editorial, no bloqueantes.
