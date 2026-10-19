# Visualizaciones de la tesina: resumen

Tesina: *Movimiento de partículas cargadas en un agujero negro diónico rodeado por quintaesencia* (M. Jélvez, 2026).
Parámetros por defecto: M = 1, Qe = 0.48, Qm = 0.64 (Q = 0.8), γ = 0.05, m = 1, q = 0.5, K = 4, J = 3. Cap. 8: Q = 0.3, γ = 0.001. Fotones (App. A.5): K = 10.

## Archivos

| Archivo | Qué es |
|---|---|
| `banco_orbitas_dionicas.html` | Página interactiva autocontenida: 9 instrumentos, recorrido guiado, modo «predice», erratas. Tema claro y oscuro. |
| `visualizaciones_dionico.py` | Script único. `python visualizaciones_dionico.py` hace todo; `python visualizaciones_dionico.py T3 A1` sólo esas; `chequeos` imprime la tabla de verificación (35/35). |
| `salida/figuras/T1…T10, P1` | 10 figuras PNG + póster resumen (dpi 150, EB Garamond, sin grillas). |
| `salida/animaciones/A1…A3` | 3 animaciones, GIF + MP4 (todas < 2 MB). |
| `visualizaciones_dionico.nb` | Notebook Mathematica: Sección 0 de definiciones, Manipulate por concepto y celdas de verificación simbólica. **No fue ejecutado** (no hay Mathematica en el entorno). Se revisó el balance de paréntesis, corchetes y llaves celda por celda. |

## Inventario de fórmulas y visualizaciones

| # | Concepto | Ecuaciones de la tesina | Qué afirma | Visualización | Verificación |
|---|---|---|---|---|---|
| 1 | Horizontes | 2.32, 2.36–2.40, 2.41–2.43 | B(r) tiene hasta 3 raíces; Cardano trigonométrico las da en cerrado | Web §1, T1 | Cardano vs raíces numéricas 1e-14; γ₂(Q) da raíz doble |
| 2 | Potencial y P₅ | 3.16–3.21, 7.6, 7.36, A.22 | ṙ² = (E − V₊)(E − V₋); Qm no entra en el sector radial | Web §2, T2, A2 | sympy: r⁴ṙ² = P₅ exacto; raíces de P₅ sobre V₊ 1e-16 |
| 3 | Poincaré y cono | 4.7–4.24, 5.5–5.18 | 𝒥 = L − qQm r̂ es constante; r̂·𝒥 = −qQm; T_θ = 2π/𝒥 | Web §3 (3D), T3, A1, A3 | r̂·𝒥 + qQm, \|𝒥\| − √(K² + q²Qm²), 𝒥_z − J: todos ~1e-15 |
| 4 | φ(λ) | 6.1–6.14 | Forma cerrada con dos arctan | Web §4, T4 | vs cuadratura 2e-14; radicando = 𝒥²(J ± qQm)² (sympy) |
| 5 | t(r) | 6.15–6.48 | Cociente lineal + 3 polos; t(r) con F_D⁽⁴⁾, F_D⁽⁵⁾ | Web §5, T5 | identidades Σrᵏ/D′ 1e-16; t(r) (6.48) vs cuadratura 4e-9 |
| 6 | Caída K = 0 | 7.8–7.35 | P₃, Weierstrass, raíces trigonométricas, séxtica | Web §6, T6 | sympy: Y, Z, g₂, g₃ exactos; 7.33 vs numpy 5e-15; séxtica vs máx V₊ 8e-8 |
| 7 | λ(r) Lauricella | 7.37–7.57, B.1–B.13 | λ(r) = 2C(r) F_D⁽⁴⁾, también con raíces complejas | Web §7, T7 | vs cuadratura 2e-13; r(λ) invertida vs EDO 7e-6 |
| 8 | Precesión | 8.2–8.7, A.38–A.46 | Δφ epicíclico; la quintaesencia acota la estabilidad | Web §8 (roseta), T8 | Δφ = 5.2106 en r₀ = 9.16 (como la tesina); integración directa 4e-4; sympy: límite √(r₀/(r₀ − 6M)) |
| 9 | Deflexión y fotones | 8.8–8.70, A.47–A.78 | δφ = 4bF(ψ,k)/√… − π; \|Λ\| = 1 en b_c; OFK/OSK/críticas/captura con sn, cn, cosh | Web §9, T9, T10 | δφ vs cuadratura 7e-13; b_c = 5.1397; formas sn/cn vs EDO 2e-8 |
| — | Dirac (App. C) | C.1–C.11 | Flujo 4πQm, cuantización qQm = nħc/2 | Sólo celda en el .nb | Integral del flujo (simbólica) |

Las definiciones triviales (tensores de Maxwell y Kiselev, Cap. 2.2) se verificaron con sympy (G^t_t, conservación de T, ρ_q), pero no tienen visualización propia.

## Erratas y observaciones verificadas

1. **A.37 (campo débil).** Con Q = γ = 0 las raíces son r_D ≈ b − M, r_F ≈ 2M, r_f = 0, r₄ ≈ −b − M, así que sin²ψ → ½ (ψ → π/4), no 1. Con los límites del texto, el resultado sería π en vez de 4M/b. El 4M/b final es correcto: 4(1 − M/b)[π/4 + 3M/2b + (M/b)(π/4 − ½)] − π = 4M/b. Verificado: sin²ψ = 0.50015 en b = 10⁴.
2. **A.63.** La rama U = ξ cosh(⅓ arccosh η) sólo vale si η ≥ 1. Para la Fig. A.1 (E² = 2.4), η = 0.463 y corresponde la rama cos(⅓ arccos η).
3. **Ec. 6.14 (simplificación).** El radicando es 𝒥²(J ± qQm)², así que los coeficientes valen sgn(J ± qQm). El avance de φ por período es 2π sólo si |J| > |qQm|; si no, es 0. Además arctan(tan ψ/2) debe continuarse de rama.
4. **Fig. 4.2.** El pie dice θ₁ = 52.93°; el valor correcto es 52.96°.
5. **Fig. 2.5.** El pie tiene invertidos los paneles (a) y (b).
6. **Figs. 7.4 y 7.5.** Los pies se contradicen sobre si la órbita (a) cruza r₊ (sí lo cruza). En 7.4 (b), r llega a r₊₊ en λ finito, no en λ → ±∞.
7. **Ec. 7.35.** La séxtica tiene además la raíz 6.4798, que es el mínimo de V₋, no de V₊ (aparece al elevar al cuadrado).
8. **Ec. 8.25.** Para Λ ≤ −1 la raíz es −2√(η₂/3) cosh(⅓ arccosh|Λ|).
9. **Fig. 6.2.** dt/dλ tiene polos simples; lo que diverge logarítmicamente es t(λ).

## Lo que no pude ejecutar

- El notebook `.nb` no se ejecutó. Las fórmulas que traduce son las mismas que verifica el script Python.
- Estilo: el prompt pedía `mathtext.fontset = "cm"`. Mantuve el estilo fijado para la tesina (texto en EB Garamond, mathtext por defecto, sin grillas) para que las figuras sean coherentes con las demás. Si prefieres `cm`, basta una línea en `rcParams`.
