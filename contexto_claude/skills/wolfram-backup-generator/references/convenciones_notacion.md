# Convenciones de notación vigentes en el proyecto

Tabla de referencia rápida para no reintroducir símbolos duplicados o ambiguos al escribir
código Wolfram. Si en algún momento el usuario confirma un cambio de convención, actualizar
este archivo (y avisar en el mensaje de entrega que quedó desactualizado en otro lado si aplica).

| Símbolo | Significado | Notas |
|---|---|---|
| `M` | Masa del agujero negro | — |
| `Q` | Carga magnética total del BH (caso puramente magnético) | `Q² = Qe² + Qm²` en el caso diónico |
| `Qe`, `Qm` | Carga eléctrica / magnética del BH (caso diónico) | Solo aparecen juntas en el tratamiento diónico |
| `γ` | Parámetro de quintaesencia | En Fases 0-9 se usa `γ` sin ambigüedad. En el documento de "Fase 6 continuación" conviven `γ_q` (quintaesencia) y `λ` (tiempo de Mino) en las mismas fórmulas — ahí usar `γ_q` explícitamente, no `γ` a secas |
| `λ` | Tiempo de Mino | Solo se usa este símbolo cuando también aparece `γ_q` en el mismo documento (ver arriba). En documentos donde no hay ambigüedad, el tiempo de Mino puede seguir notado `γ` |
| `m` | Masa de la partícula de prueba | Parámetro de normalización (0 o 1), no dimensional — E, J, K, q son "por unidad de masa" |
| `q` | Carga eléctrica de la partícula de prueba | — |
| `E` | Energía específica | — |
| `J` | Momento angular azimutal canónico (Π_φ) | — |
| `K` | Constante tipo Carter | Resultado original del proyecto: `|L⃗| = K` exactamente (magnitud del momento angular orbital ordinario) |
| `𝒥` (LaTeX) / `J` o `Jcal` (Mathematica/matplotlib) | `√(K² + q²Q²)` — magnitud del vector de Poincaré conservado | El glifo unicode 𝒥 no renderiza en matplotlib (fuente DejaVu Sans) ni conviene como nombre de variable Mathematica — usar `J` o `Jcal` |
| `𝒥_z` | `J - qQ` | Componente z del vector de Poincaré |
| `θ_c` | Ángulo del cono de Poincaré | `cos θ_c = -qQ/𝒥` |
| `A_t(r)` | Componente temporal del cuadripotencial (caso diónico) | **Atención**: hay dos convenciones de signo coexistiendo en el proyecto — `fase_Amu_exploracion.tex`/`verificacion_Amu_dionico.wls` usan `A_t = -Qe/r`; `P3_radial_pura_dionico.nb` y los gráficos de V+(r) usan `A_t = +Qe/r`. Ambas son físicamente equivalentes módulo el signo de `q`, pero NO intercambiables dentro de un mismo documento — declarar siempre cuál se está usando y avisar si hay riesgo de mezcla |
| `𝒫₅(r)` | Polinomio radial de grado 5 | En LaTeX/matplotlib: **siempre** `\mathcal{P}_5(r)` con llaves — sin llaves rompe el parser de mathtext |
