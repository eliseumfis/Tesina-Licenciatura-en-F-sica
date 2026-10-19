---
title: Revisión matemática y ortográfica — Tesina_Mauro_Jelvez_Oficial 4.pdf
fecha: 2026-10-06
---

# Revisión de la versión Oficial 4 (121 pp.)

Las páginas citadas son las **impresas al pie** (Introducción = p. 3). Se leyó la tesina completa página a página. Los puntos críticos se rederivaron a mano o con SymPy y NumPy: tensores, horizontes, ecuaciones de movimiento, θ(λ), φ(λ), t(r), P₅, Weierstrass, Lauricella, R″, Δφ, raíces cuárticas, η₂, η₃, r_U fotónico y el límite 4M/b. La ortografía se revisó con un diccionario español y después a ojo.

Respecto de la Oficial 3, el único cambio es la corrección de A.37–A.39, que quedó correcta.

## 1. Errores matemáticos (corregir)

| Pág. | Dónde | Problema | Corrección |
|---|---|---|---|
| 72–73 | Ecs. 8.14, 8.16 vs 8.18, 8.19, 8.26 | Con (x²+2αx+β)(x²−2αx+ξ), la ec. 8.16 da T = 2α(ξ−β), y de ahí β = 2α²+ℰ/2 **−** T/4α; las raíces del primer factor son **−α**±√(α²−β). Las ecs. 8.18, 8.19 y 8.26 impresas corresponden a la factorización opuesta. Hay dos errores que se cancelan: las raíces finales 8.41–8.44 están bien (verificado numéricamente con 3 juegos de parámetros). | Cambiar 8.14 por (x²−2αx+β)(x²+2αx+ξ) y 8.16 por T = 2α(β−ξ). Así todo lo demás queda consistente, incluidas A.60–A.69. |
| 73 | Ec. 8.25 | Para Λ ≤ −1, arccosh Λ no está definido. | Rama Λ ≤ −1: U = −2√(η₂/3) cosh(⅓ arccosh\|Λ\|). |
| 94 | Ec. A.65 | Solo está la rama cosh(⅓ arccosh η), pero en la Fig. A.1 (E² = 2.4, b ≈ 6.45) η = 0.463 < 1 y arccosh no existe. Verifiqué que η = Λ de la ec. 8.24. | Usar las dos ramas, como en 8.25: ξ cos(⅓ arccos η) si \|η\| < 1. |
| 63 | Texto antes de 7.57 | dλ = dr/√(a₅ ∏_{i=2}^{5}(r−eᵢ)) | El producto va de **i = 1** a 5. |
| 102 | Ec. B.1 | (c)_{m₁+…m_m} | (c)_{m₁+…+m_n} |
| 14 | Pie Fig. 2.1 | "…domina a grandes r, por eso m(r) → M": contradice lo anterior, porque m(r) crece sin cota. | "…por eso m(r) − m_q(r) → M". |
| 25 | Pie Fig. 3.1 | "(donde V₊(r) → 0)" en los horizontes. En realidad V±(r_h) = qQe/r_h (≈ 0.133 en r₊). | "donde V₊ = V₋ = qQe/r". |
| 40 | Pie Fig. 5.1 | "⟨dφ/dλ⟩ = 𝒥, avance neto 2π" solo vale si \|J\| > \|qQm\|. El radicando de 6.14 es 𝒥²(J±qQm)², así que los coeficientes de 6.14 son sgn(J±qQm); si \|J\| < \|qQm\|, el avance es 0. | Agregar la condición y simplificar 6.14 con los sgn. Advertir que arctan(tan ψ/2) debe continuarse de rama en cada vuelta. |
| 69–71 | Texto y pies Figs. 8.2–8.3 | r₀ = 9.15 en el texto, 9.16 en la figura. El valor exacto es 9.1557. | Usar 9.16 en todas partes (Δφ = 5.2106 verificado). |
| 87 | A.28 y A.3.3 | "(los demás no dependen de Q)": a₃ contiene −2EqQe (A.29 sí lo elimina bien). En A.3.3, "la solución cerrada **3.24** da α₋ = α₊ = 1, 𝒜 = 0 para cualquier q": la referencia correcta es 6.13/6.14, y 𝒜 = 0 exige además K = J (con Qm = 0, 𝒥 = K y 𝒜 = K√(K²−J²)/K²). A.25 y A.30 también suponen K = J sin decirlo. | Corregir la referencia y explicitar K = J. |
| 86 | Tras A.22 | "B(r) solo depende de Q² … (ecuación 3.10)": la 3.10 es el ansatz de S. | Citar 2.18–2.19 / 2.25. |
| 57 | Texto Fig. 7.1 | "línea punteada donde se produce un **horizonte** doble r_U". | "raíz doble (órbita circular inestable)". |
| 56 | Tras 7.24 | "colapsa a ṙ = ±E ya que se obtiene un polinomio de grado uno": r²ṙ² = E²r² es de grado 2. | Reescribir la frase. |
| 22 | Ec. 3.4 | Se presenta como "la ecuación de HJ" sin el término qA_μ, que aparece recién en 3.8. | Decir "para partícula neutra" o ir directo a 3.8. |

## 2. Inconsistencias en pies de figura y en la física (importantes para la defensa)

| Pág. | Dónde | Problema |
|---|---|---|
| 64 | Fig. 7.4 (b) | Dice "λ → ±∞ mientras r → r₊₊", pero el panel muestra λ ∈ [−0.4, 0.4]: r llega a r₊₊ en λ finito. |
| 64 | Fig. 7.4 (c) | La curva sale periódicamente de r_U hasta ~0.4, lo que no corresponde a una órbita "asintótica, sin alcanzarlo nunca". Es una órbita casi crítica: hay que indicarlo o rehacer el gráfico. En (d), r crece de r₊ a r₊₊ (captura recorrida al revés en λ). |
| 65 | Fig. 7.5 | "(a) y (c) permanecen enteramente entre r₊ y r₊₊": falso para (a), que oscila entre 0.397 y 2.185 y cruza r₊, como dice la Fig. 7.4. |
| 63 vs 66 | Clasificación OSK | En la p. 63 la órbita (d) de captura con E > E_U se llama "segunda especie (OSK)", pero en la Fig. 7.6 las OSK tienen E < E_U. Además, la Fig. 7.6 dice que las OSK no tienen punto de retorno, cuando parten de r₁(E). Hay que unificar la definición. |
| 97 | Fig. A.3 | El pie dice "cae monótonamente hacia r₊ … distintos valores de E", pero la figura muestra una sola órbita en roseta que oscila entre r_f y r_F, cruzando r₊ y r₋. |
| 100 | Fig. A.5 | "todo fotón … termina siendo capturado" contradice "o escape hacia el infinito", dos líneas después. |
| 50–51 | Texto y Fig. 6.2 | dt/dλ tiene **polos simples**; lo que diverge logarítmicamente es t(λ). |
| 93 | A.56–A.58 | "Períodos propios" para fotones: en una geodésica nula no hay tiempo propio (τ es un parámetro afín). "Observadores distantes" no aplica con r₊₊. |
| 24 | Tras 3.21 | "Qm no aparece en V±": sí aparece, gravitacionalmente, en B(r) vía Q². Lo que no aparece es el acoplamiento qQm. |
| 19 | Fig. 2.5 | En los valores críticos solo se funden dos horizontes (r₋ = r₊ en Q ≈ 1.028; r₊ = r₊₊ en γ ≈ 0.137); el tercero sobrevive (verificado). Corregir "no existen más horizontes". |
| 26 | Fig. 3.2 | La leyenda dice "Θ(θ)\|q=0, K=−J²cot[θ]²". Debe decir Θ = −J²cot²θ (K = J). Faltan los ° en "[53.0, 136.2]". |
| 92 | Fig. A.1 | El eje dice V²(r) y el pie dice V(r) = K²B/r². |
| 94 | A.71–A.72 | Choque de notación: K² se usa como módulo elíptico (K ya es la constante tipo Carter) y Λ se usa otra vez, distinta de la de 8.24. ξ también se reutiliza (cos θ en el Cap. 5, factor cuártico en 8.14). Se sugiere k², Λ̃, etc. |
| varias | "geodésica" (pp. 29, 53, 72, 82, 84, …) | Una partícula cargada no sigue geodésicas. Usar "trayectoria" o "línea de mundo" (salvo q = 0 o fotones). |
| varias | "desde/hacia el infinito", r → ∞ (pp. 25, 57, 61, 63, 66, 75, 79, 96, …) | La región estática termina en r₊₊. La ec. 8.46 integra formalmente hasta ∞: conviene una frase que lo justifique (b ≪ r₊₊). |
| 20 | Fig. 2.6 | Usa f(r) en vez de B(r) y dice "magnéticamente cargado" en vez de "diónico". |
| V, 90 | Resumen y A.49 | "partícula sin masa (m → 0)" debe ser m → 0 **y** q → 0 (el subíndice de A.49 aún dice solo m = 0). En el resumen, "frecuencia de precesión" debe ser "ángulo de precesión". |
| 81 | Intro Ap. A | "Q → 0 (sin carga de fondo, Schwarzschild)" debe decir Schwarzschild-quintaesencia. |

## 3. Ortografía y redacción

| Pág. | Dice | Debe decir |
|---|---|---|
| II | documment | document (y ver la sección 4) |
| 4 | componenete | componente |
| 4 | última decada | última década |
| 4 | en una problema geodésico | en un problema geodésico |
| 4 | componente cosmológicos adicionales | componentes cosmológicas adicionales |
| 5 | Bronnikov (2001) mostraron | Bronnikov (2001) mostró |
| 5 | partículas cargadas magnéticamente cargadas | partículas magnéticamente cargadas |
| 6 | las sombas | las sombras |
| 6 | El antecedente más directo de esta tesina, corresponde | sin coma entre sujeto y verbo |
| V, 0, 7 | casicirculares / casi-circulares | casi circulares (unificar) |
| 0, 7, 69, 71–79, 81 | ultrarelativista (también en encabezados y título de 8.3) | ultrarrelativista (el resumen ya lo escribe bien) |
| 9 | tipo Kiselev Kiselev (2003) | tipo Kiselev (Kiselev 2003) → usar \citep |
| 23 | (Carter (1968)) | (Carter 1968) → \citep |
| 25 | con éstos parámetros | con estos parámetros |
| 36 | Semiangulo (título del gráfico) | Semiángulo |
| 36 | Marco de alineado | Marco alineado |
| 36 | θ nutúa entre… | θ nuta entre… |
| 37 | la expresion de 3.24 | la expresión |
| 49 | reescribamoslo | reescribámoslo |
| 57 | horizonte del Cauchy | horizonte de Cauchy |
| 57 | un órbita de dispersión | una órbita |
| 59 | m = 1 q = 0.5 / "(Zona III)" no definida | m = 1, q = 0.5 / definir o quitar |
| 63 | monónotona | monótona |
| 85 | encabezado REISSNER-NORDSTRöM | NORDSTRÖM (usar {\"O} en el título corto) |
| 86 (×2), 108 | púramente | puramente |
| 44, 63, 86, 108, 109 | sólo (5 veces) frente a solo (25 veces) | unificar en "solo" (RAE) |
| 93 | periodos | períodos (como en el resto) |
| 16, 18, 45 | r_γ ≡ 1/3γ | r_γ ≡ 1/(3γ) |
| 18, 25, 31, 32, 35, 41, 108 | ”vasija”, ”atrapada”, ”da vueltas”… | comillas de apertura correctas (``…'' o «…») |
| 22, 66 | éstos / éstas (pronombres) | estos / estas (la RAE ya no recomienda la tilde) |

## 4. Plantilla, formato y bibliografía

- **Quedan textos de la plantilla en inglés**: dedicatoria (p. I: "This text is optional… Fox Gardens…"), declaración (p. II: "This thesis is solely my own composition… documment") y agradecimientos (p. III: "Here you can add your personal acknowledgements…"). Hay que reemplazarlos o eliminarlos.
- **Rótulos en inglés**: Contents, Abstract, Chapter, Appendix, Figure, Table, Bibliography. Se arreglan con `\usepackage[spanish]{babel}` (o redefiniendo los nombres).
- **Tabla B.1 (p. 105)**: I₁ y Πᵢ citan ambas la ec. 6.48. Corresponden a 6.46 y 6.47.
- **Bibliografía (pp. 111–112)**:
  - Ali et al., Chen et al. y Hasnain: sin año, revista ni volumen.
  - Villanueva et al.: "2026?", sin iniciales (Villanueva, Pincheira) ni revista.
  - Gradshteyn & Ryzhik: faltan los autores (la entrada empieza con coma).
  - Das et al. (2017) y Juraeva et al. (2021): falta el nombre de la revista.
  - Notas de depuración: "No arXiv eprint id found" (×3) y "arXiv preprint / published version".
  - Revistas abreviadas de forma inconsistente: "Class. Quant. Grav." vs "Class. Quantum Grav.".
  - Zwanziger se nombra en C.2.1, pero no está en la bibliografía.

## 5. Verificado correcto

- Christoffel, Ricci, G^t_t y G^θ_θ.
- T^EM, conservación de Kiselev, ecs. 2.25–2.35 y horizontes 2.36–2.43 (r₋ = 0.3974, r₊ = 1.8103, r₊₊ = 17.7923; γ₂(0.8) = 0.1374).
- HJ y Euler-Lagrange (3.9–3.39), incluida la conservación de K (3.32–3.37).
- Poincaré y el cono (4.7–4.27), y θ(λ) con su período (5.1–5.18).
- φ(λ) (6.14) y la división polinómica y los residuos de t(r) (6.19–6.51).
- P₅ (7.6), P₃ y Weierstrass (7.10–7.24), raíces trigonométricas (7.29–7.33), 7.34 (ya con γr dentro de la raíz), E_U = 0.6622 en r_U = 5.417 y E₂ = 1.2446.
- Lauricella (7.47–7.57, B.6–B.13).
- R″ (8.5), con Δφ = 5.2106; la deflexión (8.8–8.13, 8.15, 8.17, 8.20–8.24, 8.27–8.36 verificadas con SymPy, y 8.46–8.70).
- Límites del Ap. A (A.6–A.48), incluida la nueva A.37–A.39; r_U fotónico A.54 (2.7119) y E_U² = 2.909.
- Dirac y Schwinger-Zwanziger (C.2–C.11).

## Estado en la Oficial 5 (06-10-2026)

Corregidas: la mayoría de las correcciones matemáticas (8.14/8.16, 8.25 con 4 ramas, 6.12–6.14 con sgn, 7.57, B.1, Tabla B.1, A.25, A.28, A.3.3, A.49, A.56–A.59), los pies de las Figs. 2.1, 2.5, 2.6, 3.1, 5.1, 6.2, 7.4, 7.5, 7.6, A.3 y A.5, r₀ = 9.16 y casi toda la ortografía.

Pendiente:
- 3 citas rotas "(?)": resumen (Villanueva), p. 5 (Bronnikov, cuya entrada además desapareció de la bibliografía) y p. 9 (Kiselev). Las claves \citet/\citep no coinciden con las del .bib.
- Errata nueva: "aambos" (p. 23); doble punto en "sección A.1.2. ." (p. 24).
- A.65: sigue con una sola rama (cosh), inválida para la Fig. A.1 (η = 0.463).
- A.70–A.75: siguen K² y Λ (choque de notación).
- 8.25: el texto aún dice "dos ramas de Cardano" (ahora son cuatro).
- Plantilla en inglés (pp. I–III) y rótulos Chapter/Figure/Contents/Bibliography: babel no aplicado.
- "ultrarelativista" en el título de 8.3, el índice, p. 7 y los pies de las Figs. 8.4–8.5; "casi-circulares" en el título de 8.1.
- Gráficos sin rehacer: Fig. 3.2 (leyenda), Figs. 4.1–4.2 (Semiangulo, Marco de alineado, nutúa) y Fig. A.1 (eje V²).
- Encabezado NORDSTRöM (p. 85); "sólo" en pp. 44, 108 y 109.
- Bibliografía sin cambios (Ali, Chen, Hasnain, Das, Juraeva, Gradshteyn, Villanueva "2026?", notas "No arXiv…").
