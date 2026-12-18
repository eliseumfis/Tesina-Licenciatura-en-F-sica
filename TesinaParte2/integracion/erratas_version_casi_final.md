# Erratas — "tesina_version casi final.pdf" (162 pp.), revisión del 16-12-2026

Revisé todas las ecuaciones de los capítulos 2–8 y de los apéndices A–C: algebraicamente a mano y con SymPy, y numéricamente con NumPy/mpmath cuando había números.
Las páginas son las del PDF.

## 1. Errores de fondo (la ecuación o la afirmación está mal)

### 1.1 Ec. 8.71 (p115): el término constante es −γ, no −σ
Al sumar 8.69 y 8.70, el término constante viene solo de w′ = 2u − 6Mu² + 4Q²u³ − **γ**, así que la constante es −γ.
Esto concuerda con 8.72, que multiplicada por r⁴ termina en −γr⁴, y con el límite σ = 0 de la misma página: 4Q²u³ − 6Mu² + 2u − γ = 0.
Con −σ ese límite no tendría el término γ.
```latex
\boxed{-2\sigma Q^2u_c^4+\left(4Q^2+2\sigma M\right)u_c^3-6Mu_c^2+\left(2-\sigma\gamma\right)u_c-\gamma=0}
```

### 1.2 Ec. 8.97 (p122): falta el signo menos
Si se deriva la identidad ∂_r V₊(r, K(r)) ≡ 0 respecto de r, se obtiene ∂²_r V₊ + ∂_K∂_r V₊ · dK/dr = 0.
Sin el signo menos, la conclusión del texto se invierte: con ∂_K∂_r V₊ < 0 la órbita no sería estable si y solo si dK/dr > 0.
```latex
\frac{\partial^2V_+}{\partial r^2}=-\frac{\partial^2V_+}{\partial K\,\partial r}\,\frac{dK}{dr}
```

### 1.3 Leyenda de la Fig. 7.4 (p86)
Dice "(a) Radial, r³A_r = 2M − 2Q²/r" y debe decir **2M − 3Q²/r**.
El eje de la figura y el cero en 3Q²/2M = 0.96 ya están bien.

### 1.4 §7.3.3 (p95, pieza de la galería)
Dice "θ'' = Θ(θ)/2" y debe decir **θ'' = Θ′(θ)/2**: falta la prima en Θ.
En el mismo párrafo aparece n̂·𝒥̂, cuando el resto de la tesina usa r̂.

### 1.5 p63: rango de θ al revés respecto del cap. 5
Dice "θ₁ ≤ θ ≤ θ₂, con θ₁,₂ = |θ_c ∓ arccos(J/𝒥)|", pero el cap. 5 usa θ₁ > θ₂. Con α ≡ arccos(J/𝒥) debe quedar:
```latex
r_p\le r\le r_a,\qquad \theta_2\le\theta\le\theta_1,\qquad \theta_2=|\theta_c-\alpha|,\quad \theta_1=\theta_c+\alpha
```

### 1.6 p92: la regla de Descartes necesita una condición más
"Para E < m y a₃ > 0 no hay raíces negativas" también exige **a₂ = q²Q_e² − m²Q² − K² ≤ 0**.
Si a₂ > 0, la secuencia de signos de P₅(−r) puede cambiar.

### 1.7 p26: función lapso de Weyl
"B = 1 − (2 − 3γ_W)/r − 3γ_W + γ_W r − kr²" omite el parámetro β.
La forma de Mannheim–Kazanas es 1 − β(2 − 3βγ_W)/r − 3βγ_W + γ_W r − kr². Hay que poner β o aclarar que se fijó β = 1.

## 2. Números

| Lugar | Dice | Debe decir | Por qué |
|---|---|---|---|
| §8.4.3 (p116) | dbC/dσ = −1.7456321 | **−1.746321** | Dígitos traspuestos. −1/√B(r_c) = −1.7463207; la derivada numérica da −1.7463209. |
| Tabla 8.1, fila q = +0.2, y texto de §8.4.3 | 5.0350 | **5.0349** | 5.139724 − 0.06·1.746321 = 5.034945. Error mío de redondeo en la pieza 16. |
| Cap. 2, diagrama de encaje | r = 44.67 | **44.68** | r_s = 44.676, y la Tabla 8.3 da 44.68. |
| Leyenda de la Fig. 4.2 | r_a ≃ 28.59 | **28.60** | r_a = 28.5959; las Figs. 5.2 y 5.3 ya dicen 28.60. |
| Fig. 7.10(a) | δ ≃ 11° | **δ ≃ −11.3°** o \|δ\| ≃ 11° | Con la convención de §8.6, tan δ = qQ_m/K < 0 para q = −5. |

## 3. Leyendas, referencias cruzadas y texto que contradice las ecuaciones

- **Fig. 8.7 (p121):** dice "q = 0.2 (azul)" y debe decir **q = −0.2**.
  - Además, "la diferencia entre ambas, de unas 6M" se refiere a las curvas discontinua y punteada, que difieren en 12.93 − 10.26 ≈ 2.7M.
  - Las ~6M (5.86–5.88M) son la diferencia entre la curva **negra continua** y la punteada.
  - Leyenda corregida:
```latex
\caption{Retardo de Shapiro de un tramo entre el punto de máximo acercamiento $r_0$ y $R=100M$, para $M=1$, $Q=0.3$, $\gamma=0.001$ y $E=1$. Izquierda: $\Delta t_S(r_0)$ exacto (ecuación~\ref{eq:shapiro_exacto}) para $q=-0.2$ (azul), $0$ (negro) y $+0.2$ (rojo), que a esta escala casi se superponen. La línea discontinua es la aproximación de campo débil (ecuación~\ref{eq:shapiro_debil}) para $q=0$, y la punteada, el caso exacto sin quintaesencia ($\gamma=0$). La distancia entre la curva negra y la punteada, de unas $6M$, es la contribución de la quintaesencia; a primer orden vale $\gamma R^2/2+\gamma r_0^2/4\simeq5M$ (ecuación~\ref{eq:shapiro_asint}) y es casi independiente de $r_0$. Derecha: efecto de la carga, $\Delta t_S(q)-\Delta t_S(0)$, exacto (línea continua) y a primer orden, $-\sigma\sqrt{(R-r_0)/(R+r_0)}$ (línea discontinua). Una interacción coulombiana atractiva ($q<0$) alarga el retardo y una repulsiva lo acorta.}
```
- **Fig. 5.3 (p63):** la figura todavía trae el texto "Con rotación, esta recta se abre en una banda (ver cap. 10)". Hay que regenerarla sin esa línea; el script es mío, `cap5_proyeccion_vistas.py`.
- **Referencias a la ec. 6.37:** hay tres lugares que deberían citar **6.38**, que es la de la divergencia logarítmica: p74 abajo, p74 a la derecha ("t → ±∞") y la leyenda de la Fig. 6.2. La 6.37 es la fórmula de residuos.
- **Ec. 6.2:** "⇒ A/(1−ξ) + B/(1+ξ)" sobra y choca con 𝒜 y con B(r). Conviene borrarlo, porque 6.3 ya usa a±.
- **Introducción de §7.3 (p87):** la frase "el factor r² de 7.7, ya que se cancelaba" está enredada. Debe decir que se cancela el factor r² de 7.8.
- **Introducción del cap. 8:** dice "dos pruebas astrofísicas clásicas" y enumera tres (precesión, deflexión y Shapiro). Debe decir "tres".
- **§8.3, ec. 8.60:** usa F(ψ, k), pero 8.59 define ϑ_D y no ψ. Hay que agregar "ψ ≡ ϑ_D" o usar ϑ_D en 8.60 y 8.61. A.37 y A.74 también usan ψ.
- **§8.4.3:** "la ecuación 8.72 de los valores" debe decir "**da** los valores".
- **Ap. C (p157):** dice "la componente z del vector de Poincaré (capítulo 5)", pero el vector de Poincaré está en el **capítulo 4**.

## 4. Redacción y tipeo

- **Ap. C, p155:** la oración "Esta es la razón, a nivel de primeros principios, de que el agujero negro diónico sea gravitacionalmente indistinguible de un Reissner-Nordström puramente eléctrico…" está **dos veces seguidas** (una con Q² → Q_m² + Q_e² y otra con Q² = Q_e² + Q_m²). Hay que borrar una.
- **§8.4:**
  - "partícula cargada ultrarrelativista cargada" (sobra un "cargada").
  - §8.4.1: "no negarivo" → "no negativo".
- **§8.5:**
  - §8.5.1: "y, en el límite ultrarrelativista." → "y, en el límite ultrarrelativista,".
  - §8.5.3: "desaroolla" → "desarrolla"; "El primero termino" → "El primer término".
  - §8.5.3: "γr₀(3/4 − 1/4 − 1/2)" → **γr₀²**(…). Igual da cero.
- **§8.6:**
  - §8.6.1: "Se elegie" → "Se elige".
  - Párrafo tras 8.94: "La ecuaciones 8.90-8.94" → "Las ecuaciones".
  - Fig. 8.8: "con lo parámetros" → "con los parámetros".
- **Ap. A:**
  - A.2.1: "∏(e_i − e₁).." tiene doble punto.
  - Fig. A.4: "(r_{i₁} → ∞)" → "(r_I → ∞)".
- **Ap. C:**
  - "cartas ”buenas”" → ``buenas''.
  - "Esto confirma explícitamente, que" → sin coma.
- **Cap. 2:**
  - p25: "Su cota más limpia, obteniendo del retardo" → "obtenida del retardo".
  - p25: "allí el termino" → "término".
- **Ya reportados antes, siguen en el PDF:**
  - "Kiselev Kiselev (2003)" (p18) y "Carter Carter (1968)" (p38): \citet duplicado.
  - "simpple", "perperndicular", "escribir;" y "por defecto, Aquí" (pp. 30–33).
  - "relvante" (p51).
  - Leyenda de la Fig. 2.6: "r" → "r₋".
  - "trayectoria geodésica" para una partícula cargada (introducción del cap. 7).
- **Encabezado de A.2 y marcadores del PDF:**
  - El encabezado dice "REISSNER-NORDSTRöM" (ö sin mayúscula).
  - El marcador 1.2 dice "Reissner-Nordstrm" (se pierde la ö).
  - Arreglo: escribir "Nordström" en UTF-8 directo en el título, o usar `\texorpdfstring`.

## 5. Notación (opcional)
- En A.70, K² es el módulo elíptico, pero K es la constante de Carter y la Fig. A.1 usa K = 10. Conviene cambiarlo a k², como en 8.58.
- Λ se usa para dos cosas: la cantidad de Cardano en 8.25 y el coeficiente de sn² en A.71.
- E_U y r_U se usan para la barrera con K = 0 (0.6622; 5.4169) y para K = 4 (0.9207; 3.0012).

## 6. Verificado y correcto

- **Cap. 2:**
  - Todas las ecuaciones, horizontes y casos extremos.
  - Encaje: z(r₊₊) = 1593.372.
- **Caps. 3–6:** todas las ecuaciones.
- **Cap. 7:**
  - Todas las ecuaciones, salvo las erratas de arriba.
  - Ergosfera, mareas y período de Gauss.
- **Cap. 8:**
  - 8.1–8.8.
  - Ferrari: η₂ y η₃ (8.28–8.29) comprobados simbólicamente; 8.13–8.27.
  - Deflexión 8.37–8.62.
  - Fig. 8.4: +8.0 %, −7.1 % y ±2.8 %; −0.00126 en b = 100.
  - Fig. 8.5: 1.792, 1.692 y 1.601 rad.
  - Tabla 8.1 (r_c y b_C), salvo el 5.0350.
  - Límites de §8.4.2.
  - Shapiro 8.74–8.89.
  - Tabla 8.2 completa, recalculada por cuadratura: coincide en los 4 decimales.
  - Lectura de la tabla (5.86–5.88M; ±0.105M; 0.65 %).
  - §8.6: 8.90–8.96 y 8.98; Tabla 8.3 y sus ángulos δ.
- **Ap. A:**
  - A.1–A.58.
  - Fig. A.1: r_U = 2.7119, E_U² = 2.909, r_D = 3.629, r_F = 2.222, η = 0.463.
  - A.59–A.68 dan las raíces de P₄.
  - Las soluciones A.69, A.75, A.76, A.77 y A.79 satisfacen b²(dr/dφ)² = P₄(r) (comprobado numéricamente); r_II(0) = r_f.
- **Ap. B:** B.1–B.13 y Tabla B.1.
- **Ap. C:** C.1–C.11.
