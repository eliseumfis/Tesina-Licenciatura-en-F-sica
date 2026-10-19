# GIF para la defensa — qué va con cada ecuación

Cada GIF lleva la ecuación correspondiente en la parte superior. Todos están en bucle, con fondo blanco y en el estilo de la tesina (EB Garamond, sin grillas). Hay una versión `.mp4` de cada uno, por si prefieres video en PowerPoint (se ve más nítido y pesa menos).

Parámetros por defecto: M = 1, Q = 0.8 (Qe = 0.48, Qm = 0.64), γ = 0.05, m = 1, q = 0.5. Donde se usan otros valores, el GIF lo indica.

| # | Archivo | Va con | Cap. | Qué muestra | Frase sugerida |
|---|---|---|---|---|---|
| 1 | G01_horizontes_vs_gamma | Ec. 2.32, B(r) | 2 | Al aumentar γ aparece el horizonte cosmológico r₊₊, que baja hasta fundirse con r₊ en γ ≈ 0.137. | "La quintaesencia agrega un tercer horizonte; si γ crece demasiado, el agujero negro deja de existir." |
| 2 | G02_horizontes_vs_Q | Ecs. 2.36–2.40 | 2 | Al aumentar Q, r₋ y r₊ se acercan y se funden en Q ≈ 1.028. | "Como en Reissner-Nordström, la carga empuja los horizontes interiores hasta el caso extremo." |
| 3 | G03_potencial_efectivo_regimenes | Ecs. 3.17–3.21 y 7.6 | 3 y 7 | La energía E barre V±(r); se ven los puntos de retorno y 𝒫₅(r) ≥ 0, y el régimen cambia en vivo. | "Comparar E con la barrera E_U decide todo el movimiento radial." |
| 4 | G12_torque_monopolo_vector_Poincare | Ecs. 4.13–4.16 | 4 | L precesa (no se conserva) mientras 𝒥 = L − qQm r̂ queda fijo y |L| = K. Usa q = 3 para que se vea el término qQm r̂. | "El monopolo ejerce un torque, pero 𝒥 sí se conserva." |
| 5 | G04_cono_de_Poincare | Ecs. 4.21–4.24 | 4 | Órbita ligada 3D que nunca abandona el cono θc = 61.8° (los parámetros del póster). | "La partícula queda atrapada en un cono: el resultado de Poincaré de 1896, ahora en relatividad general." |
| 6 | G06_semiangulo_cono_vs_q | Ec. 4.24 | 4 | El cono se abre y se cierra al variar q; con q → 0 se recupera el plano ecuatorial. | "Para q = 0 el cono se aplana: se recupera el movimiento plano." |
| 7 | G05_nutacion_theta_lambda | Ecs. 5.16 y 5.18 | 5 | r̂(λ) traza un círculo inclinado alrededor de 𝒥 y θ(λ) oscila entre 52.96° y 136.19°. | "En tiempo de Mino, θ es un oscilador armónico de período 2π/𝒥." |
| 8 | G07_cuatro_regimenes_orbitas | Ecs. 7.5 y 7.57 | 7 | Los cuatro regímenes trazándose a la vez: ligada, dispersión, casi crítica y captura. | "La solución en Lauricella reproduce estas cuatro familias." |
| 9 | G11_orbita_critica_separatriz | 𝒫₅ con raíz doble en r_U | 7 | Dos órbitas con E = E_U(1 ∓ 10⁻⁷): ambas se enrollan en r_U, una escapa y la otra cae. | "La órbita circular inestable separa escape de captura." |
| 10 | G09_ventana_estabilidad_quintaesencia | Ecs. 8.3–8.5 | 8 | Al encender γ aparece un segundo radio inestable que acota la ventana de órbitas estables (4.45 < r₀ < 36.92 con γ = 0.001). | "La quintaesencia acota las órbitas estables por ambos lados." |
| 11 | G08_precesion_periastro | Ec. 8.7 | 8 | Roseta con los periastros sucesivos marcados y el potencial con la ventana. | "El periastro avanza unos 5.2 rad por período radial." |
| 12 | G10_deflexion_ultrarrelativista | Ecs. 8.8 y 8.70 | 8 | Tres trayectorias (q = −0.15, 0, +0.15, b = 6.5) y δφ(b) frente a 4M/b. | "La atracción coulombiana aumenta la deflexión y la repulsión la reduce." |

## Cómo insertarlos en PowerPoint

- **GIF:** Insertar → Imágenes → Este dispositivo. Se reproduce solo y en bucle, también en modo presentación.
- **MP4:** Insertar → Video → Este dispositivo. En la pestaña Reproducción marca "Iniciar: automáticamente" y "Repetir la reproducción hasta su finalización".
- Las ecuaciones ya están dentro de cada animación. Si prefieres escribirlas tú en la diapositiva, recorta la franja superior con Formato de imagen → Recortar.

## Verificaciones hechas al generarlos

- Horizontes: r₋ = 0.3974, r₊ = 1.8103 y r₊₊ = 17.7923; fusiones en γ = 0.1374 (Q = 0.8) y Q ≈ 1.028 (γ = 0.05).
- Barrera: r_U = 3.0012 y E_U = 0.9207 (K = 4).
- Vector de Poincaré: 𝒥 calculado desde L − qQm r̂ es constante (desviación < 2×10⁻⁴), con |𝒥| = √(K² + q²Qm²) y 𝒥_z = J. Además |L| = K.
- θ₁ = 136.19° y θ₂ = 52.96°.
- Deflexión con b = 6.5: δφ = 1.407, 1.344 y 1.285 rad para q = −0.15, 0, +0.15, iguales por integración de la órbita y por cuadratura directa.
- **Errata detectada en la Fig. 8.5 de la tesina:** la leyenda del panel q = −0.15 dice δφ = 1.477 para b = 6.5, pero el valor correcto es **1.407**. Los otros 11 valores de esa figura coinciden.
- Precesión: la órbita del GIF tiene excentricidad finita (periastro 7.0, apoastro 12.45) y da Δφ ≈ 5.61 rad. La fórmula epicíclica 8.7 da 5.21 rad en el límite de excentricidad cero.

## Scripts

La carpeta `scripts/` tiene un script por GIF más `comun.py`, con los parámetros, B(r), V±, 𝒫₅ y el integrador en tiempo de Mino. Se ejecuta con `python g03_potencial.py`, etc. (necesita numpy, scipy, matplotlib y Pillow).
