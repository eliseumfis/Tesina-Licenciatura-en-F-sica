---
name: thesis-figure-generator
description: Genera figuras Python/matplotlib para el proyecto de tesina sobre geodésicas y órbitas de partículas cargadas en el agujero negro magnéticamente cargado con quintaesencia, usando los parámetros por defecto ya fijados por el usuario (m=1, M=1, q=0.5, gamma=0.05, Q=0.8, Qe=0.48, Qm=0.64) y el patrón numérico robusto ya validado en el proyecto para integrar las órbitas. Usar SIEMPRE que el usuario pida un gráfico, figura, plot, "una imagen de la órbita", "el potencial efectivo", "las órbitas OFK/OSK", o cualquier visualización nueva de esta tesina — incluso si no menciona valores numéricos explícitos, en cuyo caso se usan los valores por defecto. Si el usuario pide explícitamente otros valores para un gráfico puntual, usar esos en vez de los defaults, pero solo para esa figura. No usar para el respaldo en Mathematica (ver wolfram-backup-generator) ni para verificar una fórmula antes de graficarla (ver cross-verification, que debería correr antes si la fórmula es nueva).
---

# Generador de figuras de la tesina

## Parámetros por defecto (usar salvo pedido explícito de otros)

```python
m   = 1     # masa de la partícula de prueba (normalización)
M   = 1     # masa del agujero negro
q   = 0.5   # carga eléctrica de la partícula de prueba
gamma = 0.05  # parámetro de quintaesencia (a veces notado gamma_q)
Q   = 0.8   # carga magnética total del agujero negro
Qe  = 0.48  # carga eléctrica del agujero negro (caso diónico)
Qm  = 0.64  # carga magnética del agujero negro (caso diónico); Qe**2+Qm**2 == Q**2
```

Con estos valores los horizontes (ver más abajo) son r_- ≈ 0.397391, r_+ ≈ 1.810343,
r_++ ≈ 17.792266. Si el gráfico es del caso puramente magnético (no diónico), usar `Q` solo;
si es del caso diónico, usar `Qe, Qm` y opcionalmente reportar `Q = sqrt(Qe**2+Qm**2)` como
chequeo de consistencia.

Si el usuario da valores nuevos para un pedido puntual, usarlos solo en esa figura y no
propagarlos como nuevo default — el default cambia únicamente si el usuario lo dice
explícitamente para "todos los gráficos de acá en más".

## Métrica y horizontes

`B(r) = 1 - 2M/r + Q²/r² - γr`. Con γ≠0, `r²B(r)=0` es una **cúbica**:

```python
horizontes = np.roots([-gamma, 1, -2*M, Q**2])  # r_-, r_+, r_++ (reales, orden creciente típico)
```

No usar la fórmula cuadrática de Reissner-Nordström puro — ignora el término `-γr` y da
horizontes incorrectos apenas γ≠0.

## Patrón robusto de integración (ya validado en el proyecto — reutilizar, no reinventar)

- **Radial**: integrar `r'' = -V_eff'(r)/2` (segundo orden), NUNCA `r' = ±√(E²-V_eff(r))`
  directamente — la forma con raíz cuadrada tiene signo indefinido justo en los puntos de
  retorno, que es donde la órbita más lo necesita estable. Si `r(0)` es un punto de retorno real
  (`V_eff(r(0))=E²`), usar `r'(0)=0` exacto; si es un punto genérico, `r'(0)=±√(E²-V_eff(r(0)))`.
- **Angular (θ)**: tomar `θ''` directamente de la ecuación de Euler-Lagrange original
  (`d/dτ(r²θ̇) = r² sinθ cosθ φ̇² + qQ sinθ φ̇`, despejada a θ'') en vez de derivar
  `r⁴θ̇² = Θ(θ)` respecto a τ — esto último exige dividir por θ̇, que es singular exactamente en
  los puntos de retorno angulares (donde θ̇=0). El patrón de Euler-Lagrange evita esa división.
- **Corte antes de r_++**: más allá del horizonte externo, `V_eff(r)→-∞` por el término `-γr`
  dominante, así que una partícula que lo cruza escapa a `r→∞` genuinamente (no es un bug). Si
  el objetivo es una órbita acotada y legible, cortar la integración ANTES de cruzarlo, con un
  evento de `solve_ivp` (`events=...`, con `terminal=True`) en vez de dejar que la integración
  diverja o falle silenciosamente.
- Ver `scripts/orbit_integration_template.py` para una plantilla completa con estos tres puntos
  ya resueltos (radial + angular + evento de corte), lista para adaptar a un E, K, J_HJ dados.

## Convenciones de figura (matplotlib)

- Usar siempre `\mathcal{P}_5(r)` con llaves explícitas en cualquier label/título con
  `\mathcal` — sin llaves (`\mathcal P_5(r)`, con espacio) rompe el parser de mathtext.
- No usar el glifo unicode 𝒥 (MATHEMATICAL SCRIPT CAPITAL J) en labels o títulos — no está en la
  fuente DejaVu Sans por defecto y aparece como un recuadro. Usar `J` plano.
- Si la figura muestra varias órbitas o un régimen cerca de la barrera de potencial (E muy
  cercano a E_barrier), es normal que la partícula dé varias vueltas en φ antes de reflejarse o
  escapar — no es un artefacto de la integración, es parte de la física cerca del punto crítico.
- Para verificar visualmente que una curva vive exactamente sobre una condición geométrica (por
  ejemplo el cono θ_c, o una banda angular [θ1,θ2]): además del panel 3D/2D principal, agregar un
  panel cuantitativo sin ambigüedad de perspectiva (por ejemplo distancia perpendicular al eje
  vs. distancia radial, que debe caer sobre una recta) — un solo panel 3D puede generar dudas
  razonables por efectos de perspectiva incluso cuando el resultado numérico es correcto.

## Flujo de trabajo sugerido

1. Confirmar con el usuario (o asumir default) los parámetros físicos y qué régimen de energía
   se quiere mostrar (sub-barrera/rebote tipo OFK, plunge tipo OSK, órbita cerca del cono, etc.).
2. Calcular horizontes y, si aplica, la barrera de potencial (extremo local de V_eff(r)) con la
   nota de robustez del offset (≥5e-2) al buscar el cambio de signo de V_eff'(r).
3. Integrar con el patrón de la sección anterior, usando `scripts/orbit_integration_template.py`
   como base.
4. Graficar con las convenciones de mathtext/glifos de arriba.
5. Si la figura pretende ilustrar una fórmula analítica nueva (no una ya establecida en el
   proyecto), correr primero la skill `cross-verification` sobre esa fórmula — una figura no
   reemplaza la verificación numérica, solo la muestra.

## Recursos

- `scripts/orbit_integration_template.py` — plantilla de integración radial+angular con el
  patrón robusto (segundo orden, θ'' vía Euler-Lagrange, evento de corte antes de r_++) y los
  parámetros por defecto ya cargados.
