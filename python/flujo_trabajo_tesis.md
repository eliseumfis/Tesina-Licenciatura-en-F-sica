# Flujo de trabajo — Tesis: Geodésicas y órbitas de partículas cargadas en un agujero negro magnéticamente cargado con quintaesencia

**Metrica de fondo:**
$$ds^2 = -B(r)\,dt^2 + \frac{dr^2}{B(r)} + r^2\left(d\theta^2+\sin^2\theta\, d\varphi^2\right), \qquad B(r) = 1-\frac{2M}{r}+\frac{Q^2}{r^2}-\gamma r$$

Este documento es una hoja de ruta, no una derivación. Cada fase indica **qué hay que producir**, **con qué herramientas**, **qué debe verificar (checkpoint)**, y **qué archivo/sección de la tesis alimenta**. La idea es reconstruir todo desde cero, de forma ordenada, con Hamilton–Jacobi como método de entrada — sin saltarse la verificación cruzada Lagrangiana, que es tu red de seguridad contra errores de signo.

---

## Fase 0 — Preliminares y notación (antes de escribir una sola ecuación de movimiento)

- [ ] Fijar notación definitiva y **no volver a cambiarla**: $M$, $Q$ (carga magnética del agujero negro), $\gamma$ (parámetro de quintaesencia), $m$ (masa de la partícula de prueba), $q$ (carga eléctrica de la partícula de prueba), $E$, $J$ (energía y momento angular azimutal conservados), $K$ (constante de separación tipo Carter).
- [ ] Decidir el gauge del potencial de Dirac de una vez: $A_\varphi = Q(1-\cos\theta)$ (parche norte) **o** $A_\varphi=-Q\cos\theta$. Ya viste que ambos son físicamente equivalentes (difieren en una transformación de gauge), pero si mezclas los dos a mitad de la tesis vas a tener signos inconsistentes entre secciones. Recomendado: quedarte con el que ya usaste en `gamma.pdf` para no tener que traducir nada.
- [ ] Enumerar las **tres masas de trabajo** que vas a necesitar como casos límite de verificación en cada fase: (i) $m=0$ (fotón, tu paper de geodésicas nulas), (ii) $m\neq 0,\ q=0$ (partícula masiva neutra, caso Schwarzschild–quintaesencia estándar), (iii) $m\neq0,\ q\neq0$ (caso general, tu tesis).
- [ ] Archivo de trabajo sugerido: `notacion.tex` con una tabla de símbolos — la citas al inicio de cada capítulo así nunca hay ambigüedad para el lector (ni para ti en seis meses).

**Checkpoint de fase:** puedes escribir la métrica, $B(r)$ y el Lagrangiano de una partícula cargada en una hoja sin mirar ninguna referencia.

---

## Fase 1 — Origen de $B(r)$: la acción y el contenido de materia

Objetivo: dejar completamente claro (para el capítulo 2 de la tesis) que tu $B(r)$ **no** viene de una acción dilatónica tipo cuerdas (a diferencia de González–Olivares–Papantonopoulos–Saavedra–Vásquez 2017, que usás como referencia metodológica), sino de Einstein–Maxwell + fluido de quintaesencia (Kiselev).

- [ ] Escribir la acción de partida:
$$S=\int d^4x\sqrt{-g}\left[\frac{R}{16\pi}-\frac{1}{4}F_{\mu\nu}F^{\mu\nu}\right] + S_{\text{quintaesencia}}$$
- [ ] Modelar la quintaesencia como fluido anisótropo: $T^t_{\ t}=T^r_{\ r}=-\rho_q(r)$, $T^\theta_{\ \theta}=T^\varphi_{\ \varphi}=\tfrac12\rho_q(1+3w_q)$.
- [ ] Resolver $G^t_{\ t}=8\pi(T^{\rm EM}_{\ \ t}{}^t+T^{q}_{\ \ t}{}^t)$ con $\rho_{\rm EM}=Q^2/8\pi r^4$ (carga magnética puntual) y $\rho_q\propto r^{-3(1+w_q)}$, e identificar $w_q=-2/3$ como el valor que reproduce el término $-\gamma r$.
- [ ] Dejar explícito el contraste con el caso dilatónico: sin campo $\phi$, sin acoplamiento $e^{-2\phi}F^2$, sin tensor $H_{\mu\nu\rho}$ → esto es la razón profunda por la que **no** aparece un término dual $ig\check A_\mu$ en tu ecuación de Hamilton–Jacobi más adelante, ni una carga magnética $g$ de la partícula de prueba. Escribirlo así de explícito evita que un revisor pregunte "¿por qué no incluyó $g$ como en el paper que cita?".

**Checkpoint de fase:** al final de esta fase tenés un párrafo (no una derivación completa, basta con Kiselev 2003 como referencia estándar) que justifica $B(r)$ y que anticipa, en una frase, por qué el sector de Hamilton–Jacobi va a ser más simple que el del paper de referencia en la parte temporal/radial, pero más complicado en la parte de reducción a funciones elípticas (por el grado del polinomio).

---

## Fase 2 — Punto de partida: formalismo de Hamilton–Jacobi

Esto es lo que pediste que fuera el inicio real del trabajo.

1. [ ] **Condición de capa de masa** con acoplamiento mínimo:
$$g^{\mu\nu}\left(\frac{\partial S}{\partial x^\mu}+qA_\mu\right)\left(\frac{\partial S}{\partial x^\nu}+qA_\nu\right)+m^2=0$$
   con $g^{tt}=-1/B$, $g^{rr}=B$, $g^{\theta\theta}=1/r^2$, $g^{\varphi\varphi}=1/(r^2\sin^2\theta)$, $A_t=0$, $A_\varphi=Q(1-\cos\theta)$.
2. [ ] **Ansatz de separación**: $S=-Et+S_1(r)+S_2(\theta)+J\varphi$. Justificar por qué funciona (Killing vectors $\partial_t,\partial_\varphi$ → $t,\varphi$ cíclicas).
3. [ ] Sustituir, multiplicar por $r^2$, y **separar explícitamente** en "función de $r$ sola" = "función de $\theta$ sola" $\equiv -K^2$. Este paso hay que mostrarlo completo en la tesis (no solo el resultado): es el análogo exacto de la ec. (2.9)–(2.11) del paper de referencia, y es donde un lector comprueba que tu $K$ está bien definida.
4. [ ] De ahí, extraer las **cuatro ecuaciones de primer orden**:
   - Radial: $\dot r^2 = E^2-B(r)\left(m^2+\dfrac{K^2}{r^2}\right)$
   - Polar: $\left(S_2'\right)^2=\Theta(\theta)\equiv K^2-\dfrac{\left[J-qQ(1-\cos\theta)\right]^2}{\sin^2\theta}$
   - Azimutal: $\dot\varphi = \dfrac{J-qQ(1-\cos\theta)}{r^2\sin^2\theta}$
   - Temporal: $\dot t = \dfrac{E}{B(r)}$

**Checkpoint de fase:** verificá con $q\to0$ que $\Theta(\theta)\to K^2-J^2\csc^2\theta$, que se anula idénticamente en $\theta=\pi/2$ si $K=J$ — recuperás el plano ecuatorial estándar. Si esto no sale, hay un error de signo en el paso 3.

---

## Fase 3 — Verificación cruzada: formalismo Lagrangiano

No es opcional. Es tu único chequeo independiente de la Fase 2.

- [ ] $\mathcal L = \tfrac12 g_{\mu\nu}\dot x^\mu\dot x^\nu + qA_\mu\dot x^\mu$, extraer $\Pi_t=-E$, $\Pi_\varphi=J$ (constantes por Euler–Lagrange, coordenadas cíclicas).
- [ ] Ecuación de Euler–Lagrange para $\theta$ completa (no solo citarla): mostrar el término fuente $qQ\sin\theta\,\dot\varphi$ y explicar físicamente por qué rompe la invarianza del plano ecuatorial (fuerza de Lorentz con componente polar).
- [ ] Confirmar que $\dot t=E/B$, $\dot\varphi$ coinciden exactamente con lo obtenido por HJ en la Fase 2. Si no coinciden, **no avances** — el error se propaga a todo lo demás.

**Checkpoint de fase:** las cuatro ecuaciones de la Fase 2 y las de esta fase deben ser idénticas término a término. Documentarlo como una tabla de dos columnas en la tesis (HJ vs. Lagrangiano) es buena práctica y lo pide cualquier comité.

---

## Fase 4 — El vector conservado de Poincaré (verificación geométrica adicional)

- [ ] Definir $\vec{\mathcal J}\equiv \vec L - qQ\hat r$ y demostrar $d\vec{\mathcal J}/d\tau=0$ a partir de las ecuaciones de Euler–Lagrange de la Fase 3 (no solo citar el argumento no relativista de Poincaré: hacerlo en componentes esféricas explícitas es tu control de calidad).
- [ ] De ahí, $\cos\theta_c = -qQ/\mathcal J$: la partícula se mueve exactamente sobre un cono de semiángulo fijo alrededor de $\vec{\mathcal J}$, aunque $\theta$ medido desde el eje $z$ arbitrario **oscile** entre $\theta_1,\theta_2$ (raíces de $\Theta(\theta)=0$).
- [ ] Este resultado es la explicación estructural de por qué (más adelante, Fase 8) el efecto Lense-Thirring se anula idénticamente — vale la pena escribirlo aquí como un "lema" separado, porque lo vas a citar dos veces.

**Checkpoint de fase:** sustituyendo $\theta_c$ de vuelta en $\Theta(\theta_c)=0$ (condición de raíz doble) tenés que recuperar la misma relación entre $K,J,qQ$. Es el cruce HJ ↔ Poincaré, tu verificación más fuerte antes de seguir.

---

## Fase 5 — Análisis completo del movimiento angular $\theta$

- [ ] Cambio de variable $\xi=\cos\theta$, escribir $\Theta(\xi)$ como cuadrática explícita en $\xi$ (coeficientes en función de $K,J,q,Q$ — hacerlo con álgebra completa, no solo el resultado).
- [ ] Raíces $\xi_\pm$ en forma cerrada (fórmula cuadrática), definir los ángulos cono $\theta_1,\theta_2$.
- [ ] Resolver $\theta(\gamma)$ explícitamente (va a salir una función trigonométrica simple, $\arccos$ de un coseno — **no** elíptica, a diferencia del sector radial). Mostrar el paso de completar cuadrado.
- [ ] Periodo $\omega_\theta = 2\pi/\sqrt{K^2+q^2Q^2}$ — verificar que sale limpio, es un buen checkpoint algebraico.

**Checkpoint de fase:** en el límite $q\to0$, $\theta(\gamma)$ debe volverse trivial ($\theta\equiv\pi/2$ si $K=J$).

---

## Fase 6 — Análisis completo del movimiento radial

Esta es la fase más laboriosa y la que más difiere del paper de referencia (por el grado extra que introduce $\gamma$).

- [ ] Definir tiempo tipo-Mino $d\gamma = d\tau/r^2$ y obtener $(dr/d\gamma)^2=P_5(r)$, polinomio de **quinto grado** (a diferencia del cúbico del paper de referencia, que no tiene quintaesencia). Derivar los seis coeficientes de $P_5(r)$ explícitamente en función de $E,m,K,M,Q,\gamma$.
- [ ] **Checkpoint algebraico obligatorio:** el límite $m\to0$ de $P_5$ debe reducirse al $P_4(r)$ de tu propio paper de fotones (ec. 29 de Jelvez–Olivares–Pincheira–Villanueva). Si no coincide, hay un error de signo en $P_5$.
- [ ] Reconocer y documentar explícitamente el problema central de esta fase: **un polinomio de grado 5 no se reduce a la función $\wp$ de Weierstrass** por el método del paper de referencia (que solo funciona hasta cuártica). Corresponde a una curva hiperelíptica de género 2. Esto **no es un error tuyo**, es la diferencia matemática real entre tu caso y el paper de referencia, y hay que decirlo así de claro en la tesis.
- [ ] Tratar los tres subcasos por separado, en este orden de dificultad creciente:
  1. **$m=0$ (fotones), cualquier $K$:** $P_5\to P_4$, cuártico → reducible a $\wp$ de Weierstrass por el método estándar (factorizar una raíz conocida o usar la técnica de Hackmann–Lämmerzahl). Esto ya lo tenés resuelto en tu paper de geodésicas nulas — solo hay que referenciarlo, no rehacerlo.
  2. **$m\neq0$, $K=0$ (caída radial pura):** el polinomio se reduce a un **cúbico** en $r$ (el factor $r^2$ se cancela). Reducible a $\wp,\sigma,\zeta$ de Weierstrass exactamente por el método del paper de referencia (ecs. 3.13–3.23), adaptado a los nuevos coeficientes. **Hacer esta reducción completa es una meta concreta y alcanzable para un capítulo de la tesis.**
  3. **$m\neq0$, $K\neq0$ general:** requiere funciones hiperelípticas (Kleinianas) de género 2, o el enfoque de Lauricella mencionado en tus propias notas. Documentar la estrategia general (reducción a forma normal, elección de la base de periodos) como **trabajo futuro / capítulo de resultados parciales**, sin necesidad de resolverlo completo si el tiempo de tesis no alcanza — un comité valora mucho más un análisis honesto del obstáculo que una solución forzada.
- [ ] Potencial efectivo: mostrar que, a diferencia del paper de referencia (que tenía dos ramas $V_\pm$ por el acoplamiento carga-carga), acá $E^2=B(r)(m^2+K^2/r^2)$ es **lineal en $E^2$**, así que hay una sola rama $V_{\rm eff}(r)=\sqrt{B(r)(m^2+K^2/r^2)}$. Este es un resultado físico genuino que vale la pena resaltar: la interacción $qQ$ no aparece en el sector radial en absoluto, solo en el sector angular vía $K$ — no hay "dispersión de Rutherford magnética" análoga a la del paper de referencia.

**Checkpoint de fase:** al cerrar esta fase tenés que poder responder, con una ecuación en la mano, "¿por qué mi radial es más difícil que la del paper que cito?" (grado 5 vs. 3) y "¿por qué mi radial es más simple en otro sentido?" (sin acoplamiento $qQ$ explícito, una sola rama).

---

## Fase 7 — Movimiento azimutal y temporal

- [ ] $\varphi(\theta)$: descomposición en fracciones parciales de $\dfrac{J-qQ(1-\cos\theta)}{\sin^2\theta}$ en $\dfrac{A}{1-\xi}+\dfrac{B}{1+\xi}$, integrar usando las mismas integrales estándar tipo $\arccos$ que en la Fase 5 (mismo tipo de integral, coeficientes distintos).
- [ ] $t(r)$: notar que, a diferencia del paper de referencia, $\dot t=E/B(r)$ **no** tiene término $-qQ/r$ (porque $A_t=0$: la carga eléctrica de la partícula no ve directamente la carga magnética del agujero negro en la componente temporal). Esto simplifica bastante esta sección respecto al paper de referencia.
- [ ] Para $K=0$: integrar $t(r)$ explícitamente usando las mismas funciones $\zeta,\sigma$ de Weierstrass obtenidas en la Fase 6.2.

**Checkpoint de fase:** verificar $q\to0$: $\varphi(\theta)\to$ la expresión estándar de un geodésico neutro (sin el término de fracciones parciales, que colapsa).

---

## Fase 8 — Observables: precesión del perihelio y efecto Lense–Thirring

- [ ] $\omega_r$ (periodo radial, del $K=0$ resuelto en Fase 6, o del caso general si llegaste a resolverlo), $\omega_\theta$ (de Fase 5), $Y_\varphi$ (de Fase 7).
- [ ] $\Delta_{\rm Perihelio}=\Omega_\varphi-\Omega_r$: calcular explícitamente para el subcaso $K=0$ (o el caso general si está disponible).
- [ ] $\Delta_{\rm Lense-Thirring}=\Omega_\varphi-\Omega_\theta$: **argumentar (no solo calcular) que se anula idénticamente**, apoyándote en el lema de la Fase 4 (vector de Poincaré): la anulación es consecuencia exclusiva de la estructura del sector $(\theta,\varphi)$ (carga en campo de monopolo de Dirac), y por lo tanto es **independiente de $B(r)$** — se cumple igual con o sin quintaesencia. Esto es un resultado limpio y publicable por sí solo.

**Checkpoint de fase:** el cálculo explícito de $\Omega_\varphi-\Omega_\theta$ (aunque sea solo para $K=0$) debe dar cero numéricamente, confirmando el argumento estructural.

---

## Fase 9 — Verificación numérica y figuras

- [ ] Script (Python/sympy + matplotlib) que:
  - resuelva $P_5(r)=0$ numéricamente para valores de prueba de $E,K,m,M,Q,\gamma$ y clasifique raíces reales/complejas (análogo a las Figs. 1–3 del paper de referencia, pero para tu $V_{\rm eff}$ de una sola rama);
  - grafique $V_{\rm eff}(r)$ para varios $K$, identificando $K_c$ crítico (ya no hay $Q_c,g_c$ separados como en el paper, solo $K_c$, porque no hay carga magnética de partícula);
  - integre numéricamente las ecuaciones de HJ (Fase 2) para trayectorias completas y las proyecte en el plano $x$–$z$, como Figs. 5–9 del paper de referencia, para verificar visualmente el movimiento cónico de la Fase 4.
- [ ] Guardar cada figura con su script generador (reproducibilidad — tu comité y tú mismo en seis meses lo van a agradecer).

**Checkpoint de fase:** las trayectorias numéricas deben mostrar visiblemente el cono de semiángulo $\theta_c=\arccos(-qQ/\mathcal J)$ predicho analíticamente en la Fase 4.

---

## Fase 10 — Redacción y comparación con la literatura

- [ ] Estructura de capítulos sugerida (mapeada a las fases de arriba):
  1. Introducción y motivación (quintaesencia + monopolos magnéticos en RG)
  2. Geometría de fondo y origen de $B(r)$ (Fase 1)
  3. Formalismo Hamilton–Jacobi y verificación Lagrangiana (Fases 2–4)
  4. Análisis de las ecuaciones de movimiento (Fases 5–7)
  5. Órbitas: clasificación y soluciones analíticas (Fase 6, con subcasos)
  6. Observables (Fase 8)
  7. Resultados numéricos (Fase 9)
  8. Conclusiones y trabajo futuro (el caso hiperelíptico general de la Fase 6.3 va acá si no se resolvió completo)
- [ ] Checkpoints de consistencia con la literatura a citar explícitamente: González–Olivares–Papantonopoulos–Saavedra–Vásquez (2017) [método], Kagramanova–Kunz–Hackmann–Lämmerzahl (2010) y Grunau–Kagramanova (2011) [funciones elípticas para partículas cargadas], tu propio paper de fotones (Jelvez–Olivares–Pincheira–Villanueva) [caso $m=0$], Kiselev (2003) [origen de $B(r)$].

---

## Resumen de las tres decisiones metodológicas que definen toda la tesis

1. **Punto de partida:** Hamilton–Jacobi (Fase 2), con Lagrangiano solo como verificación cruzada (Fase 3) — nunca al revés.
2. **El obstáculo real no resuelto por el paper de referencia:** el polinomio radial es de grado 5, no 3 (Fase 6) — la tesis debe tratarlo como resultado central, no como nota al margen.
3. **El resultado limpio que sí se hereda intacto del paper de referencia:** anulación del efecto Lense–Thirring, por argumento estructural de Poincaré (Fases 4 y 8), independiente de la quintaesencia.

Estas tres frases son, en esencia, el resumen ejecutivo de tu tesis. Si en algún punto no sabés por dónde seguir, volvé a esta sección.