---
name: cross-verification
description: Verifica numéricamente en Python cualquier fórmula analítica nueva (derivación, polinomio, reducción a un caso límite, transformación algebraica) ANTES de darla por buena o de traducirla a Mathematica, en el proyecto de tesina sobre geodésicas/órbitas en el agujero negro magnéticamente cargado con quintaesencia. Usar SIEMPRE después de derivar algo a mano y antes de escribir código Wolfram, escribir una figura, o afirmar que un resultado "se reduce a" otro caso conocido — incluso si la derivación parece simple o el usuario no pide explícitamente "verificalo". También usar cuando el usuario reporte un resultado que no coincide con lo esperado, para diagnosticar si el error está en el álgebra, en el código, o en una convención de signo. Incluye una checklist de errores ya cometidos en este proyecto para no repetirlos.
---

# Verificación numérica cruzada Python ↔ Mathematica

## Por qué existe esta skill

En este entorno no hay `sympy`, `mpmath`, ni acceso a `wolframscript` — así que no hay forma de
verificar una fórmula simbólicamente contra un solver. La única red de seguridad real es numérica:
evaluar la fórmula nueva contra casos aleatorios, contra una integración/cuadratura independiente,
o contra un caso límite conocido, usando `numpy`/`scipy`. El orden importa: primero se verifica en
Python, y solo cuando eso pasa se traduce el resultado a Mathematica (ver la skill
`wolfram-backup-generator`) o se usa en una figura (ver `thesis-figure-generator`). Traducir una
fórmula sin haberla verificado numéricamente antes es, en este proyecto, la causa más común de
tener que rehacer un artefacto (documento, script, figura) más tarde.

## Flujo de trabajo

1. **Elegir el método de verificación según el tipo de resultado:**
   - Fórmula cerrada que reemplaza una integral o una EDO (por ejemplo λ(r) vía Lauricella F_D,
     o θ(γ) trigonométrica cerrada): comparar contra cuadratura directa (`scipy.integrate.quad`)
     Y contra integración numérica independiente de la EDO original (`scipy.integrate.solve_ivp`)
     — las dos vías dan más confianza que solo una, porque son errores de naturaleza distinta.
   - Transformación algebraica/polinomial (depresión de Tschirnhaus, cambio de variable en un
     polinomio, paso de P5(r) a P3(r) en un límite K=0, etc.): verificar por composición
     polinomial directa con `numpy.poly1d` sobre coeficientes concretos, y repetir con varios
     conjuntos de parámetros numéricos aleatorios — nunca confiar en la fórmula "de memoria" para
     coeficientes binomiales o transformaciones estándar; ya hubo un error real de este tipo en
     el proyecto (un coeficiente 6a₄³/(25a₅²) que debía ser 4a₄³/(25a₅²)).
   - Checkpoint de caso límite (m→0, K=0, q→0, Qe→0, etc.): evaluar la fórmula general en el
     límite numérico (parámetro → valor muy pequeño, no exactamente cero si hay una división) y
     comparar contra la fórmula específica ya conocida para ese caso (por ejemplo el polinomio
     cuártico de JOPV para fotones, o Weierstrass para K=0).
   - Cantidad conservada a lo largo de una órbita integrada (por ejemplo el vector de Poincaré
     𝒥⃗, o K²): integrar la órbita completa y evaluar la cantidad en cada punto del tiempo —
     ver más abajo la nota sobre usar las velocidades exactas del integrador.

2. **Reportar el orden de magnitud del error, no solo "coincide" o "no coincide".** Este
   proyecto usa umbrales como referencia: ~1e-10 a 1e-12 para checkpoints algebraicos exactos,
   ~1e-6 a 1e-9 para comparaciones con cuadratura, ~1e-5 a 1e-7 cuando hay diferenciación finita
   de por medio. Si el error da mucho más grande que lo esperable para el método usado, es señal
   de un bug o de una convención de signo distinta, no de "ruido numérico normal".

3. **Solo después de que el error sea razonable, pasar el resultado a Mathematica o a una figura.**

## Checklist de errores ya conocidos en este proyecto (revisar antes de dar algo por bueno)

- **matplotlib mathtext**: `\mathcal P_5(r)` (con espacio, sin llaves) rompe el parser
  (`ParseFatalException`). Usar siempre `\mathcal{P}_5(r)` con llaves explícitas. Revisar todo
  string con `\mathcal` en labels/títulos antes de correr un script de figuras.
- **Glifo 𝒥 (MATHEMATICAL SCRIPT CAPITAL J, U+1D4A5)**: no está en la fuente DejaVu Sans por
  defecto de matplotlib — genera un glifo faltante (recuadro) en vez del símbolo. Usar `J` plano
  en figuras, reservar 𝒥 para el texto/LaTeX del documento.
- **Verificación de cantidades vectoriales conservadas sobre una órbita integrada**: usar las
  velocidades EXACTAS del vector de estado del integrador ODE (`scipy.solve_ivp` con
  `dense_output=True`, o el estado interno de `NDSolve` en Mathematica) — NO diferencias finitas
  sobre el array de posiciones ya guardado. La diferencia de precisión es de ~3 órdenes de
  magnitud (≈1e-4 con diferencias finitas vs. ≈1e-7 con el estado exacto del integrador), y puede
  ser la diferencia entre una verificación convincente y una que genera dudas razonables.
- **Horizontes con quintaesencia (γ≠0)**: `r²f(r)=0` es CÚBICA (no cuadrática), porque
  `B(r) = 1 - 2M/r + Q²/r² - γr`. Usar `numpy.roots` sobre los 3 coeficientes
  `[-γ, 1, -2M, Q²]`, no la fórmula cuadrática de Reissner-Nordström puro (que ignora el término
  γr y da resultados incorrectos apenas γ≠0).
- **Condiciones iniciales de una EDO de 2do orden en un punto de retorno**: si `x(0)` es un punto
  de retorno real (`f(x(0))=0`), usar `x'(0)=0` exactamente, sin epsilon de arranque. Si `x(0)`
  es un punto genérico (no un punto de retorno), calcular `x'(0)=±√f(x(0))` — no asumir
  `x'(0)=0` salvo que sea realmente un punto de retorno.
- **Búsqueda numérica de un extremo local de V_eff(r) (barrera de potencial)**: al buscar cambios
  de signo de `V_eff'(r)` en una grilla fina, verificar el signo antes/después con un offset no
  demasiado chico (≥5e-2, no 1e-4) — cerca de extremos muy planos un offset minúsculo puede
  quedar dentro del ruido de redondeo y dar un falso negativo.
- **Rango válido de la constante de Hamilton-Jacobi J** (para que existan θ1,θ2 reales dado K,q,Q
  en el caso diónico/magnético): el rango permitido es `|J-qQ| ≤ 𝒥 = √(K²+q²Q²)`; fuera de ese
  rango el discriminante sale negativo (ξ± complejos) y no hay solución física — chequear esto
  antes de reportar "no da real" como si fuera un bug.
- **Más allá del horizonte externo r_++ (con γ≠0)**: la dinámica radial no está acotada
  (`V_eff(r)→-∞` por el término `-γr` dominante), así que una órbita que cruza r_++ escapa a
  `r→∞` genuinamente — no es un bug de la integración numérica si una órbita "explota" ahí; hay
  que cortar la integración antes con un evento de parada si el objetivo es una órbita acotada.

## Qué hacer si el error es más grande de lo esperado

No asumir automáticamente que la fórmula analítica está mal. Revisar en este orden: (1) una
convención de signo distinta entre dos partes del cálculo (este proyecto ya tuvo un caso real de
A_t=+Qe/r vs. A_t=-Qe/r usados en documentos distintos sin que fuera obvio); (2) un error de
transcripción de coeficientes al pasar de la derivación en papel al código; (3) recién ahí,
un error real en el álgebra. Documentar cuál de los tres terminó siendo, para dejar rastro.

## Recursos

- `scripts/verify_polynomial_transform.py` — plantilla para verificar una transformación
  polinomial (ej. depresión de Tschirnhaus) por composición directa con `numpy.poly1d` sobre
  varios juegos de parámetros aleatorios.
- `scripts/verify_conserved_quantity.py` — plantilla para integrar una órbita con
  `scipy.integrate.solve_ivp` (con `dense_output=True`) y verificar una cantidad conservada
  usando las velocidades exactas del estado del integrador.
