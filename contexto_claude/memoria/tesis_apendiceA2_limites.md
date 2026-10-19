---
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---
# Apéndice A.2 — Límites de consistencia del caso general (01-09-2026)

Construido y verificado el Apéndice A.2 (continuación de A.1 sobre F_D^(n) de
Lauricella): demuestra que las fórmulas generales de los Caps. 5-7 (partícula
masiva cargada en RN+quintaesencia diónico) se reducen correctamente a cuatro
casos límite conocidos. Cuatro subsecciones A.2.1-A.2.4, cada una con
deducción paso a paso desde la ecuación exacta del PDF, interpretación física
y comparación explícita con la literatura, todo en LaTeX con `\boxed{}`.

## Los cuatro límites y su resultado

- **A.2.1 (q→0, partícula neutra):** P5(r) y V_±(r) colapsan a la dinámica
  geodésica neutra estándar en el mismo fondo; Θ(θ)→-J²cot²θ (ec. 3.26);
  cos θ_c→0 (plano ecuatorial); dφ/dλ→J constante. Autoconsistente.
- **A.2.2 (γ→0, sin quintaesencia):** a5=m²γ→0, P5 (grado 5) colapsa
  exactamente a P4 (grado 4, RN diónica pura). V_±(r)|_{γ=0,m=1,Qm=0}
  coincide **exactamente** (sin diferencia de signo ni normalización) con la
  ec. (7) de Pugliese, Quevedo & Ruffini, PRD 83, 104052 (2011) — bib key
  `Pugliese11`. También: la F_D^(4) hiperelíptica de 4 variables colapsa a
  F_D^(3) (forma de Legendre, sn/cn de Jacobi) vía la clasificación de la
  Sec. A.1.4/Tabla A.1.5.
- **A.2.3 (Q→0, y opcionalmente γ→0 también):** B(r)→1-2M/r-γr
  (Schwarzschild-quintaesencia) y, con γ→0 también, →1-2M/r puro. La ecuación
  radial se reduce a la ecuación de órbita de Binet clásica
  d²u/dφ²+u=M/K²+3Mu² — coincide con Chandrasekhar (1983) y MTW
  (`Chandrasekhar1983`, `Misner:1973`).
- **A.2.4 (caso fotónico, m→0):** HALLAZGO ORIGINAL (no documentado antes en
  la tesina): la ec. (7.35) del PDF solo se recupera exactamente si se toma
  m→0 **Y** q→0 juntos — tomar solo m→0 con q≠0 fijo deja un término residual
  qQe·r²(qQe-2Er) que NO aparece en (7.35). Los límites m→0 y q→0 conmutan
  (justificación física: un fotón real no tiene carga), y su composición
  reproduce (7.35) exactamente. Verificado que la solución cn/sn de Jacobi
  tipo OFK (ec. 7.56) satisface la ODE (7.38) numéricamente (scipy,
  error relativo ~10⁻⁵-10⁻⁶). Comparación con el trabajo previo del propio
  autor sobre geodésicas nulas en el mismo fondo (Jelvez, Olivares,
  Pincheira, Villanueva, 2026, bib key `Villanueva` — ojo: esta entrada del
  .bib está marcada como placeholder sin confirmar por el propio usuario,
  ver referencias.bib).

## Verificación

- Simbólica (sympy 1.14.0, instalado en el contenedor cloud — NO disponible
  localmente): todas las aserciones pasan, incluido el hallazgo del término
  residual qQe·r²(qQe-2Er).
- Numérica (scipy `ellipj`): fórmula OFK (7.56) satisface la ODE (7.38),
  error relativo máx ≈2.27e-5 (dominio φ∈[1e-4,0.6], antes de la asíntota de
  1-Λsn² para Λ>1).
- Respaldo Wolfram Mathematica (`.wls`) con los mismos cuatro chequeos más
  verificación numérica vía `JacobiSN` — no ejecutado (no hay wolframscript
  en ningún entorno de este proyecto), entregado para que el usuario lo
  corra.

## Archivos entregados (commiteados al repo D:\Escritorio\github\Tesina Licenciatura en Física)

- `apendice_A2_limites.tex` (raíz) + `fases/apendice_A2_limites.pdf`
  (12 páginas, documento standalone report-class con
  `\theequation`→A.2.\arabic{}, bibliografía real vía natbib+apalike+
  referencias.bib real del usuario; nota de compilación al inicio explica
  que las citas a ecuaciones de Caps. 2-7/A.1 están en texto plano ya que
  es un documento independiente — al integrar a main.tex real, reemplazar
  por `\eqref{}`).
- `python/verificacion_limites_apendiceA2.py` (sympy, symbolic).
- `python/verificacion_sn_generico_apendiceA2.py` (scipy, numeric OFK check).
- `wolfram/wls/verificacion_limites_apendiceA2.wls` (Mathematica backup).

## Notas de compilación (solo relevantes para recompilar en este entorno)

- El contenedor cloud no tiene `texlive-lang-spanish` (babel), por eso el
  documento standalone NO usa `\usepackage[spanish]{babel}` — si se integra
  al main.tex real (que sí lo usa en Overleaf), no hay problema.
- El `referencias.bib` real usa macros de journal estilo ADS (`\prd`,
  `\epjc`) no definidas por defecto — el documento standalone las define
  manualmente en el preámbulo; si el main.tex real ya usa el paquete
  AASTeX o define estas macros, no haría falta duplicarlas.
