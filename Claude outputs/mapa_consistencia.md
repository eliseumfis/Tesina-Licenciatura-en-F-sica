# Mapa de consistencia — Tesina Mauro Jelvez

Documento vivo, se actualiza cada vez que se revisa o edita un capítulo. Última actualización: hallazgos 1–4 de la revisión estructural inicial ya corregidos en el fuente (hallazgo 5 se deja tal cual, decisión del usuario); Introducción y capítulo 8 ya tienen label de capítulo (`cap:intro`, `cap:observables`). Se agregó el Apéndice C (16-09-2026): origen electrodinámico de la carga diónica + monopolo de Dirac, ver fila de la tabla; sigue como documento standalone, no integrado literalmente al main.tex real (que no vive en este repo).

## 1. Estructura general (orden y rol de cada capítulo)

| # | Archivo | Label | Rol |
|---|---|---|---|
| — | Introduccion.tex | `cap:intro` | Motivación, estado del arte, objetivos |
| 2 | capitulo2.tex | — (sin `\label{cap:...}` explícito) | Deriva $B(r)$ desde Einstein-Maxwell + quintaesencia de Kiselev; horizontes |
| 3 | capitulo3.tex | `cap:Dinamica` | Lagrangiano, Hamilton-Jacobi, separación de variables → ecuaciones radial/angular/azimutal/temporal; Euler-Lagrange como verificación cruzada |
| 4 | capitulo4.tex | `cap:Poincare` | Vector conservado de Poincaré $\vec{\mathcal J}$, cono invariante $\theta_c$, régimen $K\gg qQ_m$ y $K\ll qQ_m$ |
| 5 | capitulo5.tex | `cap:Movimiento_angular` | Solución cerrada $\theta(\lambda)$, período $\omega_\theta=2\pi/\mathcal J$ |
| 6 | capitulo6.tex | `cap:6` | Solución cerrada $\varphi(\lambda)$ y $t(r)$ (vía Lauricella $F_D^{(4)}$/$F_D^{(5)}$) |
| 7 | capitulo7.tex | `cap:r` | Movimiento radial: caída pura $K=0$ (Weierstrass), caso general $m,K\neq0$ (hiperelíptico, $\lambda(r)$ vía $F_D^{(4)}$), órbitas proyectadas |
| 8 | capitulo8.tex | `cap:observables` | Síntesis observacional: órbitas casi-circulares, precesión del periastro, deflexión ultrarelativista ($Q_m=0$ en todo el capítulo) |
| A | 06-appendix-1.tex | `cap:limites` | Límites de consistencia: $q\to0$, $\gamma\to0$, $Q\to0$, Schwarzschild puro, $m\to0$ (fotones) |
| B | 06-appendix-2.tex | `ap:lauricella` | Funciones de Lauricella $F_D^{(n)}$: derivación general, tabla de instancias usadas |
| C | apendice_C_dionico_completo.tex (raíz, standalone; pendiente integrar a main.tex real) | `apx:dirac` | Origen electrodinámico de $Q_e,Q_m$ (Einstein-Maxwell-Kiselev, deriva $B(r)$ desde $F_{\mu\nu}$ diónico) + monopolo de Dirac, cuantización y momento angular del campo (fusiona y reemplaza el apendice_C_dirac.tex anterior, que quedaba sin integrar) |

**Veredicto general:** la estructura es sólida y sigue el orden estándar de un tratamiento à la Carter/Chandrasekhar — geometría → separación de Hamilton-Jacobi → cantidad conservada nueva (Poincaré) → resolver cada sector en su propio capítulo (θ, φ+t, r) → sintetizar en observables → apéndices de límites y maquinaria matemática. El orden pedagógico dentro de cada capítulo (caso simple antes que general: $K=0$ antes que $K\neq0$ en cap. 7; HJ y luego Euler-Lagrange como check en cap. 3) también es el correcto.

**Punto de diseño a tener en cuenta (no es un error):** el Apéndice A no es "backmatter" pasivo — los capítulos 4, 5 y 8 lo citan inline como si fuera parte del argumento principal (ej. cap. 8 se apoya en `\ref{sec:b31}` para justificar $Q_m=0$ desde el primer párrafo). Está bien así, pero significa que renumerar o mover secciones del Apéndice A rompe referencias en tres capítulos distintos, no solo en el apéndice.

## 2. Notación fijada (para no reintroducir símbolos duplicados)

| Símbolo | Significado | Definido en |
|---|---|---|
| $M,Q,Q_e,Q_m,\gamma$ | masa, carga total, eléctrica, magnética de fondo, quintaesencia ($w_q=-2/3$) | Cap. 2, ec. `eq:lapso` |
| $m,q$ | masa y carga de la partícula de prueba (por unidad de masa) | Cap. 3 |
| $E,J$ | energía y momento angular azimutal conservados (constantes de Killing) | Cap. 3, ecs. `eq:t_conservacion`/`eq:phi_conservacion` |
| $K$ | constante de Carter generalizada, $K=\|\vec L\|$ | Cap. 3/4, ec. `eq:LK` |
| $\mathcal J$ | magnitud del vector de Poincaré, $\mathcal J=\sqrt{K^2+q^2Q_m^2}$ | Cap. 4, ec. `eq:Jmag_poincare` |
| $\mathcal J_z$ | componente $z$ de $\vec{\mathcal J}$, $\mathcal J_z=J$ | Cap. 4, ec. `eq:Jz_poincare` |
| $\theta_c$ | semiángulo del cono invariante | Cap. 4, ec. `eq:thetac` |
| $\tau,\lambda,t$ | tiempo propio, tiempo de Mino ($d\lambda=d\tau/r^2$), tiempo coordenado | Cap. 3/5/6 |
| $\epsilon$ | tiempo radial alternativo, $d\epsilon=d\tau/r$ (**solo** en caída radial $K=0$, cap. 7 — no confundir con $\varepsilon=qQ_m/K$ de cap. 4) | Cap. 7 |
| $b$ | parámetro de impacto, $b\equiv J/E$ (masivo ultrarelativista, cap. 8) o $b\equiv K/E$ (fotones puros, apéndice A) | Cap. 8 / Apéndice A |

Nota: $Q_m=0\Rightarrow K=J$ y $\mathcal J=K$ se usa repetidamente (cap. 8 completo, apéndice A §3) — es la restricción que colapsa el sector polar al plano ecuatorial.

## 3. Hallazgos concretos

1. ✅ **[Corregido] Auto-referencia rota en capitulo5.tex, línea 2:** *"Del capítulo \ref{cap:Movimiento_angular}, la ecuación polar escrita en \ref{eq:ecuación_angular}..."* — `cap:Movimiento_angular` era el label del propio capítulo 5. Corregido a `\ref{cap:Dinamica}` (capitulo3.tex, donde realmente vive `eq:ecuación_angular`).

2. ✅ **[Corregido] capitulo8.tex, línea 18:** *"La órbita es estable si $\mathcal R''(r_0)<0$, e inestable si $\mathcal R(r_0)>0$."* — corregido a $\mathcal R''(r_0)>0$ para la condición de inestabilidad, en paralelo con la de estabilidad.

3. ✅ **[Corregido] Ortografía inconsistente de Weierstrass:** "Weirstrass" (capitulo7.tex) y "Weierestrass" (06-appendix-2.tex) estandarizados a "Weierstrass" en todo el documento.

4. ✅ **[Corregido] Prefijo de label inconsistente en 06-appendix-1.tex:** `\label{eq:apex_q0temp}` / `\label{eq:apex_Q0temp}` (puestos sobre `\subsection`) renombrados a `sec:apex_q0temp` / `sec:apex_Q0temp`, consistente con el resto del apéndice.

5. ⏸️ **[Dejado tal cual — decisión del usuario] Duplicación de $\mathcal P_5(r)$:** 06-appendix-1.tex sigue reescribiendo el polinomio de quinto grado general bajo un label propio (`eq:p5a`) en vez de citar `\ref{eq:p5}` de capitulo7.tex. El usuario lo consideró irrelevante y decidió no tocarlo; queda anotado acá solo para que conste que fue una decisión consciente, no un olvido — por si en el futuro se edita uno de los dos polinomios y conviene recordar que existe el otro.

## 4. Pendiente / próximos pasos

- Los 4 hallazgos activos de la revisión estructural inicial ya están corregidos en el fuente (ver sección 3). Queda solo la revisión línea a línea propiamente dicha.
- Revisión línea a línea capítulo por capítulo (empezar por el que indique el usuario).
- Verificar que las figuras y sus captions en cada capítulo sigan coincidiendo con los scripts Python ya validados (cap. 8 ya se hizo en la sesión de figuras; falta el resto).
- Revisar bibliografía (.bib) por claves usadas: confirmado uso consistente de `Kiselev03`, `Cardenas2021`, `Villanueva`, `Olivares11`, `Pugliese11`, `Bini08`, `Das17`, `Gonzalez18`, `Carter1968`, `Chandrasekhar1983`, `Misner:1973`, `Schutz2009`, `GradshteynRyzhik2007`, `Poincare:1896`, `Dirac1931`, `McDonald:2015`, `Bronnikov01`, `Nam18`, `BenavidesGallego20`, `Khan21`, `Sun22`, `Chen25`, `Hasnain25`, `Ali26`, `Majeed15`, `Shaymatov21`, `Juraeva21`, `Majeed23`, `Haddad25`, `Polo25`, `Kumaran22` — sin duplicados ni variantes detectadas.
