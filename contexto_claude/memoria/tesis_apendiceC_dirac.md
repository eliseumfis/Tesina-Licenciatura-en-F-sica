---
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---
# Apéndice C — El monopolo de Dirac y su cuantización (02-09-2026, corregido)

Apéndice teórico/pedagógico (no una reducción de límite como A.2/B, sino
motivación física del término qQ_m que aparece en toda la tesina vía el
vector de Poincaré). Cinco secciones:

- C.1: el potencial diónico completo de la tesina (ec. 2.15) es
  A_mu dx^mu = -(Qe/r)dt - Qm cosθ dφ — es decir, **una sola expresión
  global A_φ=-Qm cosθ**, NO las dos cartas de Wu-Yang A_φ^(N,S)=Qm(cosθ∓1)
  (corrección hecha tras aviso del usuario: "mi A_φ es = -Q_m cosθ
  solamente"). Verificado (sympy): B_r=(1/(r²sinθ))∂_θA_φ = Qm/r² ✓. Esta
  forma simétrica es singular en AMBOS polos (θ=0,π), no solo en uno.
- C.2: se muestra que A_φ=-Qm cosθ es exactamente el PROMEDIO de dos
  cartas "buenas" Ã^(1)=Qm(1-cosθ) (regular en θ=0) y Ã^(2)=-Qm(1+cosθ)
  (regular en θ=π), cada una obtenida de la global por un corrimiento
  constante (transformación de norma local: Ã^(1)=Aφ+Qm, Ã^(2)=Aφ-Qm).
  El argumento de Dirac se aplica entre estas dos cartas regulares
  (que difieren en 2Qm en la banda ecuatorial donde ambas son válidas):
  univaluación de la fase Aharonov-Bohm ⇒ qQm=nħc/2. Mismo resultado
  final que con las dos cartas de Wu-Yang; la condición depende solo de
  la diferencia relativa 2Qm entre cartas regulares, no de cómo la
  tesina reparte la cuerda entre los polos.
- C.3: momento angular del campo carga-monopolo L_campo=-qQ_m r̂
  (Thomson 1904 / Poincaré 1896) — EXACTAMENTE el término que aparece en
  el vector conservado 𝒥=L_mecánica-qQ_m r̂ del Cap. 3 de la tesina.
  Verificado numéricamente (integración directa en (r,θ) explotando
  simetría azimutal, calcula E y B en el espacio directamente — no pasa
  por la fórmula de A_φ, por lo que no se vio afectado por la corrección
  anterior): L_z/(qg)→-1 independiente de q,g,d, error ~2%.
- C.4 (agregado a pedido del usuario, "considerar que también hay un
  A_t"): generalización diónica vía condición de Schwinger-Zwanziger
  q1g2-q2g1=nħc/2 para dos dyones. Con partícula=(q,0) [sin carga
  magnética propia] y agujero negro=(Qe,Qm): la condición da
  q·Qm-Qe·0=qQm — Qe se CANCELA IDÉNTICAMENTE. Esto confirma
  explícitamente, y de forma general, que Q_e (y por tanto A_t) entra en
  la DINÁMICA (acoplamiento mínimo qA_t en ec. 3.21/3.29) pero NUNCA en
  la condición TOPOLÓGICA de cuantización — justifica por qué 𝒥 y el
  rango |J-qQ_m|≤𝒥 usados en Caps. 5-7 involucran solo qQ_m, nunca qQe
  ni QeQm. (Esta sección no dependía de la convención de A_φ y no
  cambió en la corrección.)
- C.5: síntesis.

## Corrección importante (post-entrega inicial)
La primera versión entregada usaba por error el potencial de Wu-Yang en
dos cartas Qm(cosθ∓1) como si fuera la convención de la tesina, y el
script .wls tenía un bug en BrFromA (factor Sin[theta] espurio dentro de
la derivada). Ambos se corrigieron: el .tex ahora deriva todo desde
A_φ=-Qm cosθ (la convención real del usuario), y BrFromA en el .wls se
corrigió a D[Aphi[theta],theta]/(r² Sin[theta]) (sin el sin(theta) extra).
Las conclusiones físicas finales (qQm=nħc/2, L_campo=-qQm r̂, Qe se
cancela en Schwinger-Zwanziger) NO cambiaron — solo la derivación de C.1/C.2.

## Archivos entregados y commiteados al repo
(D:\Escritorio\github\Tesina Licenciatura en Física), versión corregida:
- `apendice_C_dirac.tex` (raíz) + `fases/apendice_C_dirac.pdf` (7 páginas,
  compila limpio, bibliografía real con Poincare:1896).
- `python/verificacion_dirac.py` (numpy, integración numérica del
  momento angular del campo) — sin cambios, no depende de A_φ.
- `wolfram/wls/verificacion_dirac.wls` (no ejecutado, sin wolframscript
  en el proyecto; balance de paréntesis/corchetes validado): ahora
  verifica el potencial global A_φ=-Qm cosθ, su relación (corrimiento
  constante) con las dos cartas buenas Ã^(1),Ã^(2), la condición de
  cuantización desde esa relación, y que Qe se cancela en
  Schwinger-Zwanziger.

## Revisión 16-09-2026: el usuario eligió ESTA versión (corta) como la
## definitiva, no la fusionada con el origen electrodinámico

Se le había ofrecido primero una versión fusionada mucho más extensa
(origen electrodinámico de Qe,Qm vía Einstein-Maxwell-Kiselev + este
contenido, ver tesis_apendiceC_dionico_completo.md, 10 páginas). El
usuario decidió quedarse con ESTA versión corta en cambio, pidiendo:
mejor estructura, y referencias reales sobre monopolos/dyones y sobre
mecánica cuántica (usa Zettili, preguntó si lo cubre).

Investigación en la web (confirmada, no asumida de memoria):
- **Zettili, "Quantum Mechanics: Concepts and Applications" (2ª ed.,
  Wiley, 2009): NO tiene ninguna sección sobre monopolos magnéticos ni
  la condición de cuantización de Dirac** (se revisó el texto completo
  buscando "monopole"/"Dirac quantization": cero resultados).
- **Sakurai & Napolitano, "Modern Quantum Mechanics" (3ª ed., Cambridge,
  2021): SÍ la tiene** — Sec. 2.7.5 "Magnetic Monopole", justo después
  de la Sec. 2.7.4 sobre el efecto Aharonov-Bohm (confirmado desde el
  índice de la editorial). Es la referencia de nivel mecánica-cuántica
  recomendada en el apéndice.
- Jackson, "Classical Electrodynamics" (3ª ed., 1998), Secs. 6.12
  ("On the Question of Magnetic Monopoles") y 6.13 ("Discussion of the
  Dirac Quantization Condition") — tratamiento clásico completo,
  confirmado vía el texto del libro.
- Artículos originales agregados a referencias.bib con datos verificados
  (DOI confirmado cada uno): Wu, T.T. & Yang, C.N. (1975), Phys. Rev. D
  12, 3845 (construcción de dos cartas sin cuerda); Schwinger, J. (1969),
  Science 165, 757 ("A Magnetic Model of Matter", dyones); Zwanziger, D.
  (1968), Phys. Rev. 176, 1489 (condición de cuantización diónica);
  Preskill, J. (1984), Ann. Rev. Nucl. Part. Sci. 34, 461 (revisión
  extensa teórica+experimental, para quien quiera profundizar).

Reestructuración: separó la motivación (C.1, ahora también con un
párrafo breve — sin re-derivar todo — sobre por qué Qe²+Qm² aparece en
B(r) por invariancia de dualidad eléctrica-magnética del tensor de
Maxwell, sin la derivación completa de Einstein-Maxwell-Kiselev que sí
tiene la versión fusionada) del desarrollo del campo del monopolo (C.2,
ahora con el flujo magnético 4πQm≠0 explícito antes del argumento de
Stokes), dejando C.3 (cuantización), C.4 (momento angular del campo),
C.5 (Schwinger-Zwanziger) y C.6 (síntesis + párrafo "Para profundizar"
con las referencias nuevas). Documento final: 7 páginas (vs. 7 de la
versión anterior sin las referencias nuevas ni la reestructuración —
prácticamente el mismo largo, como pidió el usuario).

Archivos actualizados en el repo (mismas rutas, sobrescritos):
`apendice_C_dirac.tex` (raíz), `fases/apendice_C_dirac.pdf`,
`referencias.bib` (raíz, con las 7 entradas nuevas: WuYang1975,
Schwinger1969, Zwanziger1968, Preskill1984, SakuraiNapolitano2021,
Jackson1998, Zettili2009). Los scripts `python/verificacion_dirac.py` y
`wolfram/wls/verificacion_dirac.wls` NO cambiaron (el contenido físico
verificado es idéntico, solo se reestructuró el texto y se agregaron
citas). La versión fusionada/extensa (`apendice_C_dionico_completo.*`)
sigue en el repo pero el usuario NO la eligió como final; se le ofreció
borrarla y no se hizo sin confirmación explícita.
