---
name: "tesis_apendiceC_dionico_completo"
description: Apéndice C fusionado (16-09-2026) — origen electrodinámico de la carga diónica (Einstein-Maxwell-Kiselev) + monopolo de Dirac, cuantización y momento angular del campo. Reemplaza/amplía el apendice_C_dirac.md anterior.
sources: [cowork]
---

# Apéndice C fusionado — "El agujero negro diónico: origen electrodinámico de Qe,Qm y el monopolo de Dirac" (16-09-2026)

A pedido del usuario ("nuevo apéndice dedicado a la carga diónica, monopolo
de Dirac etc., que explique todo a detalle"), se detectó primero que ya
existía un Apéndice C (ver tesis_apendiceC_dirac.md) centrado solo en la
cuantización de Dirac, pero **no integrado** a la estructura oficial de la
tesina (mapa_consistencia.md solo reconocía Apéndices A y B). Se preguntó
al usuario y eligió: "un solo apéndice grande que fusione todo" (origen
físico de la carga diónica + Dirac + cuantización + momento angular del
campo).

## Contenido nuevo (Secs. C.1-C.4, no existía antes)

Derivación completa, desde primeros principios y verificada en sympy
ANTES de escribirse, de por qué B(r)=1-2M/r+(Qe²+Qm²)/r²-γr:

- **C.2**: tensor de campo diónico F_μν=dA desde A_μ=(-Qe/r)dt-Qm cosθ dφ
  (ec. 2.15). Verificado: E_r=Qe/r², B_r=Qm/r², identidad de Bianchi
  dF=0 en las 4 ternas de índices, y flujo magnético total=4πQm≠0 (motiva
  la cuerda de Dirac de la Sec. C.5).
- **C.3**: tensor energía-momento electromagnético T^EM (unidades
  gaussianas G=c=1). Verificado T^t_t=T^r_r=-(Qe²+Qm²)/(8πr⁴),
  T^θ_θ=T^φ_φ=+(Qe²+Qm²)/(8πr⁴), traza nula. Explica el porqué físico
  de Qe²+Qm² (no Qe²-Qm² ni QeQm): invariancia de T^EM bajo rotaciones
  de dualidad eléctrica-magnética (E,B)→(E cosα+B sinα, B cosα-E sinα),
  aunque el invariante F_μνF^μν=2(Qm²-Qe²)/r⁴ sí distingue el signo.
- **C.4**: ecuaciones de Einstein-Maxwell-Kiselev completas. Tensor de
  Einstein re-derivado independientemente vía símbolos de Christoffel
  (NO se asumió la fórmula de memoria — un primer intento con signo
  incorrecto de G^t_t fue detectado y corregido por el chequeo contra el
  caso de libro RN puro, G^t_t=-Qe²/r⁴). Ansatz de Kiselev para
  quintaesencia T^q_t^t=T^q_r^r=3w_qγ/(8πr^{3(w_q+1)}) (normalización
  propia, DISTINTA de la de Kiselev 2003 por un factor 4π: Kiselev usa
  unidades 4πG=1, aquí 8πG=1 estándar — el B(r) físico final es idéntico,
  solo cambia la normalización intermedia de ρ_q). Resuelto vía
  sustitución u=rB(r), ODE de primer orden, integración exacta con
  w_q=-2/3: reproduce B(r) EXACTAMENTE con cero ajuste manual. Verificado
  además que la ecuación angular (θθ) de Einstein se satisface
  automáticamente con el mismo B(r) (chequeo de consistencia no trivial,
  independiente de la ecuación temporal usada para integrar). Chequeo
  numérico en parámetros de referencia (M=1,Qe=0.48,Qm=0.64,γ=0.05):
  B(r=3)=0.254444 por fórmula cerrada y por integral, coinciden a
  precisión de máquina.

## Contenido reusado sin cambios (Secs. C.5-C.9, ya verificado antes)

Cuerda de Dirac (dos cartas de Wu-Yang como transformación de norma de
la carta simétrica de la tesina), cuantización qQm=nħc/2, momento
angular del campo L_campo=-qQm r̂ (Poincaré/Thomson), y Schwinger-Zwanziger
diónico (Qe se cancela idénticamente) — contenido idéntico al
apendice_C_dirac.md anterior, solo renumerado (C.2→C.13, C.5→C.15, etc.)
para integrarse en el documento único.

## Archivos entregados (commiteados al repo D:\Escritorio\github\Tesina Licenciatura en Física)

- `apendice_C_dionico_completo.tex` (raíz, 9 secciones C.1-C.9, 20
  ecuaciones numeradas C.1-C.20) + `fases/apendice_C_dionico_completo.pdf`
  (10 páginas, compila limpio con pdflatex+bibtex, bibliografía real:
  Kiselev03, Tang23, Dirac1931, Poincare:1896, McDonald:2015 — todas ya
  existentes en referencias.bib, sin agregar entradas nuevas).
- `python/verificacion_origen_dionico_completo.py` (sympy): concatena
  verificación de F_μν/Bianchi/flujo, T^EM, Einstein-Maxwell-Kiselev
  (con el bug de signo de G^t_t detectado y corregido en vivo), y
  consistencia angular. Corre limpio de punta a punta (exit 0, todos los
  asserts pasan).
- `wolfram/wls/verificacion_origen_dionico_completo.wls`: Partes 1-4
  (nuevo, replica el cálculo sympy con Christoffel/Ricci manuales, sin
  paquetes de GR) + Parte 5 (reusa sin cambios el contenido de
  verificacion_dirac.wls). Sintaxis verificada con
  check_wolfram_syntax.py de la skill wolfram-backup-generator (balance
  de paréntesis OK); no ejecutado, no hay wolframscript en ningún
  entorno del proyecto.

## Nota sobre el estado del repo local del usuario

Se descubrió que el repo D:\Escritorio\github\Tesina Licenciatura en
Física tenía ~30 archivos (incluyendo apendice_C_dirac.tex,
apendice_A2_limites.tex, referencias.bib, capitulo8_observables.tex,
agujeros_extremos.tex, varios .tex de capítulos y varios PDFs de
referencias) marcados como borrados en el working tree pero presentes en
HEAD de git — es decir, existen en el historial pero no como archivos
locales actuales. Se recuperaron los necesarios para este trabajo vía
`git show HEAD:<archivo>`. El usuario podría querer investigar por qué
estos archivos desaparecieron localmente (¿se movieron a Overleaf?
¿borrado accidental?) — no se tocó nada del repo salvo agregar los 4
archivos nuevos de este apéndice y actualizar mapa_consistencia.md
(agregada fila de Apéndice C a la tabla de estructura).

## Pendiente

- El apéndice sigue siendo un documento standalone (como A.2 y el C
  anterior): al integrarlo al main.tex real de la tesina (que no vive en
  este repo, probablemente en Overleaf), reemplazar las citas en texto
  plano a ecuaciones de otros capítulos por `\eqref{}` reales.
- Si el usuario quiere, el `apendice_C_dirac.tex`/`.pdf` anterior
  (más corto, sin las Secs. C.2-C.4 nuevas) puede eliminarse del repo ya
  que su contenido está íntegramente incluido en la versión fusionada;
  no se borró proactivamente para no destruir nada sin permiso explícito.
