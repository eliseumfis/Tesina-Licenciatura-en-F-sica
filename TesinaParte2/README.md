# TesinaParte2 — material nuevo de la extensión (dic-2026)

Aquí va todo lo nuevo de la extensión de la tesina: lo que sale de la revisión de referencias y las ideas propias (QPOs y rotación). No se mezcla con el material anterior del repositorio.

Lo de fuera de esta carpeta se usa **solo para leer**:
- `Parte observacional (QPOs)/`, `Idea rotación/` y `Procesos físicos en astrofísica (En progreso)/` (material previo);
- `python/fonts/` (EB Garamond) y `wolfram/nbgen.py` (generador de cuadernos .nb), que son herramientas compartidas.

## Estructura

Cada capítulo tiene cuatro subcarpetas:
- `latex/`: bloques listos para pegar en los .tex de la tesina;
- `python/`: verificación numérica y figuras;
- `graficos/`: figuras en PDF y PNG;
- `wolfram/`: generador y cuaderno .nb de respaldo.

| Carpeta | Contenido |
|---|---|
| `revision_referencias/` | Revisión de `Referencias/` y `ref nuevas/`: ideas calculables y citas por capítulo |
| `bib/` | Entradas .bib nuevas: `referencias_extension_dic2026.bib` (consolidado), `bib_cap9.bib`, `bib_cap10.bib` |
| `cap08_observables/` | Secciones nuevas del cap. 8 (ver abajo) |
| `cap09_qpos/` | Capítulo 9: QPOs (modelo de precesión relativista, MCMC, campo magnético en el horizonte) |
| `cap10_rotacion/` | Capítulo 10: Kerr–Newman diónico con quintaesencia (sector angular elíptico, Lauricella con a, Lense–Thirring, QPOs con espín, regiones de Penrose) |
| `caps_1_2_4_5_7_apendices/` | Párrafos y figuras cortas: citas nuevas (cap. 1), Rindler (cap. 2), párrafo AP1 (cap. 4), cono desarrollado (cap. 5), ergoesfera generalizada y mareas (cap. 7), apéndices |

## Cap. 8: secciones nuevas

| Sección | LaTeX | Python | Figura | Mathematica |
|---|---|---|---|---|
| Órbita circular crítica y radio de captura | `cap8_orbita_critica_shapiro.tex` | `cap8_critica_shapiro.py` | `cap8_orbita_critica` | `Capitulo8_Critica_Shapiro.nb` |
| Retardo de Shapiro | (mismo .tex) | (mismo .py) | `cap8_shapiro` | (mismo .nb) |
| Órbitas circulares fuera del plano ecuatorial | `cap8_fuera_ecuador.tex` | `cap8_fuera_ecuador.py` | `cap8_fuera_ecuador` | `Capitulo8_Fuera_Ecuador.nb` |

Pendientes del cap. 8:
- eficiencia η = 1 − E_ISCO;
- precesión débil con cargas;
- órbitas periódicas (z, w, v);
- σ_max, límite de deflexión fuerte, Lyapunov y QNMs eikonales;
- cota de γ en el Sistema Solar;
- precesión geodésica y efecto Sagnac.

## Cómo regenerar

Desde la raíz del repositorio, por ejemplo:

```
python TesinaParte2/cap08_observables/python/cap8_critica_shapiro.py
python TesinaParte2/cap08_observables/wolfram/gen_cap8_critica_shapiro.py
```

## Figuras favoritas de las referencias: dónde va cada una (11-12-2026)

Detalle de factibilidad en `revision_referencias/figuras_favoritas.md`. Columna "Estado": ✔ verificada en la sesión principal; ◐ hecha por una sesión paralela que se cortó por el límite de uso (falta su revisión final).

| Referencia (figura) | Archivo | Va en | Estado |
|---|---|---|---|
| Sun et al. 2022 (regiones de fotones) | `cap10_rotacion/graficos/cap10_regiones_fotones{,_gamma}` | Cap. 10 | ◐ |
| Hackmann y Xu (banda θ_min–θ_max) | `cap10_rotacion/graficos/cap10_banda_theta` | Cap. 10 | ◐ |
| Hackmann y Xu, versión estática (el cono es una recta) | `caps_1_2_4_5_7_apendices/graficos/cap5_proyeccion_cono` | Cap. 5, §5.3 | ◐ |
| Shaymatov et al. (panel de cuatro vistas) | `caps_1_2_4_5_7_apendices/graficos/cap5_cuatro_vistas` | Cap. 5, §5.3 | ◐ |
| Kumaran y Övgün (inmersión) | `cap08_fotones/graficos/cap2_inmersion` | Cap. 2, §2.3 | ◐ |
| Kumaran y Övgün (anillos) | `cap08_fotones/graficos/cap8_anillos`, `cap8_n_de_b`, `cap8_anillos_cargados` | Cap. 8, después de la deflexión | ◐ |
| Kumaran y Övgün (sombra con acreción) | `cap08_fotones/graficos/cap8_sombra_acrecion` | Cap. 8 | ◐ |
| González et al. (galería 3D) | `caps_1_2_4_5_7_apendices/graficos/cap7_galeria_{ligadas,criticas}` | Cap. 7, §7.3.3, después de la Fig. 7.6 | ✔ |
| Tang y Zhang 2023 (ΔE) | `caps_1_2_4_5_7_apendices/graficos/cap7_deltaE_{superficie,umbral}` | Cap. 7, sección nueva al final | ✔ |
| Bini, Geralico y Ruffini 2008 (líneas de fuerza y efecto Meissner) | `caps_1_2_4_5_7_apendices/graficos/cap7_bini_lineas` | Cap. 7, §7.2.3, después de la Fig. 7.2 | ✔ |

Las tres ✔ tienen LaTeX en `caps_1_2_4_5_7_apendices/latex/cap7_figuras_referencias.tex` (compila limpio) y respaldo en `caps_1_2_4_5_7_apendices/wolfram/Capitulo7_Figuras_Referencias.nb` (celdas probadas en la nube).

No se hicieron:
- el campo del RN magnetizado (Shaymatov, Fig. 1), porque es otro espaciotiempo;
- el diagrama de inmersión de las líneas de fuerza (Bini, Fig. 3);
- la superposición con la órbita de vacío al estilo Fathi (Fig. 5.13);
- las regiones de partículas cargadas con espín (opcional del cap. 10).

## Integración en la tesina (13-12-2026)

- Citas: `bib/AGREGAR_a_07-references.bib` reúne, sin duplicados, las 51 entradas que usan los bloques y que no están en `07-references.bib`. Reemplaza a los demás `.bib` de esta carpeta para pegar.
- Los seis bloques `.tex` compilan juntos (natbib, booktabs, hyperref) sin errores; solo quedan por enlazar los labels marcados `% AJUSTAR`.
- El bloque (A) de `cap08_fotones/latex/cap8_fotones.tex` (inmersión) se superpone con la Fig. 2.4 de la versión oficial: no pegar los dos.

## PDF integrado (actualizado el 15-12-2026)

Decisión del 15-12-2026: la tesina queda en los 8 capítulos originales y los apéndices. Los Caps. 9 (QPOs) y 10 (rotación) quedan fuera por ahora; su material sigue en `cap09_qpos/` y `cap10_rotacion/`.

`integracion/Tesina_integrada_guia.pdf`: la tesina oficial completa con las 23 piezas nuevas (N01 a N23) y la bibliografía (N24) intercaladas y marcadas, con una guía al comienzo.
Los archivos para pegar están en `integracion/para_pegar/`, las 18 figuras en `integracion/graficos/` y las 31 entradas `.bib` nuevas en `integracion/AGREGAR_a_07-references.bib`.
`integracion/Tesina_oficial_132p_recuperada.pdf` es la versión oficial de 132 páginas, recuperada sin marcas.
Para rehacerlo: `separar_piezas.py`, `compilar_nuevas.py <carpeta_build> <oficial.pdf>` y `ensamblar.py <carpeta_build> <oficial.pdf>`.
