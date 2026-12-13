# Vínculos entre la tesina y el trabajo de Eduardo Ibar

Revisión del 11-12-2026. Fuentes: API de arXiv (búsquedas por autor), Crossref (metadatos por DOI), INSPIRE-HEP, ORCID y las páginas del IFA de la Universidad de Valparaíso y de ESO. La tabla de §2 y el `.bib` se verificaron en esas fuentes. El cálculo de §4 está en `vinculos_ibar_calculo.py`, en esta misma carpeta.

## Resumen

- **Persona.** Es **Eduardo Javier "Edo" Ibar Plasser**, profesor asociado del Instituto de Física y Astronomía (IFA) de la Universidad de Valparaíso, el mismo instituto del director de la tesina. Es **astrónomo observacional extragaláctico**: hace surveys en radio, infrarrojo y submilimétrico (Herschel, ALMA, JWST) y estudia la formación y evolución de galaxias. Se doctoró en Edimburgo en 2009.
- **No trabaja en relatividad general teórica.** No tiene ningún artículo en `gr-qc`. No hay coautorías con J. R. Villanueva: el "Villanueva" de sus artículos VALES es **Vicente** Villanueva, otro astrónomo. Tampoco trabaja en geodésicas, cargas en agujeros negros, quintaesencia ni QPOs de binarias de rayos X.
- **Veredicto: no hay vínculos sólidos de contenido** con el núcleo de la tesina (caps. 2–7, Aps. A–C) ni con la rotación (cap. 10). Hay tres puntos de contacto reales pero periféricos, ordenados en §3:
  1. espectro sincrotrón de poblaciones de electrones → AP4 (cita + cálculo corto);
  2. masas y tasas de Eddington de agujeros negros supermasivos → escalamiento del cap. 9 a AGN (cita + cálculo corto);
  3. lentes gravitacionales fuertes de galaxias submilimétricas → sec. 8.3 y fotones/sombra (solo cita de contexto).
- Lo más valioso es probablemente **institucional** (§5): está en el mismo instituto y tiene experiencia observacional (datos, estadística, ALMA y radio). No es una línea de investigación compartida.

## 1. Identificación

| Evidencia | Fuente |
|---|---|
| "Eduardo Ibar", académico del IFA de la U. de Valparaíso, doctor en astrofísica (nota de prensa sobre la primera imagen de un agujero negro, 2019) | [BioBioChile](https://www.biobiochile.cl/noticias/ciencia-y-tecnologia/astronomia/2019/04/10/amp/agujero-negro-es-como-fotografiar-desde-valparaiso-un-objeto-de-1-mm-que-esta-en-punta-arenas.shtml) |
| Ficha de profesor en el IFA-UV: PhD en Astronomía, Institute for Astronomy, U. of Edinburgh, 2009 | [ifa.uv.cl (perfil)](https://www.ifa.uv.cl/old/en/people/professors/eduardo-ibar) |
| Líneas según ESO: "observational cosmology, galaxy formation and evolution, AGN, deep radio, infrared and submillimetre surveys" | [ESO — astrónomos en Chile](https://eso.org/sci/activities/santiago/chilean.html) |
| IFA: investigador principal en evolución de galaxias en cúmulos (con Y. Jaffé y G. Candlish); catálogo Herschel-ATLAS (imágenes PACS) | [IFA extragaláctico](https://ifa.uv.cl/old/en/24-investigacion/extragalactico), [IFA 2016](https://ifa.uv.cl/old/en/2016-news-en/367-eduardo-ibar-from-ifa-hidden-universe-catalogue) |
| Firma como "E. Ibar", "Edo Ibar" o "Eduardo Ibar": unos **265 preprints únicos** en arXiv (2006–2026), todos en `astro-ph` (GA, CO, IM, SR, HE, EP) y **ninguno** en `gr-qc` | [arXiv au:Ibar_E](https://arxiv.org/search/?query=Ibar%2C+E&searchtype=author) · consultas `au:Ibar_E`, `au:Ibar_Edo`, `au:Ibar_Eduardo` en la API |
| INSPIRE lo registra como "Ibar, E." / "Ibar, Edo" / "Ibar, Eduardo", sin artículos de física teórica | [INSPIRE](https://inspirehep.net/authors?q=ibar) |

**Homónimos descartados** (para que no haya confusión):
- **Eduardo Ros Ibarra** (U. de Valencia / MPIfR): radioastronomía VLBI y Event Horizon Telescope, es decir, sombra de M87* y Sgr A*. Su trabajo sí tocaría la sección de fotones y sombra, pero **es otra persona** y otro apellido. Si el nombre que llegó a Mauro fuera "Ibarra" y no "Ibar", habría que rehacer esta revisión.
- Los "Eduardo Ibarra" de ORCID: ninguno trabaja en astrofísica ni en gravitación.
- Con el apellido exacto "Ibar" y con Chile o Valparaíso, **hay una sola persona** en astronomía y física. La identificación es segura.

**Líneas de investigación** (deducidas de los resúmenes):
1. Surveys profundos en radio (GMRT, VLA, e-MERLIN, EMU) e infrarrojo lejano y submilimétrico (Herschel-ATLAS, HerMES, SCUBA-2, LABOCA, AzTEC).
2. Correlación infrarrojo–radio e índice espectral sincrotrón de galaxias con formación estelar.
3. Gas molecular y atómico, [CII] y polvo con ALMA: VALES (investigador principal), ALPINE y ALPINE-CRISTAL-JWST.
4. Galaxias submilimétricas con lente gravitacional fuerte: H-ATLAS, Cosmic Seagull, G09v1.97.
5. Galaxias en cúmulos y filamentos: CHANCES (4MOST), GASP y Antlia.
6. JWST: líneas de emisión (JELS), cinemática y relación de Tully–Fisher a z = 4–6, y AGN de baja masa.
7. Antecedentes: geometría del toro de los AGN con rayos X (su tesis de magíster, con P. Lira).

## 2. Publicaciones

### 2a. Como primer autor (los siete que figuran en arXiv)

| Año | Título (abreviado) | Revista | arXiv |
|---|---|---|---|
| 2007 | Constraining torus models for AGNs using X-ray observations (con P. Lira) | A&A 466, 531–539 | [astro-ph/0605739](https://arxiv.org/abs/astro-ph/0605739) |
| 2008 | Exploring the infrared/radio correlation at high redshift | MNRAS 386, 953–962 | [0802.2694](https://arxiv.org/abs/0802.2694) |
| 2009 | Deep multi-frequency radio imaging in the Lockman Hole — I. The nature of the sub-mJy radio population | MNRAS 397, 281–298 | [0903.3600](https://arxiv.org/abs/0903.3600) |
| 2010 | Deep multi-frequency radio imaging in the Lockman Hole — II. The spectral index of submillimetre galaxies | MNRAS Lett. 401, L53–L57 | [0911.1954](https://arxiv.org/abs/0911.1954) |
| 2010 | H-ATLAS: PACS imaging for the Science Demonstration Phase | MNRAS 409, 38–47 | [1009.0262](https://arxiv.org/abs/1009.0262) |
| 2013 | Herschel reveals the obscured star formation in HiZELS Hα emitters at z = 1.47 | MNRAS 434, 3218–3235 | [1307.3556](https://arxiv.org/abs/1307.3556) |
| 2015 | A multi-wavelength exploration of the [CII]/IR ratio in H-ATLAS/GAMA galaxies out to z = 0.2 | MNRAS 449, 2498–2513 | [1503.01128](https://arxiv.org/abs/1503.01128) |

(Volúmenes y páginas de Crossref, por DOI.)

### 2b. Coautorías relevantes para este cruce

| Año | Artículo | Posición de Ibar | Revista | arXiv |
|---|---|---|---|---|
| 2010 | Negrello et al., *Detection of a population of submm-bright, strongly lensed galaxies* | 26/89 | Science 330, 800–804 | [1011.1255](https://arxiv.org/abs/1011.1255) |
| 2012 | Seymour et al., *Rapid coeval black hole and host galaxy growth in MRC 1138-262* | 15/33 | ApJ 755, 146 | [1206.5821](https://arxiv.org/abs/1206.5821) |
| 2014 | Dye et al., *H-ATLAS: modelling the first strong gravitational lenses* | 13/17 | MNRAS 440, 2013–2025 | [1311.5893](https://arxiv.org/abs/1311.5893) |
| 2015 | Magnelli et al., *FIR/radio correlation and radio spectral index … up to z ~ 2* | 10/24 | A&A 573, A45 | [1410.7412](https://arxiv.org/abs/1410.7412) |
| 2018 | Motta, **Ibar** et al., *The "Cosmic Seagull"* | 2/11 | ApJL 863, L16 | [1808.02828](https://arxiv.org/abs/1808.02828) |
| 2019 | Thomson et al., *Radio spectra and sizes of ALMA-identified SMGs: age-related spectral curvature?* | 19/24 | ApJ 883, 204 | [1904.08944](https://arxiv.org/abs/1904.08944) |
| 2025 | Solimano et al., *A hidden AGN powering [O III] nebulae in a protocluster at z = 4.5* | 26/51 | A&A 693, A70 | [2407.13020](https://arxiv.org/abs/2407.13020) |
| 2025 | Ren et al., *ALPINE-CRISTAL-JWST: revealing less massive black holes at high z* | 13/28 | MNRAS 544, 211–233 | [2509.02027](https://arxiv.org/abs/2509.02027) |
| 2026 | Kade et al., *Lens modeling and kinematics of G09v1.97* | 14/17 | (preprint) | [2601.14685](https://arxiv.org/abs/2601.14685) |
| 2026 | *An ALMA sub-kpc test of the Kennicutt–Schmidt relation in a strongly lensed DSFG* | 7/12 | (preprint) | [2609.40233](https://arxiv.org/abs/2609.40233) |

La lista completa está en [arXiv](https://arxiv.org/search/?query=Ibar%2C+E&searchtype=author). El grueso son artículos de consorcios (ALPINE, H-ATLAS, HerMES, JELS, CHANCES) en los que Ibar es uno de muchos autores.

## 3. Cruce con la tesina, por relevancia

### Vínculo 1 — Espectro sincrotrón de una población de electrones → AP4 (y AP3)
- **Resultado de Ibar.** En galaxias submilimétricas a z ~ 2, el índice espectral entre 610 MHz y 1.4 GHz es **α = −0.75 ± 0.06** (S ∝ ν^α), con dispersión 0.29. El espectro lo domina el sincrotrón ópticamente delgado, sin señales de enfriamiento por sincrotrón ni por Compton inverso con el CMB [Ibar2010spix]. Thomson et al. (2019, con Ibar) encuentran **curvatura espectral**: α ≈ −0.60 bajo 1.4 GHz y −1.06 sobre 1.4 GHz. Lo interpretan como pérdidas sincrotrón por edad [Thomson2019]. Magnelli et al. (2015, con Ibar) muestran que α no evoluciona con z [Magnelli2015].
- **Dónde se conecta.** En `Procesos físicos en astrofísica (En progreso)/AP4_ciclo_sincrotron.pdf`, que pasa del espectro de Schott de **una** carga en el agujero negro diónico al límite sincrotrón (Rybicki–Lightman, cap. 6). AP4 concluye que la emisión de una carga en la ISCO (ν₁ ≈ 220 Hz para 10 M☉) no se observa porque queda bajo la frecuencia de plasma. El paso natural que falta es el de una carga a una **población** de electrones, N(E) ∝ E^−p, que da S ∝ ν^−(p−1)/2. Eso es exactamente lo que mide Ibar.
- **Tipo.** Cita más una comparación corta (ya hecha en `vinculos_ibar_calculo.py`):
  - α = −0.75 ± 0.06 → **p = 2.50 ± 0.12**;
  - con Thomson+2019: p = 2.20 (bajo el quiebre) y 3.12 (sobre el quiebre);
  - quiebre observado Δα = −0.46, compatible con el **quiebre de Kardashev** de inyección continua, Δα = −0.5.

  Sirve como un párrafo de cierre en AP4, del tipo "el espectro de una población con el p observado".
- **Advertencia.** Es sincrotrón de rayos cósmicos acelerados por supernovas en campos galácticos de ~μG a 10 μG, **no** de un agujero negro. El vínculo es de física de procesos radiativos, no de la métrica diónica.

### Vínculo 2 — Agujeros negros supermasivos de baja masa → escalamiento del cap. 9 a AGN
- **Resultado de Ibar.** Ren et al. 2025 (con Ibar) identifican AGN de línea ancha a z = 4.4–5.7, con **M_BH = 10⁶–10^7.5 M☉** y **0.1 ≲ L_bol/L_Edd ≲ 1** [Ren2025]. Del mismo grupo, Solimano et al. 2025 [Solimano2025] y Seymour et al. 2012 discuten AGN oscurecidos y la tasa de acreción.
- **Dónde se conecta.** Con el cap. 9 (`TesinaParte2/cap09_qpos/`). Las frecuencias del modelo de precesión relativista escalan como 1/M, y la eficiencia η = 1 − E_ISCO (sec. de eficiencia del cap. 8/9) fija la tasa de acreción.
- **Tipo.** Comparación calculable (hecha en `vinculos_ibar_calculo.py`). El cálculo reproduce el ν_U M = 1842.5 Hz M☉ del cap. 9 (x₃:₂ = 6.75 M en Schwarzschild):

  | M_BH [M☉] | ν_U [mHz] | P_U [min] | P_L [min] | P_φ(ISCO) [min] |
  |---|---|---|---|---|
  | 10⁶ | 1.84 | 9.0 | 13.6 | 7.6 |
  | 10^6.5 | 0.58 | 28.6 | 42.9 | 24.0 |
  | 10⁷ | 0.18 | 90.5 | 135.7 | 75.8 |
  | 10^7.5 | 0.058 | 286 | 429 | 240 |

  Estos períodos están en el sistema en reposo. A z ≈ 5 se observan multiplicados por (1 + z) ≈ 6.

  Con η = 5.72 % (Schwarzschild), 6.89 % (Q/M = 0.80, ajuste RN) y 8.14 % (extremo), Ṁ = λ L_Edd/(η c²) va de **0.003 a 1.2 M☉/año** en el rango de Ren et al.
- **Advertencia.** Ibar y su grupo **no** miden variabilidad temporal: no hay QPOs en sus datos y a z ~ 5 no son medibles. El vínculo sirve para un párrafo en las limitaciones o extensiones del cap. 9: "el modelo escala a AGN; para las masas de agujeros negros a z ~ 5 de Ren et al. 2025, los QPOs 3:2 tendrían períodos de minutos a horas". Para un caso real habría que usar QPOs de AGN cercanos, por ejemplo RE J1034+396, que **no se verificó en esta revisión** y no viene de Ibar.

### Vínculo 3 — Lentes gravitacionales fuertes → sec. 8.3, Ap. A.4.2 y fotones/sombra
- **Resultado de Ibar.** Es coautor del descubrimiento de que los surveys submilimétricos de Herschel seleccionan lentes fuertes con eficiencia cercana al 100 % [Negrello2010]. También del modelado de los primeros lentes de H-ATLAS (perfiles de densidad de masa) [Dye2014] y del "Cosmic Seagull", con magnificación de hasta ~50 detrás del Bullet Cluster, donde es segundo autor [Motta2018].
- **Dónde se conecta.** Con la sec. 8.3 ("Deflexión de una partícula ultrarrelativista"), el Ap. A.4.2 ("Deflexión de la luz") y `TesinaParte2/cap08_fotones/` (anillos, n(b), sombra).
- **Tipo.** Solo cita de contexto en la introducción de 8.3, del tipo "la deflexión de la luz es hoy una herramienta observacional rutinaria [Negrello2010, Dye2014]".
- **Advertencia.** Son lentes de **galaxias y cúmulos** en campo débil con aproximación de lente delgada, a escalas de kpc. La tesina trata la deflexión en campo fuerte cerca de un agujero negro estelar o supermasivo. El término de Kiselev −γr da, en campo débil, una aceleración constante extra ~γc²/2, que en principio afecta los lentes a escala galáctica. Acotar γ con los lentes de H-ATLAS sería una **extensión especulativa**: γ no es universal en el modelo de Kiselev (depende de la fuente), la integral de deflexión de un potencial lineal no converge sin un corte, y no es un tema de Ibar. **No se recomienda** para la tesina.

### Contexto adicional (sin cálculo)
- **Ibar & Lira 2007** [IbarLira2007]: el toro oscurecedor de los AGN restringido con columnas de rayos X; el mejor modelo es un toro tipo "dona" con densidad exponencial en el ángulo. Podría citarse en la introducción (cap. 1, contexto astrofísico de los agujeros negros con acreción), pero no se relaciona con ningún cálculo.
- **Ibar et al. 2008** [Ibar2008FIRC]: la correlación infrarrojo–radio; es solo contexto de AP4.

### Lo que **no** tiene vínculo
Para no inflar, esto queda explícitamente fuera:
- cono de Poincaré (cap. 4);
- soluciones exactas con Weierstrass y Lauricella (caps. 5–7);
- QPOs de binarias de rayos X y el MCMC (cap. 9, salvo el escalamiento del vínculo 2);
- Kerr–Newman diónico con quintaesencia (cap. 10);
- órbita crítica, retardo de Shapiro y órbitas fuera del ecuador;
- sobrecarga del horizonte (ΔE);
- sombra y regiones de fotones (eso sería Ros Ibarra/EHT, no Ibar);
- reacción de radiación (`Idea radiación/`);
- AP1–AP3.

Ibar no tiene trabajo en monopolos magnéticos, cargas de agujeros negros, quintaesencia ni dinámica de partículas de prueba.

## 4. Cálculo de comparación

`TesinaParte2/revision_referencias/vinculos_ibar_calculo.py` se ejecuta en menos de 1 s.
- Reproduce x₃:₂ = 6.75 M y ν_U M = 1842.5 Hz M☉ del cap. 9, con los asserts 3:2 y x₃:₂.
- Escala a 10⁶–10^7.5 M☉ y calcula Ṁ para las tres η del cap. 9.
- Convierte α en p con p = 1 − 2α y compara con el quiebre de Kardashev.

Son relaciones estándar (Rybicki–Lightman, ec. 6.22; Shakura–Sunyaev para L = ηṀc²). No hay fórmulas nuevas de la tesina, así que no hace falta un respaldo en Mathematica más allá de lo que ya existe para el cap. 9. Si Mauro incorpora el párrafo de AP4, conviene agregar la conversión α → p al `.nb` de AP4.

## 5. Posible colaboración (lectura honesta)

- **Sí tiene sentido:**
  - consultarle, como colega del mismo instituto, la parte observacional: cómo presentar datos con incertidumbres asimétricas, priors de masa y el uso de MCMC en el cap. 9;
  - pedirle una lectura de AP4 desde el lado observacional del sincrotrón.

  Su experiencia en radio y estadística de surveys es útil, aunque la temporización en rayos X no es su área.
- **No tiene sentido presentarlo como** una línea de investigación común ni proponerle un artículo conjunto sobre la métrica diónica: su producción no toca la relatividad general teórica.
- Una extensión que sí conecta ambos mundos sería **la emisión sincrotrón de un disco o corona alrededor de un agujero negro magnéticamente cargado**: el espectro de la población (p ≈ 2.5) en el campo del monopolo B = Q_m/r², comparado con los límites de radio de AGN. Es un proyecto nuevo y de largo plazo, no un vínculo existente. Además, el cap. 9 ya muestra que con Q_m/M ~ 0.8 los campos (~10¹⁷ G) hacen inaplicable la descripción de partícula de prueba.

## 6. Entradas `.bib`

`TesinaParte2/bib/bib_ibar.bib` tiene 10 entradas, todas verificadas por DOI en Crossref y con el eprint de arXiv:
- prioritarias: `Ibar2010spix`, `Thomson2019`, `Magnelli2015` (AP4); `Ren2025` (cap. 9); `Negrello2010`, `Dye2014`, `Motta2018` (sec. 8.3);
- de contexto: `Ibar2008FIRC`, `IbarLira2007`, `Solimano2025`.

Ninguna estaba en `referencias.bib` ni en los otros `.bib` de `TesinaParte2/bib/`.
