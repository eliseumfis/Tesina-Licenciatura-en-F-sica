# Revisión de la carpeta `Referencias/` (11-12-2026)

Se revisaron los 63 PDF: los 32 de la carpeta principal y los 31 de `ref nuevas/`. De cada paper se leyeron el resumen, las leyendas de las figuras y las conclusiones; donde hacía falta, también las secciones clave.

Duplicados en la carpeta:
- `ref nuevas/` repite dos papers que ya estaban: Probing… quintessence and cloud of strings (= Cardenas2021) y The RN black hole surrounded by quintessence may not be destroyed (= Tang23).
- En la carpeta principal ya había pares repetidos: Magnetic monopoles and dyons revisited, Motion of magnetically charged particles… stringy, Periodic timelike motion…, Shadows of magnetically charged rotating… y Tang.

---

## A. Ideas calculables con lo que ya tienes, ordenadas por (impacto × costo)

### 1. Órbitas circulares estables fuera del plano ecuatorial (Q_m ≠ 0). Prioridad alta.
**Papers:**
- Li, Del Grosso y Kaplan, *Off-Equatorial Orbits around Magnetically Charged Black Holes* (2026);
- Nakao, *Motion of a charged test particle around a static black hole in a monopole magnetic field* (arXiv:2512.03484);
- Hackmann y Xu (Kerr–Newman con carga magnética).

**Qué hacen:** Li et al. encuentran órbitas circulares estables a latitud fija, con tan θ = ∓K/(qP) (su ec. 17), para un RN magnético sin carga eléctrica y sin quintaesencia. La desviación es máxima en la ISCO, y el radio mínimo es el de la esfera de fotones.

**Conexión con la tesis:** es exactamente tu cono del cap. 4, θ_c = π/2 + arctan(qQ_m/K), en el límite Q_e = γ = 0. Tu caso diónico con quintaesencia lo generaliza: la órbita circular está en el cono y su radio sale del potencial radial del cap. 8 con K en lugar de J.

**Prueba rápida ya hecha** (M = 1, Q_e = 0.18, Q_m = 0.24, γ = 0.001, m = 1):

| q | r estables | K | desviación del ecuador |
|---|---|---|---|
| −5 | 6.20 – 34.12 | 4.77 – 7.01 | 14.1° (ISCO) → 9.7° (OSCO) |
| −2 | 6.01 – 28.84 | 3.97 – 5.51 | 6.9° → 5.0° |
| 0 | 6.01 – 24.67 | 3.40 – 4.44 | 0° (tu ventana del cap. 8) |
| +2 | 6.15 – 19.53 | 2.77 – 3.29 | 9.8° → 8.3° |
| +5 | no hay órbitas estables | | |

**Lo nuevo respecto de Li et al.:**
- la quintaesencia cierra la banda por fuera (OSCO), así que las órbitas inclinadas viven en un anillo de latitud acotado;
- la atracción coulombiana (qQ_e < 0) ensancha la ventana y la repulsión la cierra.

**Figura llamativa:** un corte (ρ, z) con los horizontes, la ISCO y la OSCO, y la familia de órbitas sobre sus conos, como la Fig. 3 de Li et al.

**Extra:** la estabilidad frente a radiación sincrotrón. Engancha con tu carpeta *Procesos físicos en astrofísica* (Larmor covariante).

**Dónde va:** sección nueva del cap. 8 (el capítulo hoy se restringe a Q_m = 0), o puente entre los caps. 4 y 8.

**Costo:** 2–3 días.

### 2. Complementos de la nueva §8.4 (órbita crítica). Prioridad alta, y una parte es obligatoria.
**Papers:**
- Zhou, Chen y Jia, *Effect of electric interaction on the deflection and gravitational lensing in the strong field limit* (2022);
- Pang y Jia, *Gravitational lensing of massive particles in RN* (2019);
- *Schwarzschild BH surrounded by quintessence: null geodesics* (exponente de Lyapunov);
- Hasnain25 (QNMs).

**Obligatorio:** Zhou et al. ya mostraron, en RN y con partículas masivas de velocidad v, que la repulsión eléctrica reduce b_c y que existe un q_max donde la esfera de partículas desaparece. La §8.4 debe citarlos y presentarse como generalización: ultrarrelativista, con quintaesencia, cuártica cerrada y teorema de la envolvente.

**Calculable:**
- el σ_max donde deja de existir la órbita crítica;
- el coeficiente logarítmico del límite de deflexión fuerte, δφ ≃ −ā ln(b/b_C − 1) + b̄, sacado de tu fórmula elíptica exacta (Fig.: exacta vs. límite fuerte);
- el exponente de Lyapunov λ(σ) de la órbita crítica;
- los QNMs eikonales ω ≈ ℓΩ_c − i(n + ½)λ con q = 0, para compararlos con la tabla de Hasnain25.

**Costo:** 1–2 días.

### 3. Cota del Sistema Solar sobre γ a partir de tu retardo de Shapiro. Prioridad media-alta.
**Papers:**
- Carloni, Grumiller y Preis, *Solar system constraints on Rindler acceleration* (2011);
- Grumiller, *Model for gravity at large distances* (2010);
- Cárdenas et al. 2021.

**Conexión:** el término de Rindler 2ar de Grumiller es tu −γr con a = −γc²/2. Comprobado: su corrección a la deflexión, 4M/r₀(1 − a r₀²/2M), es 4M/r₀ + γr₀, la misma que tu límite débil 4M/b + γb.

**Cálculo:** su cota por eco de radar es |a| < 3 nm/s², o sea |γ| ≲ 2|a|/c² ≈ 7×10⁻²⁶ m⁻¹. Cárdenas et al. obtienen ~10⁻²⁰ m⁻¹ por corrimiento al rojo. Se puede rehacer la cota con tu fórmula de la §8.5 (término γ(R_E√… + R_R√…)/2) aplicada a Cassini, y agregarla como párrafo de la §8.5.

**Pendiente:** comprobar que su fórmula de radar coincide con la tuya término a término.

**Costo:** 1 día.

### 4. "Desenrollar el cono". Prioridad media, con mucho impacto visual.
**Paper:** Lynden-Bell y Nouri-Zonoz, *Classical monopoles: Newton, NUT space, gravomagnetic lensing and atomic spectra* (1998).

**Qué hacen:** todas las órbitas están sobre conos. Al cortar el cono y aplanarlo, la órbita es una cónica plana, y la precesión sale de la "brecha" del cono desarrollado, de ángulo 2π(1 − sin θ_c).

**Para la tesis:**
- en el cono desarrollado, la órbita es plana en (r, ψ), con dψ/dλ = 𝒥;
- el avance en φ por período radial es el avance en ψ dividido por sin θ_c.

**Figura:** la órbita 3D sobre el cono junto a la misma órbita desarrollada en el plano. Encaja en el cap. 5 o en el párrafo AP1 del cap. 4.

**Costo:** 1 día.

### 5. Eficiencia de acreción y campo magnético en el horizonte y en la ISCO. Prioridad media; puente al cap. 9.
**Papers:**
- *Charged particles orbiting charged black-bounce black holes* (2024);
- Ghosh, Thalapillil y Ullah, *Astrophysical hints for magnetic black holes* (2021).

**Cálculo:**
- η = 1 − E_ISCO en función de q y de γ (Novikov–Thorne). Es directo desde tu ventana ISCO–OSCO.
- B en el horizonte y en la ISCO en gauss, en función de la masa, con la banda de magnetares. Con la masa de GRO J1655-40 (cap. 9) da un número concreto.

**Costo:** 1 día.

### 6. Órbitas periódicas (z, w, v) de partículas cargadas. Prioridad media.
**Paper:** Ali et al. 2026, que hoy solo está citado en la introducción. Clasifican órbitas zoom-whirl con q_orb = Δφ/2π − 1 y modelan las ondas gravitacionales.

**Para la tesis:** con tus herramientas del cap. 8 (Δφ por período radial) se calcula q_orb(E, J, q) y se arma una galería de órbitas periódicas para distintas cargas. Las formas de onda gravitacionales (cuadrupolo) serían un extra.

**Costo:** 2–3 días, más 2 si se agregan las ondas.

### 7. Penrose eléctrico y regiones de energía negativa. Prioridad media (cap. 10).
**Paper:** Dyson y Pereñiguez, *Magnetic Black Holes: from Thomson Dipoles to the Penrose Process and Cosmic Censorship* (2023).

**Caso estático:** con qQ_e < 0 hay estados de energía negativa cerca del horizonte (la ergosfera generalizada de Denardo–Ruffini). Es un mapa barato de hacer.

**Caso rotante:** regiones de energía negativa que contienen el eje y "burbujas flotantes" desconectadas del agujero negro. Es una figura muy llamativa para el cap. 10, y se calcula con tu métrica de `Idea rotación/`.

**Costo:** 1–2 días, dentro de la semana del cap. 10.

### 8. Ideas del grupo de Villanueva. Prioridad baja-media.
**Papers:**
- la tesis doctoral de Mohsen Fathi (dirigida por Villanueva), que es la de 335 páginas de la carpeta principal;
- Uniyal et al. (desviación geodésica en Schwarzschild con quintaesencia).

**Ideas:**
- precesión geodésica de un giróscopo en órbita circular (cerrada y simple);
- efecto Sagnac;
- congruencia de partículas cargadas en caída radial (Raychaudhuri);
- fuerzas de marea radiales y transversales, −B''/2 y −B'/2r, que cambian de signo con Q y con γ.

**Costo:** medio día a un día cada una.

---

## B. Citas que conviene agregar (sin cálculo nuevo)

**Cap. 8, §8.3–8.5:**
- Zhou, Chen y Jia 2022 y Pang y Jia 2019, ya mencionados en el punto 2;
- Crisnejo, Gallo y Villanueva 2019, deflexión de partículas masivas cargadas en RN con el teorema de Gauss–Bonnet (coautor tu director);
- Carloni et al. 2011, si se incluye la cota del punto 3.

**Cap. 4 (cono de Poincaré y párrafo AP1):**
- Lynden-Bell y Nouri-Zonoz 1998;
- Dyson y Pereñiguez 2023, momento angular del campo (dipolo de Thomson) y 𝒥 = L + L_campo;
- Nakao 2025/26, partícula cargada confinada a un cono delgado alrededor de un agujero negro con campo monopolar.

**Cap. 6 y Ap. B (Lauricella):**
- Kraniotis 2005, *Frame-dragging and bending of light in Kerr and Kerr-(anti) de Sitter*, que ya usa F_D en órbitas de Kerr-dS: es un precedente directo;
- Kraniotis y Whitehouse 2003, Mercurio con Λ, formas modulares de género 2;
- el paquete PrecisionLauricella (Bezuglov et al. 2025), que evalúa F_D en Mathematica con alta precisión y sirve para validar los notebooks;
- la alternativa hiperelíptica (σ de Klein): Hackmann y Lämmerzahl 2008, Enolski et al., Hackmann et al. (review) y, sobre todo, *Analytic solutions … RN-(A)dS surrounded by … matter fields*, que trata casi tu misma métrica con Kiselev.

**Cap. 10 (rotación):**
- *Dyonic rotating cosmological black hole surrounded by quintessence* (arXiv:2609.04111): la misma familia de métricas que `Idea rotación/`, hay que citarla y comparar horizontes y ergoesfera;
- Hackmann y Xu 2013: Kerr–Newman con carga magnética, que solo afecta el movimiento en θ, con clasificación completa;
- Li et al. 2026 (parte rotante).

**Introducción y motivación:**
- Maldacena 2020, *Comments on magnetic black holes*;
- Ghosh et al. 2021.

**Ap. C:**
- Schwinger 1966, *Magnetic Charge and Quantum Field Theory* (cuantización eg = n entera). Complementa a Schwinger1969 y Zwanziger1968.

**Cap. 8, precesión:**
- *The precession of the orbit of a charged body interacting with a massive charged body*, con una precesión débil de cuatro términos (GR, Q², mixto, Coulomb relativista), para contrastar tu límite débil.

**Conclusiones y trabajo futuro:**
- de Oliveira y Schmidt 2025, superradiancia y nubes escalares en RN con quintaesencia;
- *Perturbative approach to an orbital evolution…* (autofuerza), que se conecta con `Idea radiación/`;
- *Null trajectories in conformal Weyl gravity*, cuyo término lineal +γr es el análogo con signo opuesto.

**No propuesto:** Visser 2019 (*The Kiselev black hole is neither perfect fluid, nor is it quintessence*). Está en la carpeta, pero ya decidiste no poner esa nota.

**Sin uso directo:** Maldacena (salvo como motivación) y Grumiller 2010 (solo junto con Carloni et al.).
