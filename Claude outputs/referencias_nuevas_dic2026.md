# Referencias nuevas para la versión final de la tesina (dic-2026)

Basado en `Tesina_Mauro_Jelvez_Oficial.pdf` (132 pp., bibliografía de 45 entradas, pp. 121-123).
Ninguna de las referencias de abajo está citada en esa versión. Los metadatos (revista, volumen, página, arXiv)
se revisaron en arXiv/alphaXiv o en listas de referencias de papers publicados; donde solo hay arXiv se indica.
Las entradas BibTeX están en `referencias_nuevas_dic2026.bib`.

Prioridad: **[A]** = muy recomendable (trata casi exactamente tu problema o tu método), **[B]** = refuerza una
sección concreta, **[C]** = contexto opcional.

---

## 0. Errata en la bibliografía actual (revisar antes de agregar nada)

- **`Cardenas2021`** mezcla dos papers. El título ("Probing the parameters of a Schwarzschild black hole surrounded
  by quintessence and cloud of strings through four standard astrophysical tests") corresponde a
  **Eur. Phys. J. C 81, 866 (2021)**, DOI `10.1140/epjc/s10052-021-09654-z`, arXiv:2109.08187.
  La entrada actual dice `pages = {531}`, DOI `...09302-6` y `eprint = {2102.10367}`; ese arXiv es un paper de
  álgebras de Kac-Moody, no de Villanueva et al. En el PDF aparece como "Eur. Phys. J. C, 81, 531".
- **`Villanueva , Olivares M., Jélvez M., Pincheira C., 2026?`**: falta la inicial de Villanueva y el título/revista.

---

## 1. El problema central: carga eléctrica frente a un agujero negro magnético o diónico (Caps. 1, 3, 4, 5)

| Prio | Referencia | Por qué citarla | Dónde |
|---|---|---|---|
| A | **Nakao, Endo, Ishihara, Matsuo, Sueto, Ueda, Yoshino (2025)**, *Motion of a charged test particle around a static black hole in a monopole magnetic field*, arXiv:2512.03484 | Mismo sistema (RN diónico, $A_\mu=-Q_E/r\,dt-Q_M\cos\theta\,d\phi$, la misma norma que tu ec. C.1). Demuestran que la ecuación radial **no depende de $Q_M$** y que el movimiento queda en un cono con $\tan^2\vartheta=K^2/\mathcal{Q}_M^2$: es tu cono invariante $\theta_c$ (Cap. 4) en el límite $\gamma\to0$. Además estiman que cerca de Sgr A* el cono es muy delgado. | Cap. 4 (§4.3, régimen $|K|\ll|qQ_m|$), Cap. 7 (independencia radial de $Q_m$), Cap. 1 (motivación astrofísica) |
| A | **Li, Kaplan, Del Grosso (2025)**, *Off-equatorial orbits around magnetically charged black holes*, arXiv:2511.18821 | Órbitas circulares fuera del plano ecuatorial alrededor de un RN magnético. Dan $\theta(r)$ en forma cerrada, prueban que $j^2=u_\theta^2+u_\phi^2/\sin^2\theta$ se conserva (tu $K$) y que el ISCO no cambia con la carga: la latitud máxima ocurre justo en el ISCO neutro. | Cap. 8 (§8.1, órbitas casi circulares), Cap. 4 |
| A | **Dyson & Pereñiguez (2023)**, *Magnetic black holes: from Thomson dipoles to the Penrose process and cosmic censorship*, Phys. Rev. D 108, 084064 | Discuten el momento angular del campo (dipolo de Thomson, $\vec J=-eg\,\hat r$), que es el término $qQ_m\hat r$ de tu vector de Poincaré. Usan tiempo de Mino-Carter y publican un paquete de Mathematica con soluciones analíticas. Notan que en el caso magnético $K=0$ ya no implica movimiento ecuatorial, igual que tu §4.1.1. | Cap. 4 (§4.1.1 y §4.2), Ap. C |
| A | **Lynden-Bell & Nouri-Zonoz (1998)**, *Classical monopoles: Newton, NUT space, gravomagnetic lensing and atomic spectra*, Rev. Mod. Phys. 70, 427 | Es la revisión clásica del problema de Birkeland-Poincaré, la órbita en el cono y su versión relativista (espacio NUT). Complementa a McDonald (2015) y Poincaré (1896). | Cap. 4 (introducción), Cap. 5 (§5.3, interpretación geométrica) |
| B | **Kagramanova, Kunz, Hackmann, Lämmerzahl (2010)**, *Analytic treatment of complete and incomplete geodesics in Taub-NUT space-times*, Phys. Rev. D 81, 124044 | Análogo gravitacional exacto de tu cono: en Taub-NUT las geodésicas viven en un cono que, al desplegarse, da la órbita plana. Resuelven todo con Weierstrass. | Cap. 4, Cap. 5 |
| B | **Hackmann & Xu (2013)**, *Charged particle motion in Kerr-Newman space-times*, Phys. Rev. D 87, 124030 | Partícula cargada en KN resuelta analíticamente en **tiempo de Mino**, con órbitas que cruzan horizontes. Es el precedente más directo de tu uso de $\lambda$. | Cap. 3 (§3.1), Cap. 6 |
| B | **Mino (2003)**, *Perturbative approach to an orbital evolution around a supermassive black hole*, Phys. Rev. D 67, 084027 | Origen del "tiempo de Mino" que usas en los Caps. 5-7 y que hoy no tiene cita. | Primera aparición de $\lambda$ (Cap. 3 o 5) |
| C | **Liu, Christiansen, Guo, Cai, Kim (2020)**, *Gravitational and electromagnetic radiation from binary black holes with electric and magnetic charges: circular orbits on a cone*, Phys. Rev. D 102, 103520 (+ órbitas elípticas: EPJC 81, 1048 (2021)) | Binarias diónicas: el movimiento relativo queda en un cono, el mismo mecanismo que en tu problema pero a escala de binarias y ondas gravitacionales. | Cap. 4 o conclusiones (trabajo futuro) |
| C | **Russo (2020)**, *Displaced orbits and electric-magnetic black hole binaries*, Class. Quantum Grav. 37, 175004 | Órbitas desplazadas del plano por la interacción carga-monopolo. | Cap. 4 |

## 2. Métodos analíticos: Weierstrass, hiperelípticas y Lauricella (Caps. 5-7, Ap. B)

| Prio | Referencia | Por qué citarla | Dónde |
|---|---|---|---|
| A | **Chatterjee, Flathmann, Nandan, Rudra (2019)**, *Analytic solutions of the geodesic equation for Reissner-Nordström-(anti-)de Sitter black holes surrounded by different kinds of regular and exotic matter fields*, Phys. Rev. D 100, 024044 (arXiv:1903.11878) | Resuelven las geodésicas **neutras** de RN + Kiselev, **incluido $w_q=-2/3$**, con la función σ de Klein (género 2) y ℘ de Weierstrass para fotones. Es exactamente tu límite $q\to0$ (Ap. A.1) resuelto por otro camino. En sus conclusiones proponen como trabajo futuro el caso de partículas con carga eléctrica y magnética, que es lo que hace tu tesina. | Cap. 1 (§1.5, aporte original), Cap. 7, Ap. A.1, Ap. B (comparar σ de Klein con $F_D$) |
| A | **Hackmann & Lämmerzahl (2008)**, *Complete analytic solution of the geodesic equation in Schwarzschild-(anti-)de Sitter space-times*, Phys. Rev. Lett. 100, 171101; y *Geodesic equation in Schwarzschild-(anti-)de Sitter space-times: analytical solutions and applications*, Phys. Rev. D 78, 024035 | Primera solución de una ecuación geodésica hiperelíptica de género 2 ($y^2=P_5$). Tu $P_5(r)$ cae en la misma clase. | Ap. B.5 (género), Cap. 7 |
| A | **Enolski, Hackmann, Kagramanova, Kunz, Lämmerzahl (2011)**, *Inversion of hyperelliptic integrals of arbitrary genus with application to particle motion in general relativity*, J. Geom. Phys. 61, 899 | Teoría general de la inversión para cualquier género $g$. Respalda tu afirmación $g=\lfloor(N-1)/2\rfloor$ (Ap. B.5). | Ap. B.5 |
| A | **Grunau & Kunz (2022)**, *Hyperelliptic functions and motion in general relativity*, Mathematics 10, 1958 (arXiv:2204.06267) | Revisión actual del método. Incluye un agujero negro diónico rotante ($U(1)^2$) de género 2. Buena cita única para "estado del arte". | Cap. 7 (§7.3), Ap. B |
| A | **Kraniotis (2007)**, *Periapsis and gravitomagnetic precessions of stellar orbits in Kerr and Kerr-de Sitter black hole spacetimes*, Class. Quantum Grav. 24, 1775 | Expresa la **precesión del periastro con la función de Lauricella $F_D$**, igual que tu Cap. 8 + Ap. B. Es el precedente directo de usar $F_D$ para observables. | Cap. 8 (§8.2), Ap. B.1 |
| B | **Kraniotis & Whitehouse (2003)**, *Compact calculation of the perihelion precession of Mercury in general relativity, the cosmological constant and Jacobi's inversion problem*, Class. Quantum Grav. 20, 4817 | Precesión con $\Lambda$ vía un problema de inversión de Jacobi de género 2. | Cap. 8 (§8.2) |
| B | **Kraniotis (2005)**, *Frame-dragging and bending of light in Kerr and Kerr-(anti) de Sitter spacetimes*, Class. Quantum Grav. 22, 4391 | Deflexión exacta escrita con $F_D$. | Cap. 8 (§8.3), Ap. A.5 |
| B | **Bezuglov, Kniehl, Onishchenko, Veretin (2025)**, *PrecisionLauricella: package for numerical computation of Lauricella functions depending on a parameter*, arXiv:2502.07935 (algoritmo en arXiv:2502.03276) | Paquete de **Mathematica** para evaluar $F_D$ con alta precisión. Sirve para justificar o validar la evaluación de $F_D^{(4)}$ y $F_D^{(5)}$ en tus notebooks. | Ap. B (nota sobre evaluación numérica) |
| C | **Hagihara (1931)**, *Theory of the relativistic trajectories in a gravitational field of Schwarzschild*, Jpn. J. Astron. Geophys. 8, 67 | Cita clásica de la solución con ℘ de Weierstrass (tu §7.2.1). | Cap. 7 (§7.2.1) |

## 3. La quintaesencia de Kiselev y el término lineal $\gamma r$ (Cap. 2)

| Prio | Referencia | Por qué citarla | Dónde |
|---|---|---|---|
| A | **Visser (2020)**, *The Kiselev black hole is neither perfect fluid, nor is it quintessence*, Class. Quantum Grav. 37, 045001 | Crítica estándar: el tensor de Kiselev es anisótropo y no es un fluido perfecto ni una quintaesencia cosmológica. Tu resumen ya habla de un "término fenomenológico", así que conviene citarlo en §2.2.3 para dejar clara la interpretación. Un jurado lo puede preguntar. | Cap. 2 (§2.2.3), Cap. 1 (§1.4) |
| A | **Mannheim & Kazanas (1989)**, *Exact vacuum solution to conformal Weyl gravity and galactic rotation curves*, Astrophys. J. 342, 635 | Para $w_q=-2/3$, tu $B(r)$ tiene un término $-\gamma r$ idéntico al de Mannheim-Kazanas. Esto da una segunda lectura física de $\gamma$ y conecta con trabajos de Villanueva y Olivares. | Cap. 2 (§2.2.5) |
| B | **Grumiller (2010)**, *Model for gravity at large distances*, Phys. Rev. Lett. 105, 211303; **Carloni, Grumiller, Preis (2011)**, *Solar system constraints on Rindler acceleration*, Phys. Rev. D 83, 124024 | El término lineal como "aceleración de Rindler", con cotas observacionales. Ayuda a justificar el valor pequeño $\gamma=0.001$ del Cap. 8. | Cap. 2 (§2.3), Cap. 8 (elección de parámetros) |
| B | **Fernando (2012)**, *Schwarzschild black hole surrounded by quintessence: null geodesics*, Gen. Rel. Grav. 44, 1857; **Uniyal, Devi, Nandan, Purohit (2015)**, *Geodesic motion in Schwarzschild spacetime surrounded by quintessence*, Gen. Rel. Grav. 47, 16 | Geodésicas nulas y temporales en Schwarzschild-Kiselev. Son referencias base para tu límite $Q\to0$. | Ap. A.3 |
| C | **Villanueva & Olivares (2013)**, *On the null trajectories in conformal Weyl gravity*, arXiv:1305.3922; **Fathi, Olivares, Villanueva et al. (2020)**, *Motion of massive particles around a charged Weyl black hole and the geodetic precession of orbiting gyroscopes*, arXiv:2009.03399 | Trabajos de tu grupo con el término lineal, resueltos con funciones elípticas. Verifica la revista antes de citarlos (solo confirmé el arXiv). | Cap. 2, Ap. A.5 |
| C | **Ali, ... (2025)**, *Particle dynamics around an electrically charged Kiselev black hole embedded in quintessence*, arXiv:2508.04577 | Variante reciente con un fluido de Kiselev cargado. Sirve de contraste con tu modelo (carga solo en Maxwell). Autores sin verificar. | Cap. 1 (§1.4) |

## 4. Observables (Cap. 8)

| Prio | Referencia | Por qué citarla | Dónde |
|---|---|---|---|
| A | **Crisnejo, Gallo, Villanueva (2019)**, *Gravitational lensing in dispersive media and deflection angle of charged massive particles in terms of curvature scalars and energy-momentum tensor*, Phys. Rev. D 100, 044006 | Calcula la **deflexión de partículas masivas cargadas en RN** (Gauss-Bonnet + métrica de Jacobi) y es de tu profesor guía. Es la comparación natural para tu §8.3 en el límite $\gamma\to0$, $Q_m\to0$. | Cap. 8 (§8.3) |
| A | **Zhou, Chen, Jia (2022)**, *Effect of electric interaction on the deflection and gravitational lensing in the strong field limit*, arXiv:2203.05415 | Deflexión de señales cargadas en RN en el límite de campo fuerte: la repulsión eléctrica reduce el parámetro de impacto crítico. Complementa tu §8.3. | Cap. 8 (§8.3) |
| B | **Xu, Jiang, Jia (2021)**, JCAP 08, 022 (arXiv:2105.12413) | Deflexión de partículas cargadas en campo débil, para espacio-tiempos estáticos y esféricos en general. | Cap. 8 (§8.3) |
| B | **Pang & Jia (2019)**, *Gravitational lensing of massive particles in Reissner-Nordström black hole spacetime*, Class. Quantum Grav. 36, 065012 | Caso neutro masivo en RN, que es tu límite $q\to0$ de la deflexión. | Cap. 8, Ap. A.1 |
| B | **Gibbons (2016)**, *The Jacobi-metric for timelike geodesics in static spacetimes*, Class. Quantum Grav. 33, 025004 | Base de la métrica de Jacobi, que también usa Das et al. (2017), ya citado. | Cap. 8 (§8.3) |
| B | **Avalos-Vargas & Ares de Parga (2012)**, *The precession of the orbit of a charged body interacting with a massive charged body in General Relativity*, Eur. Phys. J. Plus 127, 155 | Precesión del periastro de una **carga** alrededor de RN. Es el caso $\gamma=0$, $Q_m=0$ de tu §8.2.1. | Cap. 8 (§8.2.1) |

## 5. Monopolo de Dirac y cuantización (Ap. C)

| Prio | Referencia | Por qué citarla | Dónde |
|---|---|---|---|
| A | **Schwinger (1966)**, *Magnetic charge and quantum field theory*, Phys. Rev. 144, 1087 | El Ap. C atribuye a Schwinger el factor 2 de la "cuerda simétrica", pero solo cita Schwinger (1969, *Science*). La formulación con cuerda simétrica está en el paper de 1966. | Ap. C.2 (párrafo del factor 2) |
| A | **McIntosh & Cisneros (1970)**, *Degeneracy in the presence of a magnetic monopole*, J. Math. Phys. 11, 896 | Junto con Zwanziger (1968), ya citado, define el problema **MICZ-Kepler**: carga en el campo de un dión, integrable y con vector de Runge-Lenz. Es el análogo newtoniano exacto de tu sistema. | Cap. 4, Ap. C.2.1 |
| B | **Hawking & Ross (1995)**, *Duality between electric and magnetic black holes*, Phys. Rev. D 52, 5865; **Deser & Teitelboim (1976)**, *Duality transformations of Abelian and non-Abelian gauge fields*, Phys. Rev. D 13, 1592 | Respaldan tu afirmación del Ap. C de que la geometría solo ve $Q_e^2+Q_m^2$ por la invariancia de dualidad de $T_{\mu\nu}$. | Ap. C (párrafo inicial), Cap. 2 (§2.2.2) |
| B | **Goldhaber (1965)**, *Role of spin in the monopole problem*, Phys. Rev. 140, B1407; **Thomson (1904)**, *Elements of the Mathematical Theory of Electricity and Magnetism* | Momento angular del campo carga-monopolo y su cuantización: el origen físico de $qQ_m\hat r$ en $\vec J$. | Cap. 4 (§4.2) |
| C | **Rohrlich (1966)**, Phys. Rev. 150, 1104; **Preskill (1984)**, Ann. Rev. Nucl. Part. Sci. 34, 461; **Milton (2006)**, Rep. Prog. Phys. 69, 1637; **Shnir (2005)**, *Magnetic Monopoles*, Springer | Revisiones y libro de referencia sobre monopolos (teoría clásica y búsquedas experimentales). | Cap. 1 (§1.3), Ap. C |

## 6. Motivación astrofísica (Cap. 1)

| Prio | Referencia | Por qué citarla | Dónde |
|---|---|---|---|
| A | **Maldacena (2021)**, *Comments on magnetic black holes*, JHEP 04, 079 | Hoy es la cita de referencia para agujeros negros magnéticos. Argumenta que los extremales magnéticos son más estables que los eléctricos (no se descargan por pares de Schwinger), lo que motiva estudiar $Q_m\neq0$. | Cap. 1 (§1.3) |
| B | **Ghosh, Thalapillil, Ullah (2021)**, *Astrophysical hints for magnetic black holes*, Phys. Rev. D 103, 023006 | Cotas astrofísicas sobre la carga magnética, órbitas estables y horizontes, también con fondo de de Sitter. | Cap. 1 (§1.3) |
| B | **Zajaček, Tursunov, Eckart, Britzen (2018)**, MNRAS 480, 4408 | Estimación de la carga eléctrica de Sgr A*. Motiva $Q_e\neq0$ pequeño pero dinámicamente relevante para partículas cargadas ($q/m$ enorme). | Cap. 1 (§1.1) |
| C | **Bai, Berger, Korwar, Orlofsky (2020)**, *Phenomenology of magnetic black holes with electroweak-symmetric coronas*, arXiv:2007.03703 | Fenomenología de agujeros negros magnéticos. | Cap. 1 |

---

## Sugerencia de uso mínimo (si solo agregas ~10)

1. Chatterjee et al. 2019, para el aporte original y el Ap. A.1
2. Nakao et al. 2025, para el cono y la independencia radial de $Q_m$
3. Li, Kaplan & Del Grosso 2025, para las órbitas casi circulares del Cap. 8
4. Dyson & Pereñiguez 2023, para el vector de Poincaré y el dipolo de Thomson
5. Visser 2020, para la interpretación de Kiselev
6. Mannheim & Kazanas 1989, para el término $\gamma r$
7. Hackmann & Lämmerzahl 2008 (PRL), para el género 2
8. Kraniotis 2007, para $F_D$ en la precesión
9. Crisnejo, Gallo & Villanueva 2019, para la deflexión de partículas cargadas
10. Schwinger 1966, para el factor 2 del Ap. C

## Papers de tu carpeta `Referencias/` que tampoco están citados en la versión oficial

Comparé la primera página de cada PDF con la bibliografía del PDF oficial. Los demás PDFs de la carpeta sí están citados.
- **Tang & Zhang (2023)**, *The Reissner-Nordström black hole surrounded by quintessence may not be destroyed*,
  Chin. Phys. B 32, 120402. Trata la censura cósmica en RN + quintaesencia y sirve para el §2.3.1 (horizontes y
  condición de agujero negro frente a singularidad desnuda).
- **dos Santos**, *Magnetic monopoles and dyons revisited: a useful contribution to the study of classical mechanics*
  (artículo pedagógico). Trata el problema de Birkeland-Poincaré y el dión en mecánica clásica, así que encaja en el Cap. 4 junto a McDonald (2015).
  Busca la revista y el año en el PDF antes de citarlo.
- **Fathi, M.**, tesis doctoral (U. de Valparaíso, guía J.R. Villanueva), *Particle and light propagation around stellar
  black holes in alternative theories of gravity…*. Se puede citar como `@phdthesis` en el Cap. 1.
- `Cardenas2021` está citado, pero con la errata de la sección 0.
