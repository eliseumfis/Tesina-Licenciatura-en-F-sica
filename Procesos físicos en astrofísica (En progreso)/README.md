# Astrophysical process → tesina

Aplicaciones del curso *Astrophysical Processes* (Rybicki & Lightman, Caps. 2–6) al agujero negro diónico
con quintaesencia de la tesina. Convención `A_t = −Q_e/r`, `A_φ = −Q_m cos θ`, `G = c = 1`, unidades gaussianas.

| PDF | Tema | Resultado principal |
|---|---|---|
| `AP1_momento_angular_campo.pdf` | Cap. 2: momento del campo | `−qQ_m r̂` es el momento angular del campo (Thomson). En el agujero negro, una fracción κ₊ + κ₊₊ la llevan los horizontes. Schwarzschild exacto: κ₊ = (r₀/M − 2) ln(1 − 2M/r₀) + 2 − 2M/r₀ |
| `AP2_invariantes_transformaciones.pdf` | Cap. 4: covariancia | F·F = 2(Q_m² − Q_e²)/r⁴, F·*F = 4Q_eQ_m/r⁴; k = qQ_e y μ = qQ_m son los invariantes de dualidad; E′ en órbita circular; factor g hacia el radio estático r_s |
| `AP3_larmor_covariante.pdf` | Caps. 3–5: Larmor | a² = (q/m)²[Q_e²/r⁴ + Q²K²/r⁶] para **cualquier** órbita; potencia en órbitas circulares y excéntricas; órdenes de magnitud |
| `AP4_ciclo_sincrotron.pdf` | Cap. 6: sincrotrón | Ω_loc = ω_B/\|cos θ_c\|; espectro de Schott → sincrotrón; ν₁(ISCO) = 220 Hz para 10 M☉; no observable (por debajo de la frecuencia de plasma) |

Parámetros: por defecto (`M=1, Q=0.8, Qe=0.48, Qm=0.64, γ=0.05, q=0.5`) y juego Cap. 8
(`Q=0.3, Qe=0.18, Qm=0.24, γ=0.001`). Con los parámetros por defecto no hay órbitas circulares estables.

## Orden de ejecución (desde `python/`)

```bash
python verificacion.py      # 57 chequeos (AP1.x–AP4.x), 0 fallas
python figuras_ap1.py
python figuras_ap234.py
python ../wolfram/gen_ap.py # genera los 4 .nb
```

Después compilar `latex/AP*.tex` con pdflatex (2 pasadas) y copiar los PDF a esta carpeta.

- `python/comun.py`: métrica, horizontes, familia circular, ISCO/OSCO y estilo de las figuras.
- `python/verificacion_ap1_util.py`: función de Green del modo ℓ = 1.
- `resultados/`: `ap1.json`, `ap234.json` y `verificacion.json`, con los números citados en los PDF.
- `wolfram/`: `AP1…AP4*.nb`. Las celdas simbólicas y numéricas se validaron en el kernel de Wolfram en
  la nube, y reproducen los valores de Python.
