# Parte observacional: QPOs de microcuásares

Ajuste del modelo de precesión relativista (ν_U = ν_φ, ν_L = ν_φ − ν_r) a los QPOs gemelos 3:2 de
GRO J1655-40, XTE J1550-564 y GRS 1915+105. Usa las frecuencias epicíclicas del Cap. 8 (Q_m = 0,
m = 1, A_t = −Q/r) y la masa dinámica como prior.

| Carpeta | Contenido |
|---|---|
| `python/` | `verificacion_qpos.py` (verificación; correr primero), `qpos_modelo.py`, `qpos_mcmc.py` (emcee, ~10 min en 12 núcleos), `figuras_qpos.py` |
| `wolfram/` | `QPOs_Observacional.nb` (respaldo comentado) y su generador `gen_qpos_observacional.py` (usa `../../wolfram/nbgen.py`) |
| `resultados/` | `resumen_qpos.json`, `cadenas_qpos.npz`, `posterior_Full_*.csv` (los lee el .nb), `log_mcmc.txt` |
| `figuras/` | PDF + PNG con el estilo de la tesina |
| `latex/` | `seccion_qpos.tex`: borrador del capítulo (sin compilar) |

Orden para regenerar todo, desde `python/`:

```bash
python verificacion_qpos.py && python qpos_mcmc.py && python figuras_qpos.py && python ../wolfram/gen_qpos_observacional.py
```

Requiere `emcee` y `corner` (`pip install emcee corner`). La fuente EB Garamond se toma de `../../python/fonts`.
