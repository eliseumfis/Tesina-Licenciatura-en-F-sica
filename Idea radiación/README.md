# Idea: reacción de radiación

¿Qué le pasa a la órbita de una partícula cargada en el agujero negro de la tesina (RN/diónico +
quintaesencia, `B = 1 − 2M/r + Q²/r² − γr`, `A_t = −Q/r`, `Q_m = 0`) si se considera que radia por
estar acelerada? Incluye la revisión teórica (ALD, Landau–Lifshitz, cola de DeWitt–Brehme/Hobbs,
Smith–Will), la fuerza LL en forma cerrada para órbitas circulares, el tiempo de inspiral y los
órdenes de magnitud para los QPOs.

| Carpeta | Contenido |
|---|---|
| `python/` | `ll_simbolico.py` (f_LL y f_Ric con sympy desde cero), `radiacion_modelo.py` (fórmulas cerradas R.17–R.35), `inspiral.py` (integrador de la órbita completa), `verificacion_radiacion.py` (**correr primero**: 26 chequeos), `ordenes_magnitud.py`, `figuras_radiacion.py` |
| `wolfram/` | `Radiacion_Completo.nb` (cuaderno comentado) y su generador `gen_radiacion.py` (usa `../../wolfram/nbgen.py`) |
| `figuras/` | `fig_rad_inspiral`, `fig_rad_flujos`, `fig_rad_tiempos` (PDF + PNG, EB Garamond, sin grillas) |
| `latex/` | `radiacion.tex`, sin compilar. **Parte I (teoría):** revisión, derivación completa (ecs. R.0–R.35), verificación, jerarquía de términos con los parámetros de la tesina y pendientes. **Parte II (breve):** estimación astrofísica y QPOs |
| `resultados/` | `ordenes_magnitud.json` |

Orden, desde `python/`:

```bash
python verificacion_radiacion.py && python ordenes_magnitud.py && python figuras_radiacion.py && python ../wolfram/gen_radiacion.py
```

## Resultados principales

- En una órbita circular, la fuerza LL tiene **f^r = 0**: es puramente disipativa, cumple
  dE = Ω dJ y la órbita decae siguiendo la secuencia circular hasta la ISCO.
  dE/dτ = (2/3) ε k B J²/r⁵ (1 − k u^t/r), con ε = q²(m/M) y k = qQ.
- En espacio plano, la fórmula se reduce **exactamente** a Liénard.
- En campo débil, Ė_LL/Ė_total → k/(k − M). El resto lo aporta la **cola**:
  - con k = −1.46 (QPOs), 59 % local y 41 % cola;
  - con 0 < k < M, el término local entrega energía a la partícula;
  - con los parámetros de la tesina (|qQ| ≲ M), domina la cola.
- El término de Ricci (∝ 2Q²/r⁴ + γ/r) entrega energía. Astrofísicamente es nulo.
- Con k = −1.46 en GRO J1655-40, el tiempo hasta la ISCO es ~10¹⁰ años para un protón
  (ε = 1.9·10⁻²²) y ~6·10⁶ años para un electrón (ε = 3.5·10⁻¹⁹). La frecuencia cambia en
  10⁻¹⁸ por vuelta: **no afecta a los QPOs**.
