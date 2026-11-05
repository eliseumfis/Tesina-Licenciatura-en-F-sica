# Idea: rotación (Kerr–Newman diónico + quintaesencia)

Exploración aparte: qué cambia si el agujero negro de la tesina rota. La métrica se genera con
Newman–Janis en la variante de Azreg-Aïnou (Toshmatov et al. 2017; Benavides-Gallego et al. 2020;
Sun et al. 2022): Σ = r² + a² cos²θ, Δ = r²B(r) + a² = r² − 2Mr + a² + Q² − γr³, con el potencial
diónico de Kerr–Newman (convención de la tesina: A_t(a = 0) = −Q_e/r).

| Carpeta | Contenido |
|---|---|
| `python/` | `verificacion_rotacion_simbolica.py` (SymPy: límites, Maxwell, separabilidad, horizontes, ergorregión; ~1 h), `verificacion_rotacion_numerica.py` (Kerr, KN, Kiselev estático, integración directa de Hamilton; correr primero), `rot_modelo.py`, `rot_analitico.py`, `rot_mcmc.py` (emcee, ~30 min en 12 núcleos), `figuras_rot.py` |
| `wolfram/` | `Rotacion_KNdQ.nb` (respaldo comentado) y su generador `gen_rotacion.py` (usa `../../wolfram/nbgen.py`) |
| `resultados/` | `analitico_rot.json`, `resumen_rot.json`, `cadenas_rot.npz`, `posterior_GRO3_*.csv` (los lee el .nb), logs |
| `figuras/` | PDF + PNG con el estilo de la tesina |
| `latex/` | `idea_rotacion.tex`: borrador autocontenido con todas las derivaciones |

Orden para regenerar todo, desde `python/`:

```bash
python verificacion_rotacion_numerica.py && python rot_analitico.py && python rot_mcmc.py && python figuras_rot.py && python ../wolfram/gen_rotacion.py
```

Resultados principales:
- Horizontes: la cúbica estática con Q² → Q² + a²; ergosuperficie: Q² → Q² + a² cos²θ (en el ecuador no
  depende de a). Hay además una ergorregión cosmológica delgada junto a r_c.
- Spin máximo en forma cerrada: (Q² + a²)_máx = 2Mr_e − r_e² + γr_e³, r_e = (1 − √(1 − 6γM))/(3γ).
  Con los defaults (Q = 0.8, γ = 0.05) a_máx = 0.645486.
- Hamilton–Jacobi separable para cualquier Q_e, Q_m, γ (constante de Carter). Se pierde si el potencial
  no se rota con la métrica o si se complejifica B(r); con qQ_m ≠ 0 no hay órbitas ecuatoriales.
- Frecuencias: Ω_r² = −R''/(2r⁴(u^t)²), Ω_θ² = [L² − a²(E² − 1)]/(r⁴(u^t)²); con a = 0, Ω_θ = Ω_φ.
- QPOs de GRO J1655-40 (ν_C = 17.3 Hz, Motta et al. 2014): ver `latex/idea_rotacion.tex`, sección 6.

Nota: el QPO de baja frecuencia de GRO J1655-40 en Motta et al. (2014) es 17.3 ± 0.1 Hz, no 28.3 Hz.
El MCMC incluye un control (`Kerr_C28`) con 28.3 Hz.
