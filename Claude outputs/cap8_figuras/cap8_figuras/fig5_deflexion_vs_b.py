#!/usr/bin/env python3
"""
Figura 5 -- Ángulo de deflexión delta_phi(b) para una partícula ultrarelativista
cargada (m->0, q fijo) en función del parámetro de impacto b, para varios valores
de q, con M=1, Q=0.3, gamma=0.001, E=1 (rama de dispersión b>b_C). Se marca el
parámetro de impacto crítico b_C de cada curva y la referencia clásica 4M/b
(límite q=0, Q=0, gamma=0 de Schwarzschild puro).

Fórmula boxed (8.def) verificada en verify10b_deflection_fixed_integration.py
(cuadratura regularizada, diff~1e-6) y en fig8_common/physics.py.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fig8_common"))
import numpy as np
import matplotlib.pyplot as plt
from style import setup_style, no_grid, save_fig
from physics import deflection_angle, find_bC

setup_style()

M, Q, gamma, E = 1.0, 0.3, 0.001, 1.0
qs = [-0.2, -0.1, 0.0, 0.1, 0.2]
colors = plt.cm.plasma(np.linspace(0.15, 0.85, len(qs)))

fig, ax = plt.subplots(figsize=(7.4, 5.2))

for q, c in zip(qs, colors):
    bC = find_bC(E, None, q, Q, gamma, M, b_lo=3.0, b_hi=10.0)
    bs = np.linspace(bC * 1.01, bC * 4.5, 400)
    dphis = []
    for b in bs:
        try:
            dphi, _ = deflection_angle(b, E, b * E, q, Q, gamma, M)
        except ValueError:
            dphi = np.nan
        dphis.append(dphi)
    ax.plot(bs, dphis, color=c, label=fr"$q={q:+.1f}$ ($b_C={bC:.3f}$)")
    ax.axvline(bC, color=c, ls=":", lw=0.8, alpha=0.6)

b_ref = np.linspace(6.0, 5.196 * 4.5, 300)
ax.plot(b_ref, 4 * M / b_ref, "k--", lw=1.3, label=r"$4M/b$ (clásico, Schwarzschild)")

ax.set_xlabel(r"$b/M$")
ax.set_ylabel(r"$\delta\varphi$")
ax.set_title("Deflexión de una partícula ultrarelativista cargada\n"
             r"($M=1,\ Q=0.3,\ \gamma=0.001,\ E=1$)")
ax.set_ylim(-0.2, 3.0)
ax.legend(loc="upper right", frameon=False, fontsize=9)
no_grid(ax)
fig.tight_layout()

base = "/mnt/user-data/outputs/cap8_figuras/fig5_deflexion_vs_b"
pdf_path, png_path = save_fig(fig, base)
print("guardado:", pdf_path)
