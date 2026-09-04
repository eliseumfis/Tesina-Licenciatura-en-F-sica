#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura (a) del documento procedimiento_orbitas_generales_3: el potencial
efectivo generalizado V_eff(r,K) = qQe/r + sqrt[B(r)(m^2+K^2/r^2)]
(analogia directa de V_+(r) de la ec. 3.21, generalizado a K arbitrario),
con su barrera r_U(K), E_U(K) (analogo directo del maximo r_U de la orbita
circular fotonica inestable, seccion 7.2, ec. 7.40 -- notacion unificada,
ver nota en el documento LaTeX sobre el cambio r_b -> r_U) marcada, y las
cuatro energias que ejemplifican los regimenes (a)-(d) de la clasificacion
por E vs E_U.

Verificado en verificacion.py: r_U(4)=3.0012486, E_U(4)=0.9207082,
coincide con la Figura 3.1 de la tesina.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import sys
sys.path.insert(0, ".")
from orbitas_generales_common import (M, Q, gam, Qe, Qm, m, q, K, J,
                                       r_minus, r_plus, r_pp, Veff, R_U, E_U,
                                       setup_fonts)

setup_fonts()
mpl.rcParams.update({"font.size": 12.2, "figure.dpi": 150, "font.family": "EB Garamond"})

r_grid = np.linspace(r_plus*1.0005, r_pp*0.9995, 3000)
V_grid = Veff(r_grid, K)

E_regimes = {
    "(a) rebote/ligada": (0.80, "#1f77b4"),
    "(b) dispersión": (0.80, "#1f77b4"),  # misma E, dos ramas distintas de P5
    "(c) marginal": (E_U, "#d62728"),
    "(d) captura": (0.96, "#2ca02c"),
}

fig, ax = plt.subplots(figsize=(9.6, 6.4))
ax.plot(r_grid, V_grid, color="#333333", lw=2.0, zorder=5, label=r"$V_{\rm eff}(r,K)$")
ax.axhline(E_U, color="#d62728", lw=1.0, ls="--", zorder=1)
ax.axvline(R_U, color="0.75", lw=0.8, ls=":", zorder=1)
ax.plot([R_U], [E_U], "o", color="#d62728", ms=7, zorder=6)
ax.annotate(rf"$r_U={R_U:.4f}$" "\n" rf"$E_U={E_U:.4f}$",
            xy=(R_U, E_U), xytext=(18, -6), textcoords="offset points", fontsize=10.5)

for E_, col, dy in [(0.80, "#1f77b4", -0.02), (0.96, "#2ca02c", 0.015)]:
    ax.axhline(E_, color=col, lw=1.1, ls="-", alpha=0.85)
    ax.text(r_pp*0.985, E_+dy, rf"$E={E_:.2f}$", color=col, fontsize=10.5, ha="right")

ax.axvline(r_plus, color="0.55", lw=0.9, ls=":", zorder=1)
ax.text(r_plus, ax.get_ylim()[1] if False else 1.00, r"$r_+$", color="0.4", fontsize=10.5, ha="center")

ax.set_xlabel(r"$r$")
ax.set_ylabel(r"$V_{\rm eff}(r,K)$")
ax.set_xlim(r_plus*0.98, r_pp*1.0)
ax.set_title(
    r"Potencial efectivo generalizado $V_{\rm eff}(r,K)=qQ_e/r+\sqrt{B(r)(m^2+K^2/r^2)}$"
    "\n" r"y su barrera $r_U(K),E_U(K)$ — generalización de la Sección 7.2 ($K=4$)",
    fontsize=13.2)

note = (r"$E<E_U$: dos raíces reales de $\mathcal{P}_5$ a cada lado de $r_U$" "\n"
        r"  → régimen (a) rebote/ligada (rama interior) y (b) dispersión (rama exterior)." "\n"
        r"$E=E_U$: raíces colisionan en $r_U$ (raíz doble) → (c) órbita marginal." "\n"
        r"$E>E_U$: $\mathcal{P}_5(r)>0$ en toda la Zona III → (d) captura.")
fig.text(0.985, 0.02, note, fontsize=9.4, color="0.2", ha="right", va="bottom",
          bbox=dict(boxstyle="round,pad=0.45", fc="white", ec="0.75", lw=0.8, alpha=0.94))

fig.suptitle(
    rf"$M={M},\ Q={Q}\ (Q_e={Qe},Q_m={Qm}),\ \gamma={gam},\ m={m},\ q={q},\ K={K:.0f}$   "
    rf"($r_+={r_plus:.4f}$, $r_{{++}}={r_pp:.4f}$)", fontsize=10.8, y=0.965)
fig.tight_layout(rect=[0, 0, 1, 0.95])

out_png = "/home/claude/tesina/plots/orbitas_generales_potencial.png"
out_pdf = "/home/claude/tesina/plots/orbitas_generales_potencial.pdf"
import os
os.makedirs("/home/claude/tesina/plots", exist_ok=True)
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
