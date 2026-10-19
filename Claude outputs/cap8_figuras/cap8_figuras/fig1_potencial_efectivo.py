#!/usr/bin/env python3
"""
Figura 1 -- Potencial efectivo V_+(r) = qQ/r + sqrt(B(r)(m^2+J^2/r^2)) del Capítulo 8,
mostrando las tres órbitas circulares r0 in {4.45, 9.15, 36.92} (M=1, Q=0.3, gamma=0.001,
J=3.6, q=0) y la ventana de estabilidad acotada por dos radios inestables -- a diferencia
de Schwarzschild puro, donde toda orbita circular con r0>6M es estable.

Fórmulas verificadas en verify6_cap8_precession.py y reproducidas exactamente en
fig8_common/physics.py (ver cabecera de ese archivo).
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fig8_common"))
import numpy as np
import matplotlib.pyplot as plt
from style import setup_style, no_grid, save_fig
from physics import V_plus, find_circular_orbits, Rpp, horizons

setup_style()

M, Q, gamma, J = 1.0, 0.3, 0.001, 3.6
q0 = 0.0

r0s = find_circular_orbits(J, q0, Q, M, gamma, r_min=1.0, r_max=100.0, n=200000)
r0s = np.sort(r0s)
E0s = [V_plus(r0, J, q0, Q, M, gamma) for r0 in r0s]
rpps = [Rpp(r0, E0, J, q0, Q, M, gamma) for r0, E0 in zip(r0s, E0s)]
stable_idx = int(np.argmin(rpps))  # el único con Rpp<0

fig, ax = plt.subplots(figsize=(7.2, 5.0))

r_plot = np.linspace(2.5, 55, 3000)
Vp = V_plus(r_plot, J, q0, Q, M, gamma)
ax.plot(r_plot, Vp, color="#1a3f6b", label=r"$V_+(r)$, $q=0$")

# ventana de estabilidad sombreada entre las dos raíces inestables
ax.axvspan(r0s[0], r0s[2], color="#8fb8de", alpha=0.18,
           label="ventana de estabilidad")

colors = ["#c0392b", "#1e8449", "#c0392b"]
labels = [r"$r_0=%.2f$" % r0s[0] + "\n(inestable)",
          r"$r_0=%.2f$" % r0s[1] + "\n(estable)",
          r"$r_0=%.2f$" % r0s[2] + "\n(inestable)"]
offsets = [(2.2, -0.06), (2.2, -0.09), (0, 0.018)]
vas = ["top", "top", "bottom"]
has = ["left", "left", "center"]
for i, (r0, E0) in enumerate(zip(r0s, E0s)):
    ax.plot([r0], [E0], "o", color=colors[i], ms=7, zorder=5)
    ax.annotate(labels[i], xy=(r0, E0), xytext=(r0 + offsets[i][0], E0 + offsets[i][1]),
                ha=has[i], va=vas[i], fontsize=9.5,
                arrowprops=dict(arrowstyle="-", lw=0.6, color="gray"))

ax.set_xlabel(r"$r/M$")
ax.set_ylabel(r"$V_+(r)$")
ax.set_title("Potencial efectivo y ventana de estabilidad orbital\n"
             r"($M=1,\ Q=0.3,\ \gamma=0.001,\ J=3.6,\ q=0$)", pad=12)
ax.legend(loc="lower right", frameon=False)
no_grid(ax)
ax.set_xlim(2.5, 55)
ax.set_ylim(0.80, 1.00)
fig.tight_layout()
base = "/mnt/user-data/outputs/cap8_figuras/fig1_potencial_efectivo"
pdf_path, png_path = save_fig(fig, base)
print("guardado:", pdf_path)
print("r0s:", r0s, "E0s:", E0s, "Rpp:", rpps)
