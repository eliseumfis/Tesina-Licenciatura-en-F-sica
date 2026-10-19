#!/usr/bin/env python3
"""
Figura 3 -- Trayectoria física (x,y) de una órbita ligeramente excéntrica
alrededor del radio circular estable r0=9.16 (M=1, Q=0.3, gamma=0.001, J=3.6,
q=0), integrada varias revoluciones para que la precesión del periastro sea
visible a simple vista. Se usa una perturbación de energía mayor que en la
Figura 2 (dE=1e-3, en vez de 1e-5) precisamente para que la excentricidad -y por
lo tanto el efecto- sea visualmente apreciable; esto ya no está en el régimen
estrictamente cuadrático de la fórmula epicíclica, así que el corrimiento medido
aquí es solo ilustrativo (compárese con el valor "exacto" de la Figura 2).
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fig8_common"))
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.signal import argrelextrema
from style import setup_style, no_grid, save_fig
from physics import (V_plus, find_circular_orbits, Rpp, delta_phi_precesion,
                      R_radial, integrate_massive_orbit)

setup_style()

M, Q, gamma, q, J = 1.0, 0.3, 0.001, 0.0, 3.6
r0s = np.sort(find_circular_orbits(J, q, Q, M, gamma, r_min=1.0, r_max=100.0, n=200000))
r0 = r0s[1]
E0 = V_plus(r0, J, q, Q, M, gamma)

dE = 1e-3
E = E0 + dE
f = lambda r: R_radial(r, E, J, q, Q, M, gamma)
r_p = brentq(f, r0 * 0.5, r0)
r_a = brentq(f, r0, r0 * 1.5)

sol = integrate_massive_orbit(r_a, E, J, q, Q, M, gamma, (0, 5.4 * 280.6), n_eval=60000)
r, phi = sol.y[0], sol.y[1]
x, y = r * np.cos(phi), r * np.sin(phi)

idx_min = argrelextrema(r, np.less)[0]
dphi_medido = (phi[idx_min][1] - phi[idx_min][0]) - 2 * np.pi if len(idx_min) >= 2 else np.nan
dphi_closed = delta_phi_precesion(r0, J, q, Q, M, gamma)

fig, ax = plt.subplots(figsize=(6.6, 6.6))
sc = ax.scatter(x, y, c=sol.t, cmap="viridis", s=2.5)
ax.plot(0, 0, "k+", ms=12, mew=1.5)
circ = plt.Circle((0, 0), r0, fill=False, ls="--", lw=1.0, color="gray", alpha=0.6)
ax.add_patch(circ)
ax.set_aspect("equal")
ax.set_xlabel(r"$x/M$")
ax.set_ylabel(r"$y/M$")
ax.set_title("Trayectoria de una órbita ligeramente excéntrica: precesión visible\n"
              fr"($r_0={r0:.2f}M$, $\delta E=10^{{-3}}$; línea punteada: círculo de radio $r_0$)")
no_grid(ax)
cb = fig.colorbar(sc, ax=ax, shrink=0.8, pad=0.02)
cb.set_label(r"$\lambda$ (parámetro afín)")

ax.text(0.02, 0.02,
        fr"$\Delta\varphi$ medido (esta excentricidad) $\approx {dphi_medido:.3f}$ rad" + "\n"
        fr"$\Delta\varphi$ epicíclico exacto (ec. 8.7) $= {dphi_closed:.3f}$ rad",
        transform=ax.transAxes, fontsize=8.5, va="bottom", ha="left",
        bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))

fig.tight_layout()
base = "/mnt/user-data/outputs/cap8_figuras/fig3_trayectoria_precesion"
pdf_path, png_path = save_fig(fig, base)
print("guardado:", pdf_path)
print("r0=", r0, "r_p=", r_p, "r_a=", r_a)
print("dphi_medido=", dphi_medido, "dphi_closed=", dphi_closed)
