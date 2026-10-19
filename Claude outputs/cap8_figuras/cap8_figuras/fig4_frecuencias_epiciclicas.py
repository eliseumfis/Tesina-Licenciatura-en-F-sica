#!/usr/bin/env python3
"""
Figura 4 -- Frecuencias epicíclicas Omega_phi(r0), Omega_r(r0) (respecto al tiempo
coordenado t) para varios valores de la carga q de la partícula de prueba, en la
ventana de estabilidad. Solo tiene sentido graficar Omega_r donde R''(r0)<0 (órbita
estable); fuera de esa ventana Omega_r no está definida (radicando negativo).

Para cada q se recalculan las tres raíces circulares (dependen de q vía R(r0)=0,
R'(r0)=0) y se grafica la rama estable, análoga a las frecuencias usadas en la
fenomenología de discos de acreción / QPOs.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fig8_common"))
import numpy as np
import matplotlib.pyplot as plt
from style import setup_style, no_grid, save_fig
from physics import V_plus, find_circular_orbits, Rpp, Omega_phi, Omega_r

setup_style()

M, Q, gamma, J = 1.0, 0.3, 0.001, 3.6
qs = [-0.2, -0.1, 0.0, 0.1, 0.2]
colors = plt.cm.viridis(np.linspace(0.15, 0.85, len(qs)))

fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

for q, c in zip(qs, colors):
    # sweep de J para trazar la rama estable de r0(J) y sus frecuencias
    Js = np.linspace(2.4, 6.0, 140)
    r0_stable, Om_phi, Om_r = [], [], []
    for Jv in Js:
        r0s = find_circular_orbits(Jv, q, Q, M, gamma, r_min=1.0, r_max=100.0, n=60000)
        if len(r0s) < 3:
            continue
        r0s = np.sort(r0s)
        rpps = np.array([Rpp(r0, V_plus(r0, Jv, q, Q, M, gamma), Jv, q, Q, M, gamma) for r0 in r0s])
        stable = r0s[rpps < 0]
        if len(stable) == 0:
            continue
        r0 = stable[0]
        E0 = V_plus(r0, Jv, q, Q, M, gamma)
        r0_stable.append(r0)
        Om_phi.append(Omega_phi(r0, E0, Jv, q, Q, M, gamma))
        Om_r.append(Omega_r(r0, E0, Jv, q, Q, M, gamma))

    r0_stable = np.array(r0_stable)
    order = np.argsort(r0_stable)
    axes[0].plot(r0_stable[order], np.array(Om_phi)[order], color=c, label=fr"$q={q:+.1f}$")
    axes[1].plot(r0_stable[order], np.array(Om_r)[order], color=c, label=fr"$q={q:+.1f}$")

axes[0].set_ylabel(r"$\Omega_\varphi$")
axes[1].set_ylabel(r"$\Omega_r$")
for ax in axes:
    ax.set_xlabel(r"$r_0/M$ (rama estable)")
    no_grid(ax)
axes[0].legend(loc="upper right", frameon=False, ncol=2, fontsize=9)
fig.suptitle(r"Frecuencias epicíclicas $\Omega_\varphi,\ \Omega_r$ en la rama estable, "
             r"para distintos $q$" + "\n" + r"($M=1,\ Q=0.3,\ \gamma=0.001$)")
fig.tight_layout(rect=[0, 0, 1, 0.90])

base = "/mnt/user-data/outputs/cap8_figuras/fig4_frecuencias_epiciclicas"
pdf_path, png_path = save_fig(fig, base)
print("guardado:", pdf_path)
