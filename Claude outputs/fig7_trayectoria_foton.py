#!/usr/bin/env python3
"""
Figura 7 -- Trayectoria (x,y) de una partícula ultrarelativista deflectada por el
agujero negro, para varios parámetros de impacto b, comparando el caso neutro
q=0 (ecuación fotónica estándar de Kiselev/Villanueva) con los casos cargados
q=+0.15 y q=-0.15 (misma magnitud, signo opuesto de la carga de la partícula de
prueba, para mostrar el efecto del signo relativo de q respecto a la carga de
fondo Q=+0.3 sobre la trayectoria y el ángulo de deflexión). Se integra
u''=0.5 dRHS/du (forma de 2do orden, robusta en el punto de retorno u=1/r_D --
ver fig8_common/physics.py) desde r~infinito hasta el punto de retorno y de
vuelta a r~infinito, por simetría.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fig8_common"))
import numpy as np
import matplotlib.pyplot as plt
from style import setup_style, no_grid, save_fig
from physics import integrate_photon_trajectory, deflection_angle

setup_style()

M, Q, gamma, E = 1.0, 0.3, 0.001, 1.0
bs = [6.5, 8.0, 11.0, 16.0]
colors = plt.cm.cool(np.linspace(0.1, 0.85, len(bs)))

fig, axes = plt.subplots(1, 3, figsize=(17.0, 6.2))
titles = [r"$q=-0.15$ (cargada)", r"$q=0$ (neutro, ec. fotónica estándar)",
          r"$q=+0.15$ (cargada)"]

for ax, q_, title in zip(axes, [-0.15, 0.0, 0.15], titles):
    # horizonte para referencia visual
    theta_h = np.linspace(0, 2 * np.pi, 200)

    for b, c in zip(bs, colors):
        J = b * E
        try:
            dphi, roots = deflection_angle(b, E, J, q_, Q, gamma, M)
        except ValueError:
            continue
        # phi_max generoso: el evento terminal en du/dphi=0 detiene la integracion
        # exactamente en el punto de retorno r_D, independientemente de este limite superior.
        sol = integrate_photon_trajectory(b, E, J, q_, Q, gamma, M, phi_max=4.0, n_eval=6000)
        u = sol.y[0]
        # recortar a r<=r_plot_max solo para la visualizacion (el punto de partida u_start=1e-6
        # corresponde a r~1e6, fisicamente "el infinito" pero irrelevante para ver la geometria
        # cerca del agujero negro -- si se incluyera dominaria la escala del grafico)
        r_plot_max = 3.5 * max(bs)
        mask = (u > 1e-8) & (1.0 / np.where(u > 1e-8, u, np.inf) < r_plot_max)
        r = 1.0 / u[mask]
        phi = sol.t[mask]
        # trayectoria completa: ida (phi de 0 al punto de retorno) + vuelta reflejada (simetria)
        phi_full = np.concatenate([phi, 2 * phi[-1] - phi[::-1]])
        r_full = np.concatenate([r, r[::-1]])
        x = r_full * np.cos(phi_full - phi_full[0] - np.pi / 2)
        y = r_full * np.sin(phi_full - phi_full[0] - np.pi / 2)
        ax.plot(x, y, color=c, label=fr"$b={b:.1f}M$ ($\delta\varphi={dphi:.3f}$)")

    ax.plot(0, 0, "k*", ms=14)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x/M$")
    ax.set_ylabel(r"$y/M$")
    ax.set_title(title)
    ax.legend(loc="upper right", frameon=False, fontsize=8.5)
    no_grid(ax)

fig.suptitle("Trayectorias de deflexión de una partícula ultrarelativista\n"
             r"($M=1,\ Q=0.3,\ \gamma=0.001,\ E=1$)")
fig.tight_layout(rect=[0, 0, 1, 0.92])

base = "/mnt/user-data/outputs/cap8_figuras/fig7_trayectoria_foton"
pdf_path, png_path = save_fig(fig, base)
print("guardado:", pdf_path)
