#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura (d): trayectoria 3D completa (x,y,z) combinando r(lambda), theta(lambda)
(ec. 5.16, nutacion entre dos conos alrededor del vector de Poincare J) y
phi(lambda) (cuadratura acumulada), para el regimen mas ilustrativo (marginal/
critica, E~E_U): larga duracion temporal para que se note claramente la
nutacion entre los dos conos limite theta_min, theta_max mientras la
componente radial permanece merodeando cerca de r_U (varias vueltas antes de
alejarse).
"""
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import matplotlib as mpl
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
import os, sys
sys.path.insert(0, ".")
from orbitas_generales_common import (M, Q, gam, Qe, Qm, m, q, K, J,
                                       r_plus, r_pp, P5, P5p, real_roots,
                                       R_U, E_U, theta_of_lambda,
                                       phi_of_lambda_quadrature, setup_fonts)

setup_fonts()
mpl.rcParams.update({"font.size": 11.6, "figure.dpi": 150, "font.family": "EB Garamond"})

eps = 1e-9
E_c = E_U*(1-eps)
roots_c = real_roots(E_c)
r_in_c = roots_c[roots_c > r_plus][0]


def rhs(lam, y):
    return [y[1], 0.5*P5p(y[0], E_c)]


sol = solve_ivp(rhs, [0, 25.0], [r_in_c, 0.0], max_step=0.003, rtol=1e-12, atol=1e-14,
                 dense_output=True)
lam = np.linspace(0, sol.t[-1], 20000)
r_lam = sol.sol(lam)[0]
diff = np.max(np.abs(sol.sol(lam)[1]**2 - P5(r_lam, E_c)))
print(f"verificacion (dr/dlambda)^2=P5(r): diff max = {diff:.3e}")

th_lam, xi_lam = theta_of_lambda(lam)
phi_lam, _ = phi_of_lambda_quadrature(lam)

th_min = np.degrees(th_lam.max())  # arccos decreasing; min of xi -> max theta
th_max = np.degrees(th_lam.min())
print(f"theta oscila entre {th_lam.min()*180/np.pi:.4f} y {th_lam.max()*180/np.pi:.4f} grados")
print(f"numero de periodos de nutacion cubiertos: {lam[-1]/(2*np.pi/np.sqrt(K**2+q**2*Qm**2)):.2f}")

x_ = r_lam*np.sin(th_lam)*np.cos(phi_lam)
y_ = r_lam*np.sin(th_lam)*np.sin(phi_lam)
z_ = r_lam*np.cos(th_lam)

fig = plt.figure(figsize=(9.6, 9.0))
ax = fig.add_subplot(111, projection="3d")

# conos limite theta_min, theta_max (alrededor de z, que aqui coincide con
# el eje de referencia usado en la solucion cerrada theta(lambda), cap. 5)
hcone = 1.05*r_lam.max()
u = np.linspace(0, 2*np.pi, 220)
for th_lim, col, ls in [(th_lam.min(), "#9ecae1", "-"), (th_lam.max(), "#fdae6b", "--")]:
    rim = np.stack([hcone*np.sin(th_lim)*np.cos(u), hcone*np.sin(th_lim)*np.sin(u),
                     hcone*np.cos(th_lim)*np.ones_like(u)], axis=1)
    ax.plot(rim[:, 0], rim[:, 1], rim[:, 2], color=col, lw=1.2, alpha=0.85, ls=ls)
    for uu in np.linspace(0, 2*np.pi, 16, endpoint=False):
        p = np.array([hcone*np.sin(th_lim)*np.cos(uu), hcone*np.sin(th_lim)*np.sin(uu), hcone*np.cos(th_lim)])
        ax.plot([0, p[0]], [0, p[1]], [0, p[2]], color=col, lw=0.4, alpha=0.4)

ax.plot(x_, y_, z_, color="#d62728", lw=0.6, alpha=0.9)
ax.scatter([x_[0]], [y_[0]], [z_[0]], color="black", s=25, zorder=6)
ax.plot([0, 0], [0, 0], [0, hcone*1.1], color="0.4", lw=1.0, ls=":")
ax.text(0, 0, hcone*1.16, r"$\hat z$", color="0.3", fontsize=11, ha="center")

ax.set_box_aspect((1, 1, 1))
lim = hcone*1.05
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim)
ax.set_axis_off()
ax.view_init(elev=20, azim=42)

ax.set_title(
    r"Trayectoria 3D sobre la envolvente cónica de Poincaré (régimen marginal, $E\approx E_U$)"
    "\n" rf"nutación entre $\theta_{{\min}}={np.degrees(th_lam.min()):.2f}^\circ$ (cono azul) y "
    rf"$\theta_{{\max}}={np.degrees(th_lam.max()):.2f}^\circ$ (cono naranja)"
    "\n" rf"mientras $r(\lambda)$ merodea cerca de $r_U={R_U:.3f}$ ($K={K:.0f}$, $J={J:.0f}$)",
    fontsize=12.4)

fig.tight_layout()
out_png = "/home/claude/tesina/plots/orbitas_generales_cono_3d.png"
out_pdf = "/home/claude/tesina/plots/orbitas_generales_cono_3d.pdf"
os.makedirs("/home/claude/tesina/plots", exist_ok=True)
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
