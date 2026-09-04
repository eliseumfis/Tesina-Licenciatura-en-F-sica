#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 1 (capitulo 5, recomendacion #1): Xi(xi) como funcion cuadratica de
xi=cos(theta) (ecs. 5.3-5.5).

Theta(theta)=K^2-csc^2(theta)[J+qQm cos(theta)]^2 (ec. 3.24/5.1) es una
funcion trigonometrica poco manejable, pero al definir
Xi(xi)=(1-xi^2)Theta(theta) con xi=cos(theta), se vuelve una parabola
hacia abajo en xi:

    Xi(xi) = -Jcal^2 xi^2 - 2 qQm J xi + (K^2-J^2)        (ec. 5.5)

con Jcal^2=K^2+q^2Qm^2 (ec. 4.14). Sus raices son xi_pm = [-qQm J +-
K sqrt(Jcal^2-J^2)]/Jcal^2 (ec. 5.6), que acotan la banda accesible
[theta1,theta2] = [arccos(xi_minus), arccos(xi_plus)] (ec. 5.7).

Se verifica numericamente: (a) la identidad algebraica
Xi(xi)=(1-xi^2)Theta(arccos(xi)) evaluandola directamente en varios
puntos; (b) que las raices de Xi coinciden con las de Theta encontradas
por busqueda de raices independiente; (c) que el vertice de la parabola
esta en xi0=-qQm J/Jcal^2 (ec. 5.10).
"""
import numpy as np
from scipy.optimize import brentq
import matplotlib.pyplot as plt
import matplotlib as mpl

K, J, q, Qm = 4.0, 3.0, 0.5, 0.64
Jcal = np.sqrt(K**2 + q**2*Qm**2)


def Theta(theta):
    return K**2 - (J + q*Qm*np.cos(theta))**2/np.sin(theta)**2


def Xi_formula(xi):
    return -Jcal**2*xi**2 - 2*q*Qm*J*xi + (K**2 - J**2)


def Xi_direct(xi):
    # (1-xi^2) Theta(arccos(xi)), calculado SIN usar la formula cuadratica,
    # solo la definicion (ec. 5.3) mas la Theta original (ec. 3.24/5.1)
    theta = np.arccos(np.clip(xi, -1, 1))
    return (1 - xi**2)*Theta(theta)


# --- verificacion (a): identidad algebraica Xi_formula == Xi_direct ---
xi_test = np.linspace(-0.98, 0.98, 4000)
dev = np.abs(Xi_formula(xi_test) - Xi_direct(xi_test))
print(f"max |Xi_formula - Xi_direct| = {dev.max():.3e}  (debe ser ~0)")
assert dev.max() < 1e-9

# --- verificacion (b): raices de Xi_formula coinciden con raices de Theta ---
xi0 = -q*Qm*J/Jcal**2
Acal = K*np.sqrt(Jcal**2 - J**2)/Jcal**2
xi_plus, xi_minus = xi0 + Acal, xi0 - Acal
print(f"xi0={xi0:.6f}  A={Acal:.6f}  xi_plus={xi_plus:.6f}  xi_minus={xi_minus:.6f}")
print(f"Xi_formula(xi_plus)={Xi_formula(xi_plus):.3e}  Xi_formula(xi_minus)={Xi_formula(xi_minus):.3e}  (deben ser ~0)")

theta1_formula = np.degrees(np.arccos(xi_minus))
theta2_formula = np.degrees(np.arccos(xi_plus))

thetas_grid = np.linspace(1e-4, np.pi - 1e-4, 200000)
vals = Theta(thetas_grid)
sign_changes = np.where(np.diff(np.sign(vals)))[0]
roots_deg = sorted(np.degrees(brentq(Theta, thetas_grid[i], thetas_grid[i+1])) for i in sign_changes)
print(f"raices de Theta (busqueda independiente): {roots_deg}")
print(f"raices via formula xi_pm: [{theta2_formula:.6f}, {theta1_formula:.6f}]")
assert np.isclose(roots_deg[0], theta2_formula, atol=1e-4)
assert np.isclose(roots_deg[1], theta1_formula, atol=1e-4)

# --- verificacion (c): vertice de la parabola en xi0 ---
xi_fine = np.linspace(-1, 1, 400001)
xi_vertex_num = xi_fine[np.argmax(Xi_formula(xi_fine))]
print(f"vertice numerico de Xi(xi): {xi_vertex_num:.6f}  (formula xi0={xi0:.6f})")
assert np.isclose(xi_vertex_num, xi0, atol=1e-3)

# ---------------------------------------------------------------
mpl.rcParams.update({"font.size": 12.5, "axes.linewidth": 1.05, "figure.dpi": 150})
fig, ax = plt.subplots(figsize=(8.6, 6.2))

xi_plot = np.linspace(-1, 1, 2000)
ax.plot(xi_plot, Xi_formula(xi_plot), color="#1f77b4", lw=2.2,
        label=r"$\Xi(\xi)=-\mathcal{J}^2\xi^2-2qQ_mJ\xi+(K^2-J^2)$  (ec. 5.5)")
ax.axhline(0, color="0.3", lw=0.9)

ax.axvspan(xi_minus, xi_plus, color="#1f77b4", alpha=0.09)
ax.plot([xi_minus, xi_plus], [0, 0], "o", color="#d62728", ms=8, zorder=5)
ax.annotate(rf"$\xi_-={xi_minus:.4f}$" "\n" rf"$\theta_1={theta1_formula:.2f}^\circ$",
            xy=(xi_minus, 0), xytext=(xi_minus - 0.05, 6.0), fontsize=9.8,
            color="#d62728", ha="right",
            arrowprops=dict(arrowstyle="-", color="#d62728", lw=0.9))
ax.annotate(rf"$\xi_+={xi_plus:.4f}$" "\n" rf"$\theta_2={theta2_formula:.2f}^\circ$",
            xy=(xi_plus, 0), xytext=(xi_plus + 0.05, 6.0), fontsize=9.8,
            color="#d62728", ha="left",
            arrowprops=dict(arrowstyle="-", color="#d62728", lw=0.9))

ax.axvline(xi0, color="0.45", lw=1.0, ls=":")
ax.plot([xi0], [Xi_formula(xi0)], "s", color="0.25", ms=6)
ax.annotate(rf"vértice $\xi_0={xi0:.4f}$" "\n" r"(ec. 5.10)",
            xy=(xi0, Xi_formula(xi0)), xytext=(xi0 + 0.32, Xi_formula(xi0) - 3.0),
            fontsize=9.5, color="0.25",
            arrowprops=dict(arrowstyle="-", color="0.4", lw=0.8))

ax.set_xlabel(r"$\xi=\cos\theta$")
ax.set_ylabel(r"$\Xi(\xi)$")
ax.set_title(r"$\Xi(\xi)=(1-\xi^2)\Theta(\theta)$: forma cuadrática del movimiento polar"
             "\n" r"(ecs. 5.3-5.7), $K=%.0f$, $J=%.0f$, $q=%.1f$" % (K, J, q), fontsize=12.4)
ax.legend(loc="lower center", fontsize=9.6, framealpha=0.92)
ax.set_xlim(-1, 1)
ax.grid(alpha=0.3)

fig.tight_layout()
out_png = "/home/claude/tesina/plots/Xi_xi_cuadratica.png"
out_pdf = "/home/claude/tesina/plots/Xi_xi_cuadratica.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
