#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Comparacion: V+(r) [con rectas horizontales de energia] vs. la version
"al cuadrado" de la misma condicion de punto de retorno:
    rdot=0  <=>  En = V+(r) = qQe/r + Sqrt[B(r)]           (forma con raiz)
    rdot=0  <=>  (En - qQe/r)^2 = B(r)                      (forma al cuadrado)
Ambas dan EXACTAMENTE los mismos radios de retorno (se verifica
numericamente), pero el grafico se ve muy distinto: ya no es una curva
unica comparada con rectas horizontales, sino DOS curvas -- B(r) fija, y
una familia de (En-qQe/r)^2, una distinta por cada energia -- que se
cruzan. Esta forma al cuadrado es literalmente rdot^2(r)+B(r) reordenado,
y (En-qQe/r)^2-B(r) = rdot^2(r) = P3(r)/r^2 (mismo cubico P3 ya usado en
'P3_radial_pura_dionico.nb').

Parametros de referencia fijos (24-08-2026): m=1,M=1,q=0.5,gamma=0.05,
Q=0.8,Qe=0.48,Qm=0.64.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

plt.rcParams.update({
    "font.size": 11,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "figure.autolayout": True,
})

OUTDIR = "/home/claude/tesina/"

M, Q, gamma = 1.0, 0.8, 0.05
q, Qe, Qm = 0.5, 0.48, 0.64
Q2 = Qe**2 + Qm**2


def B(r):
    return 1 - 2 * M / r + Q2 / r**2 - gamma * r


def Vplus(r):
    return q * Qe / r + np.sqrt(np.clip(B(r), 0, None))


r_minus, r_plus, r_pp = np.sort(np.roots([-gamma, 1, -2 * M, Q**2]).real)
r_barrier, V_barrier = 5.416879, 0.662166

E_list = [0.30, 0.45, 0.60, 0.999 * V_barrier, 0.75]
labels = ["E=0.30", "E=0.45", "E=0.60", "0.999 V_barrier", "E=0.75"]
colors = plt.cm.viridis(np.linspace(0.15, 0.85, len(E_list)))

eps = 1e-4
r = np.linspace(r_plus + eps, r_pp - eps, 4000)

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

# ---- Panel izquierdo: version original V+(r) vs rectas horizontales ----
ax = axes[0]
ax.plot(r, Vplus(r), lw=2.2, color="darkred", label=r"$V_+(r)$", zorder=5)
for E, col in zip(E_list, colors):
    ax.axhline(E, color=col, ls=":", lw=1.4)
ax.plot([r_barrier], [V_barrier], "o", color="black", ms=5)
ax.set_xlabel(r"$r$")
ax.set_ylabel(r"$V_+(r)$  vs.  $E$ (rectas horizontales)")
ax.set_title("Forma original: $E = V_+(r)$")
ax.set_xlim(r_plus - 0.3, r_pp + 0.3)
ax.set_ylim(0, 0.85)

# ---- Panel derecho: version al cuadrado, (En-qQe/r)^2 vs B(r) ----
ax = axes[1]
ax.plot(r, B(r), lw=2.2, color="black", label=r"$B(r)$ (fija, no depende de $E$)", zorder=5)
turning_check = {}
for E, lab, col in zip(E_list, labels, colors):
    lhs = (E - q * Qe / r) ** 2
    ax.plot(r, lhs, lw=1.6, color=col, label=rf"$(E-qQ_e/r)^2$, {lab}")
    diff = lhs - B(r)
    idxs = np.where(np.diff(np.sign(diff)))[0]
    roots = []
    for idx in idxs:
        try:
            roots.append(brentq(lambda rr, E=E: (E - q * Qe / rr) ** 2 - B(rr), r[idx], r[idx + 1]))
        except Exception:
            pass
    turning_check[E] = roots
    if roots:
        ax.plot(roots, [B(rr) for rr in roots], "o", color=col, ms=6, zorder=6)
ax.set_xlabel(r"$r$")
ax.set_ylabel(r"$B(r)$  vs.  $(E-qQ_e/r)^2$")
ax.set_title(r"Forma al cuadrado: $(E-qQ_e/r)^2 = B(r)$")
ax.set_xlim(r_plus - 0.3, r_pp + 0.3)
ax.set_ylim(0, 0.85)
ax.legend(fontsize=6.8, loc="upper right", ncol=1)

fig.suptitle(
    r"Misma condición de punto de retorno, dos formas de graficarla — "
    r"$M=1,Q=0.8,\gamma=0.05,m=1,q=0.5,Q_e=0.48,Q_m=0.64$",
    fontsize=11,
)
fig.savefig(OUTDIR + "fig_Vplus_vs_cuadrado.png", dpi=170)
plt.close(fig)

print("Radios de retorno (comparacion):")
for E in E_list:
    diff = lambda rr, E=E: Vplus(rr) - E
    idxs = np.where(np.diff(np.sign(Vplus(r) - E)))[0]
    roots_orig = []
    for idx in idxs:
        try:
            roots_orig.append(brentq(diff, r[idx], r[idx + 1]))
        except Exception:
            pass
    print(f"  E={E:.4f}:  version V+(r) -> {sorted(roots_orig)}   "
          f"version al cuadrado -> {sorted(turning_check[E])}")

print("fig_Vplus_vs_cuadrado.png OK")
