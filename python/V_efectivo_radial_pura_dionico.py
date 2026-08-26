#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Potencial efectivo radial V+(r) para la caida radial pura (K=0) del caso
dionico:  V+(r) = q Qe/r + sqrt(B(r)),  B(r) = 1 - 2M/r + Q^2/r^2 - gamma r.

Proviene de la condicion de punto de retorno rdot=0 en la ecuacion radial de
Hamilton-Jacobi con K=0, m=1 (ver 'verificacion_Amu_dionico.wls' y el
notebook 'P3_radial_pura_dionico.nb'):
    rdot^2 = (E - q A_t(r))^2 - B(r)  = 0   con A_t(r) = -Qe/r
    =>  E = -q Qe/r +- sqrt(B(r))
La rama V+(r) usada aqui corresponde a A_t(r)=+Qe/r (la convencion que
reproduce el V+(r) pedido: qQe/r + sqrt(B(r))), consistente con la nota de
signo ya dejada en 'P3_radial_pura_dionico.nb'.

Parametros de referencia FIJADOS por el usuario para TODOS los graficos de
la tesina (24-08-2026): m=1, M=1, q=0.5, gamma=0.05, Q=0.8, Qe=0.48, Qm=0.64
(chequeo: Qe^2+Qm^2 = 0.2304+0.4096 = 0.64 = 0.8^2 = Q^2, consistente).

Genera: fig_Vplus_radial_pura.png -- V+(r) con una familia de lineas de
energia E horizontales, marcando los puntos de retorno (interseccion).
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

# ---- Parametros de referencia (fijos para todos los graficos, 24-08-2026) ----
M, Q, gamma = 1.0, 0.8, 0.05
q, Qe, Qm = 0.5, 0.48, 0.64
m = 1.0
assert abs(Qe**2 + Qm**2 - Q**2) < 1e-12


def B(r):
    return 1 - 2 * M / r + Q**2 / r**2 - gamma * r


def Vplus(r):
    return q * Qe / r + np.sqrt(np.clip(B(r), 0, None))


# ---- Horizontes: raices de -gamma r^3 + r^2 - 2M r + Q^2 = 0 ----
horizons = np.sort(np.roots([-gamma, 1, -2 * M, Q**2]).real)
r_minus, r_plus, r_pp = horizons
print(f"Horizontes: r_-={r_minus:.6f}, r_+={r_plus:.6f}, r_++={r_pp:.6f}")

# ---- Dominio fisico (Zona III, region estatica): r_+ < r < r_++ ----
eps = 1e-4
r = np.linspace(r_plus + eps, r_pp - eps, 4000)
V = Vplus(r)

# ---- Barrera: maximo local de V+(r) (dV+/dr=0), buscado numericamente ----
def dV(rr):
    h = 1e-6
    return (Vplus(rr + h) - Vplus(rr - h)) / (2 * h)

rs = np.linspace(r_plus + 0.01, r_pp - 0.01, 20000)
dvs = np.array([dV(x) for x in rs])
sign_changes = np.where(np.diff(np.sign(dvs)))[0]
r_barrier = None
for idx in sign_changes:
    try:
        r_barrier = brentq(dV, rs[idx], rs[idx + 1])
        break
    except Exception:
        pass
V_barrier = Vplus(r_barrier)
print(f"Barrera: r_barrier={r_barrier:.6f}, V_barrier={V_barrier:.6f}")

# ---- Familia de energias: sub-barrera, cerca de la barrera, y super-barrera ----
E_list = [0.30, 0.45, 0.60, 0.999 * V_barrier, 0.75]
labels = [
    r"$E=0.30$ (rebota cerca de $r_+$)",
    r"$E=0.45$",
    r"$E=0.60$",
    rf"$E=0.999\,V_{{\rm barrier}}={0.999*V_barrier:.3f}$",
    r"$E=0.75$ (supera la barrera, cae hasta $r_{++}$)",
]

fig, ax = plt.subplots(figsize=(8.5, 5.5))
ax.plot(r, V, lw=2.2, color="darkred", label=r"$V_+(r)=qQ_e/r+\sqrt{B(r)}$", zorder=5)
ax.axvline(r_plus, color="gray", ls="--", lw=1.0)
ax.axvline(r_pp, color="gray", ls="--", lw=1.0)
ax.text(r_plus, ax.get_ylim()[1] if False else None, "", visible=False)  # placeholder no-op
ax.annotate(r"$r_+$", (r_plus, 0), textcoords="offset points", xytext=(2, -14), fontsize=9, color="gray")
ax.annotate(r"$r_{++}$", (r_pp, 0), textcoords="offset points", xytext=(-22, -14), fontsize=9, color="gray")
ax.plot([r_barrier], [V_barrier], "o", color="black", ms=5, zorder=6)
ax.annotate(r"$r_{\rm barrier}$", (r_barrier, V_barrier), textcoords="offset points",
            xytext=(6, 6), fontsize=9)

colors = plt.cm.viridis(np.linspace(0.15, 0.85, len(E_list)))
for E, lab, col in zip(E_list, labels, colors):
    ax.axhline(E, color=col, ls=":", lw=1.4, zorder=3)
    # puntos de retorno: interseccion V+(r)=E dentro del dominio
    diff = V - E
    idxs = np.where(np.diff(np.sign(diff)))[0]
    turning = []
    for idx in idxs:
        try:
            root = brentq(lambda rr: Vplus(rr) - E, r[idx], r[idx + 1])
            turning.append(root)
        except Exception:
            pass
    if turning:
        ax.plot(turning, [E] * len(turning), "o", color=col, ms=6, zorder=6)
    ax.text(r_pp - 0.3, E, lab, fontsize=7.8, color=col, ha="right", va="bottom")

ax.set_xlabel(r"$r$")
ax.set_ylabel(r"$V_+(r)$")
ax.set_title(
    rf"Potencial efectivo radial $V_+(r)$ — caída radial pura ($K=0$), caso diónico"
    "\n" rf"$M={M},\,Q={Q}\,(Q_e={Qe},\,Q_m={Qm}),\,\gamma={gamma},\,m={m},\,q={q}$"
)
ax.set_xlim(r_plus - 0.3, r_pp + 0.3)
ax.set_ylim(0, max(V_barrier, max(E_list)) * 1.25)
ax.legend(loc="lower center", fontsize=8.5, framealpha=0.9)

fig.savefig(OUTDIR + "fig_Vplus_radial_pura.png", dpi=170)
plt.close(fig)
print("fig_Vplus_radial_pura.png OK")
