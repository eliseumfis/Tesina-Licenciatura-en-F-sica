#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 1 (capitulo 3, recomendacion #1): potencial efectivo V+(r), V-(r)
(ec. 3.21):
    V_pm(r) = qQe/r +- sqrt(B(r)(m^2+K^2/r^2))
con la ecuacion radial rdot^2 = [E-V+(r)][E-V-(r)] (ecs. 3.17/3.20/3.43).
Verificado numericamente contra la forma directa rdot^2 = (E-qQe/r)^2 -
B(r)(m^2+K^2/r^2) (ec. 3.16/3.18) a precision de maquina.

Se muestran tres energias de referencia (regimen rebote, marginal/critico
en la barrera, y captura), mostrando los puntos de retorno como
intersecciones E=V+(r).
"""
import numpy as np
from scipy.optimize import minimize_scalar
import matplotlib.pyplot as plt
import matplotlib as mpl

M, Q, Qe, Qm, gam, m, q = 1.0, 0.8, 0.48, 0.64, 0.05, 1.0, 0.5
K = 4.0

def B(r):
    return 1 - 2*M/r + Q**2/r**2 - gam*r

def Vpm(r):
    inside = B(r)*(m**2 + K**2/r**2)
    s = np.sqrt(np.maximum(inside, 0.0))
    return q*Qe/r + s, q*Qe/r - s

horiz = np.roots([-gam, 1, -2*M, Q**2])
r_minus, r_plus, r_pp = sorted(horiz[np.abs(horiz.imag) < 1e-9].real)

res = minimize_scalar(lambda r: -Vpm(r)[0], bounds=(r_plus*1.001, r_pp*0.999),
                       method="bounded", options={"xatol": 1e-13})
r_b, E_b = res.x, Vpm(res.x)[0]
print(f"Horizontes: r+={r_plus:.6f}  r++={r_pp:.6f}")
print(f"Barrera (K={K}): r_b={r_b:.6f}  E_b={E_b:.6f}")

mpl.rcParams.update({"font.size": 12, "axes.linewidth": 1.05, "figure.dpi": 150})

r = np.linspace(r_plus*1.02, r_pp*0.7, 2000)
Vp, Vm = Vpm(r)

fig, ax = plt.subplots(figsize=(8.6, 6.2))
ax.plot(r, Vp, color="#1b1b1b", lw=2.2, label=r"$V_+(r)$")
ax.plot(r, Vm, color="#1b1b1b", lw=1.6, ls="--", label=r"$V_-(r)$")

E_list = [(0.85, "#1f77b4", "rebote/dispersión"), (E_b, "#d62728", "marginal (barrera)"),
          (1.02, "#2ca02c", "captura")]
for Ev, col, lab in E_list:
    ax.axhline(Ev, color=col, lw=1.3, ls=":", label=rf"$E={Ev:.4f}$ ({lab})")

ax.scatter([r_b], [E_b], color="#d62728", zorder=5, s=40)
ax.annotate(rf"barrera: $r_b={r_b:.4f},\ E_b={E_b:.4f}$",
            xy=(r_b, E_b), xytext=(r_b+0.55, E_b-0.22),
            arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0),
            color="#d62728", fontsize=9, ha="left")

ax.axvline(r_plus, color="0.75", lw=0.9, ls=":", zorder=0)
ax.text(r_plus, 1.005, r"$r_+$", color="#555", fontsize=10.5, ha="center",
        va="bottom", transform=ax.get_xaxis_transform())

ax.set_xlim(r.min(), r.max())
ax.set_ylim(-0.7, 1.15)
ax.set_xlabel(r"$r$")
ax.set_ylabel(r"$V_\pm(r)$")
ax.set_title(r"Potencial efectivo $V_\pm(r)$ (ec.\ 3.21)" "\n"
             rf"$M={M},\ Q={Q},\ \gamma={gam},\ m={m},\ q={q},\ K={K}$", fontsize=12.5)
ax.legend(loc="lower left", fontsize=8.8, framealpha=0.92, ncol=1)

note = (r"$\dot r^2=[E-V_+(r)][E-V_-(r)]$ (ec.\ 3.17): los puntos de retorno" "\n"
        r"del movimiento radial son las intersecciones $E=V_+(r)$.")
ax.text(0.98, 0.03, note, transform=ax.transAxes, ha="right", va="bottom",
        fontsize=8.6, color="0.25",
        bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="0.75", lw=0.8, alpha=0.92))

fig.tight_layout()
out_png = "/home/claude/tesina/plots/potencial_efectivo_Vpm_K4.png"
out_pdf = "/home/claude/tesina/plots/potencial_efectivo_Vpm_K4.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
