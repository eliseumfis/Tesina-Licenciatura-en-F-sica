#!/usr/bin/env python3
"""
Figura 6 -- Las cuatro raíces reales r_D>r_F>r_f>r_4 del polinomio cuártico
P_4(r) (ecuación de Ferrari, capitulo8.tex) en función del parámetro de impacto b,
para q=0, mostrando cómo r_D y r_F colisionan exactamente en b=b_C (frontera entre
el régimen de dispersión, b>b_C, y el de captura, b<=b_C, donde el polinomio ya
no tiene una raíz real más grande que sirva de punto de retorno exterior).
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fig8_common"))
import numpy as np
import matplotlib.pyplot as plt
from style import setup_style, no_grid, save_fig
from physics import ferrari_roots, find_bC

setup_style()

M, Q, gamma, E, q = 1.0, 0.3, 0.001, 1.0, 0.0
bC = find_bC(E, None, q, Q, gamma, M, b_lo=3.0, b_hi=10.0)

bs = np.linspace(bC * 1.001, bC * 3.0, 500)
rD, rF, rf, r4 = [], [], [], []
for b in bs:
    d, f_, ff, r4v, _, _ = ferrari_roots(b, E, b * E, q, Q, gamma, M)
    rD.append(d); rF.append(f_); rf.append(ff); r4.append(r4v)

fig, ax = plt.subplots(figsize=(7.4, 5.2))
ax.plot(bs, rD, color="#1a3f6b", label=r"$r_D$ (retorno exterior)")
ax.plot(bs, rF, color="#c0392b", label=r"$r_F$")
ax.plot(bs, rf, color="#1e8449", label=r"$r_f$")
ax.plot(bs, r4, color="#7d3c98", label=r"$r_4$ (negativa, no física)")
ax.axvline(bC, color="gray", ls=":", lw=1.1)
ax.annotate(fr"$b_C={bC:.3f}\,M$" + "\n" + r"($r_D=r_F$, raíz doble)",
            xy=(bC, (rD[0] + rF[0]) / 2), xytext=(bC * 1.08, (rD[0] + rF[0]) / 2 + 6.5),
            fontsize=9.5, ha="left",
            arrowprops=dict(arrowstyle="->", lw=0.8, color="gray"))

ax.set_xlabel(r"$b/M$")
ax.set_ylabel(r"$r_j/M$")
ax.set_title("Raíces del polinomio cuártico radial $\\mathcal{P}_4(r)$ vs. $b$\n"
             r"($M=1,\ Q=0.3,\ \gamma=0.001,\ q=0$)")
ax.legend(loc="lower right", frameon=True, framealpha=0.9, edgecolor="none")
no_grid(ax)
fig.tight_layout()

base = "/mnt/user-data/outputs/cap8_figuras/fig6_raices_vs_b"
pdf_path, png_path = save_fig(fig, base)
print("guardado:", pdf_path, " bC=", bC)
