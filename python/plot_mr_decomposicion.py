#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 2.X (recomendacion #4): descomposicion de la funcion de masa m(r)
(capitulo 2, ec. 2.28) en su parte electromagnetica m_EM(r) y su parte de
quintaesencia m_q(r), para el caso wq=-2/3 usado en toda la tesina.

De la seccion 2.2.4-2.2.5:
    m_EM(r) = -Q^2/(2r)                          (ec. 2.26)
    m_q(r)  = (gamma/2) r^2   [ wq=-2/3 ]         (ec. 2.27, 2.30 con -3wq=2)
    m(r)    = M + m_EM(r) + m_q(r)                (ec. 2.28)
    B(r)    = 1 - 2m(r)/r  =  1 - 2M/r + Q^2/r^2 - gamma r    (ec. 2.32, chequeo)

Parametros de referencia de la tesina: M=1, Q=0.8, gamma=0.05.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

M, Q, gam = 1.0, 0.8, 0.05

def m_EM(r):
    return -Q**2/(2*r)

def m_q(r):
    return 0.5*gam*r**2

def m_tot(r):
    return M + m_EM(r) + m_q(r)

def B_from_m(r):
    return 1 - 2*m_tot(r)/r

def B_direct(r):
    return 1 - 2*M/r + Q**2/r**2 - gam*r

# chequeo de consistencia con la ec. 2.32
rchk = np.array([0.5, 1.0, 2.0, 5.0, 10.0])
assert np.allclose(B_from_m(rchk), B_direct(rchk)), "inconsistencia m(r) <-> B(r)"

horiz = np.roots([-gam, 1, -2*M, Q**2])
r_minus, r_plus, r_pp = sorted(horiz[np.abs(horiz.imag) < 1e-9].real)
print(f"Horizontes: r-={r_minus:.6f}  r+={r_plus:.6f}  r++={r_pp:.6f}")

mpl.rcParams.update({"font.size": 12, "axes.linewidth": 1.05, "figure.dpi": 150})

r = np.linspace(0.15, 8.0, 900)

fig, ax = plt.subplots(figsize=(8.2, 5.6))

ax.plot(r, m_tot(r), color="#1b1b1b", lw=2.2, label=r"$m(r)=M+m_{EM}(r)+m_q(r)$")
ax.plot(r, M + m_EM(r), color="#1f77b4", lw=1.8, ls="--",
        label=r"$M+m_{EM}(r)=M-Q^2/(2r)$")
ax.plot(r, m_q(r), color="#2ca02c", lw=1.8, ls="-.",
        label=r"$m_q(r)=\frac{\gamma}{2}r^2$  ($w_q=-2/3$)")
ax.axhline(M, color="0.55", lw=1.0, ls=":", zorder=0)
ax.text(7.55, M+0.18, r"$M$", color="0.4", fontsize=11)

for rh, lab, dy in [(r_minus, r"$r_-$", -1), (r_plus, r"$r_+$", -1)]:
    ax.axvline(rh, color="0.75", lw=0.9, ls=":", zorder=0)
    ax.text(rh, ax.get_ylim()[0] if False else -1.55, lab, color="#8c1c13",
            fontsize=10.5, ha="center")

ax.set_xlim(r.min(), r.max())
ax.set_ylim(-2.0, 3.2)
ax.set_xlabel(r"$r$")
ax.set_ylabel(r"$m(r)$")
ax.set_title(r"Descomposición de la función de masa $m(r)$" "\n"
             rf"$M={M},\ Q={Q},\ \gamma={gam}$", fontsize=13)
ax.legend(loc="upper left", fontsize=10, framealpha=0.92)

note = (r"$m_{EM}(r)\to 0$ y $M+m_{EM}(r)\to M$ cuando $r\to\infty$" "\n"
        r"(sector electromagnético, se recupera Reissner-Nordström);" "\n"
        r"$m_q(r)\sim r^2$ crece sin cota: la quintaesencia" "\n"
        r"($w_q=-2/3$) domina a grandes $r$, por eso $m(r)\not\to M$.")
ax.text(0.985, 0.03, note, transform=ax.transAxes, ha="right", va="bottom",
        fontsize=8.7, color="0.25",
        bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="0.75", lw=0.8, alpha=0.92))

fig.tight_layout()
out_png = "/home/claude/tesina/plots/mr_decomposicion_M1_Q08_gam005.png"
out_pdf = "/home/claude/tesina/plots/mr_decomposicion_M1_Q08_gam005.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)  # vectorial, para editar en Illustrator
print("guardado:", out_png)
print("guardado:", out_pdf)
