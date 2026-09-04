#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura (recomendacion #3, capitulo 2): densidad y presiones de
quintaesencia rho_q(r), p_r(r), p_theta(r) juntas (ec. 2.33, wq=-2/3):
    rho_q(r) = gamma/(4 pi r)
    p_r(r)   = -rho_q(r)
    p_theta(r) = -rho_q(r)/2
Ilustra la anisotropia del fluido de Kiselev: p_r es tension pura
(exactamente opuesta a la densidad), p_theta es la mitad de eso.
Sin grid de fondo; guarda .png y .pdf (vectorial, editable en Illustrator).
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

M, Q, gam = 1.0, 0.8, 0.05

def rho_q(r):
    return gam/(4*np.pi*r)

def p_r(r):
    return -rho_q(r)

def p_theta(r):
    return -rho_q(r)/2

# chequeo de consistencia: p_r + 2 p_theta = 3 wq rho_q, wq=-2/3
rchk = np.array([0.5, 1.0, 3.0, 10.0])
wq = -2/3
assert np.allclose(p_r(rchk) + 2*p_theta(rchk), 3*wq*rho_q(rchk))

horiz = np.roots([-gam, 1, -2*M, Q**2])
r_minus, r_plus, r_pp = sorted(horiz[np.abs(horiz.imag) < 1e-9].real)

mpl.rcParams.update({"font.size": 12, "axes.linewidth": 1.05, "figure.dpi": 150})

r = np.linspace(0.15, 3.0, 900)

fig, ax = plt.subplots(figsize=(8.2, 5.2))
ax.plot(r, rho_q(r), color="#6a3d9a", lw=2.2, label=r"$\rho_q(r)=\gamma/(4\pi r)$")
ax.plot(r, p_r(r), color="#d62728", lw=1.8, ls="--", label=r"$p_r(r)=-\rho_q(r)$")
ax.plot(r, p_theta(r), color="#ff7f0e", lw=1.8, ls="-.", label=r"$p_\theta(r)=-\rho_q(r)/2$")
ax.axhline(0, color="0.6", lw=0.8)

for rh, lab in [(r_minus, r"$r_-$"), (r_plus, r"$r_+$")]:
    ax.axvline(rh, color="0.75", lw=0.9, ls=":", zorder=0)
    ax.text(rh, -0.082, lab, color="#8c1c13", fontsize=10.5, ha="center")

ax.set_xlim(r.min(), r.max())
ax.set_ylim(-0.09, 0.09)
ax.set_xlabel(r"$r$")
ax.set_ylabel("")
ax.set_title("Densidad y presiones de quintaesencia ($w_q=-2/3$)\n"
             rf"$\gamma={gam}$", fontsize=13)
ax.legend(loc="upper right", fontsize=10, framealpha=0.92)

fig.tight_layout()
out_png = "/home/claude/tesina/plots/quintaesencia_densidad_presiones_gam005.png"
out_pdf = "/home/claude/tesina/plots/quintaesencia_densidad_presiones_gam005.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
