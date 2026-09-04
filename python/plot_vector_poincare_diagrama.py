#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 1 (capitulo 4, recomendacion #1): diagrama del vector de Poincare
J = L - qQm rhat (ec. 4.9-4.12).

Como L es siempre perpendicular a rhat (L=r x v no tiene componente
radial), L y -qQm*rhat forman un triangulo RECTANGULO cuya hipotenusa es
J: esto es exactamente la ec. 4.13, J^2=|L|^2-2qQm(L.rhat)+q^2Qm^2=
|L|^2+q^2Qm^2 (el termino cruzado se anula porque L.rhat=0). Se dibuja
como triangulo rectangulo 2D (proyeccion en el plano que contiene L y
rhat), con el cateto qQm exagerado para que sea visible (qQm=0.32 es
pequeno frente a K=4).

Verificacion numerica: se construye L en un punto arbitrario de una
trayectoria usando la ec. 4.3 y se comprueba que L.rhat=0 exactamente,
que |L|=K (ec. 4.8), y que |J|=sqrt(K^2+q^2Qm^2) (ec. 4.14).
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import FancyArrowPatch, Arc

q, Qm, K, J = 0.5, 0.64, 4.0, 3.0

th0, ph0 = 1.15, 0.4
r0 = 5.0
rhat = np.array([np.sin(th0)*np.cos(ph0), np.sin(th0)*np.sin(ph0), np.cos(th0)])
thhat = np.array([np.cos(th0)*np.cos(ph0), np.cos(th0)*np.sin(ph0), -np.sin(th0)])
phhat = np.array([-np.sin(ph0), np.cos(ph0), 0.0])

phidot = (J + q*Qm*np.cos(th0)) / (r0**2*np.sin(th0)**2)
csc2term = (J + q*Qm*np.cos(th0))**2/np.sin(th0)**2
thetadot = np.sqrt(max(K**2 - csc2term, 0.0)) / r0**2

Ltheta_comp = -r0**2*np.sin(th0)*phidot
Lphi_comp = r0**2*thetadot
Lvec = Ltheta_comp*thhat + Lphi_comp*phhat

Lmag = np.linalg.norm(Lvec)
Ldotr = np.dot(Lvec, rhat)
print(f"|L| = {Lmag:.6f}  (debe ser K = {K})")
print(f"L.rhat = {Ldotr:.3e}  (debe ser ~0: L siempre perpendicular a rhat)")
assert np.isclose(Lmag, K, rtol=1e-10)
assert abs(Ldotr) < 1e-10

Jvec3 = Lvec - q*Qm*rhat
Jmag = np.linalg.norm(Jvec3)
Jexp = np.sqrt(K**2 + q**2*Qm**2)
print(f"|J| = {Jmag:.6f}  (debe ser sqrt(K^2+q^2Qm^2) = {Jexp:.6f})")
assert np.isclose(Jmag, Jexp, rtol=1e-10)

# --------------------------------------------------------------
# diagrama 2D: triangulo rectangulo. Cateto horizontal = L (magnitud K,
# exacta a escala); cateto vertical = -qQm rhat (magnitud qQm, EXAGERADA
# por un factor para que sea visible; se indica explicitamente).
# --------------------------------------------------------------
mag_exagg = 4.0  # factor de exageracion solo para el cateto qQm (visual)
Lmag_plot = K
qQm_plot = q*Qm*mag_exagg
Jmag_plot = np.sqrt(Lmag_plot**2 + qQm_plot**2)

mpl.rcParams.update({"font.size": 12.5, "figure.dpi": 150})
fig, ax = plt.subplots(figsize=(8.0, 6.0))
ax.set_aspect("equal")

O = np.array([0.0, 0.0])
Ltip = np.array([Lmag_plot, 0.0])
Jtip = np.array([Lmag_plot, qQm_plot])

def arrow(p0, p1, color, lw=2.6, mut=18):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=mut,
                                  color=color, lw=lw, zorder=6))

arrow(O, Ltip, "#1f77b4")
ax.text(Lmag_plot/2, -0.35, r"$\vec L$   ($|\vec L|=K$)", color="#1f77b4",
        fontsize=13, ha="center", va="top")

arrow(Ltip, Jtip, "#d62728")
ax.text(Lmag_plot+0.15, qQm_plot/2, r"$-qQ_m\hat r$", color="#d62728",
        fontsize=12.5, ha="left", va="center")

arrow(O, Jtip, "#2ca02c", lw=3.0)
ax.text(Jtip[0]*0.5-0.3, Jtip[1]*0.5+0.35, r"$\vec{\mathcal{J}}=\vec L-qQ_m\hat r$",
        color="#2ca02c", fontsize=13, ha="center", weight="bold")

# angulo recto en Ltip
sq = 0.35
ax.plot([Ltip[0]-sq, Ltip[0]-sq, Ltip[0]], [0, sq, sq], color="0.4", lw=1.0)

ax.text(Jtip[0]+0.15, Jtip[1]+0.05, r"$\mathcal{J}=\sqrt{K^2+q^2Q_m^2}$",
        color="0.2", fontsize=10.5, ha="left")

ax.set_xlim(-0.6, Lmag_plot+2.6)
ax.set_ylim(-2.7, qQm_plot+1.0)
ax.axis("off")
ax.set_title(r"Vector de Poincaré $\vec{\mathcal{J}}=\vec L-qQ_m\hat r$ (ec.\ 4.12)"
             "\n" r"$\vec L\perp\hat r$ siempre $\Rightarrow$ triángulo rectángulo: "
             r"$\mathcal{J}^2=|\vec L|^2+q^2Q_m^2$ (ec.\ 4.13)", fontsize=12.8)

note = (rf"Valores reales: $K={K}$, $qQ_m={q*Qm:.2f}$, $\mathcal{{J}}={Jexp:.4f}$." "\n"
        rf"El cateto $-qQ_m\hat r$ se dibujó {mag_exagg:.0f}$\times$ más grande" "\n"
        r"de lo real para que sea visible (en verdad $qQ_m\ll K$)." "\n\n"
        r"$\vec L$ cambia de dirección junto con $\hat r(\tau)$ y no se" "\n"
        r"conserva solo; $-qQ_m\hat r$ cancela exactamente esa variación" "\n"
        r"(ec.\ 4.11), dejando $\vec{\mathcal{J}}$ fijo en magnitud y dirección.")
ax.text(0.5, 0.02, note, transform=ax.transAxes, fontsize=9.2, color="0.25",
        ha="center", va="bottom",
        bbox=dict(boxstyle="round,pad=0.45", fc="white", ec="0.75", lw=0.8, alpha=0.95))

fig.tight_layout()
out_png = "/home/claude/tesina/plots/vector_poincare_diagrama.png"
out_pdf = "/home/claude/tesina/plots/vector_poincare_diagrama.pdf"
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
