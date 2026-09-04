#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 2 (capitulo 3, recomendacion #2): potencial polar Theta(theta)
(ec. 3.24):
    Theta(theta) = r^4 thetadot^2 = K^2 - csc^2(theta) [J+qQm cos(theta)]^2
comparado con el limite neutro q->0 (fijando K=J, ecs. 3.25-3.27):
    Theta(theta)|_{q=0,K=J} = -J^2 cot^2(theta)
que es <=0 en todo theta, con raiz doble exactamente en theta=pi/2 (plano
ecuatorial degenerado). Para q!=0 en cambio Theta(theta)>=0 en una banda
genuina de theta alrededor de pi/2 (region fisicamente accesible),
consistente con el fenomeno de Poincare (1896): la carga sale del plano
ecuatorial.

Verificado numericamente: Theta(theta;K=J,q=0) coincide algebraicamente
con -J^2 cot^2(theta) en toda la grilla.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

q, Qm = 0.5, 0.64
K, J = 4.0, 3.0

def Theta(theta, K, J, qval, Qmval):
    return K**2 - (J + qval*Qmval*np.cos(theta))**2/np.sin(theta)**2

theta = np.linspace(0.05, np.pi-0.05, 2000)

Th_general = Theta(theta, K, J, q, Qm)
Th_q0 = -(J**2)*(np.cos(theta)/np.sin(theta))**2   # q=0, K=J (ec. 3.26)

# chequeo algebraico
assert np.allclose(Theta(theta, J, J, 0.0, Qm), Th_q0)

# banda fisicamente accesible (Theta>=0) para el caso general
accessible = Th_general >= 0
theta_min = theta[accessible][0]
theta_max = theta[accessible][-1]
print(f"banda accesible (q={q}): theta in [{np.degrees(theta_min):.3f}, {np.degrees(theta_max):.3f}] grados")

mpl.rcParams.update({"font.size": 12, "axes.linewidth": 1.05, "figure.dpi": 150})

fig, ax = plt.subplots(figsize=(8.6, 5.8))

ax.axvspan(np.degrees(theta_min), np.degrees(theta_max), color="#1f77b4", alpha=0.10, zorder=0)
ax.plot(np.degrees(theta), Th_general, color="#1f77b4", lw=2.2,
        label=rf"$\Theta(\theta)$, $q={q}$, $K={K:.0f}$, $J={J:.0f}$ (ec.\ 3.24)")
ax.plot(np.degrees(theta), Th_q0, color="#d62728", lw=1.8, ls="--",
        label=r"$\Theta(\theta)|_{q=0,\,K=J}=-J^2\cot^2\theta$ (ec.\ 3.26)")
ax.axhline(0, color="0.5", lw=0.9)
ax.axvline(90, color="0.75", lw=0.9, ls=":", zorder=0)
ax.text(90, 0.94, r"$\theta=\pi/2$", color="0.35", fontsize=10, ha="center",
        va="top", transform=ax.get_xaxis_transform())

ax.scatter([90], [0.0], color="#d62728", zorder=5, s=32)
ax.annotate(r"raíz doble en $\theta=\pi/2$" "\n(plano ecuatorial degenerado)",
            xy=(90, 0), xytext=(105, -6.5),
            arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0),
            color="#d62728", fontsize=9)

ax.annotate(rf"banda accesible: $\theta\in[{np.degrees(theta_min):.1f}^\circ,{np.degrees(theta_max):.1f}^\circ]$",
            xy=(np.degrees(theta_min), 0), xytext=(35, 5.5),
            arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0),
            color="#1f77b4", fontsize=9)

ax.set_xlim(0, 180)
ax.set_ylim(-10, 17)
ax.set_xlabel(r"$\theta$ (grados)")
ax.set_ylabel(r"$\Theta(\theta)$")
ax.set_title(r"Potencial polar $\Theta(\theta)=r^4\dot\theta^2$: acoplamiento $q\neq0$ vs.\ límite $q\to0$")
ax.legend(loc="upper center", fontsize=9.3, framealpha=0.92)

fig.tight_layout()
out_png = "/home/claude/tesina/plots/potencial_polar_theta_K4_J3.png"
out_pdf = "/home/claude/tesina/plots/potencial_polar_theta_K4_J3.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
