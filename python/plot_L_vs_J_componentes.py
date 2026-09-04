#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 2 (capitulo 4, recomendacion #2): comparacion directa entre las
componentes cartesianas de L(tau) (NO conservado como vector, aunque
|L|=K si lo es) y las de J(tau)=L(tau)-qQm*rhat(tau) (ec. 4.9-4.12),
integrando una geodesica generica no ecuatorial.

Se reutiliza el sistema de ecuaciones de movimiento ya verificado en el
capitulo 3 (derivando una vez las integrales primeras radial y polar,
ec. 3.16 y 3.24) mas la ecuacion azimutal 3.28, y se construye L(tau) en
coordenadas cartesianas usando la base esferica local (rhat,thetahat,
phihat) y la ec. 4.3: L = r^2 thetadot phihat - r^2 sin(theta) phidot
thetahat.

Verificado numericamente: |L(tau)|=K exactamente (ec. 4.8), L.rhat=0
exactamente (L siempre perpendicular a rhat), |J(tau)|=sqrt(K^2+q^2Qm^2)
exactamente (ec. 4.14), y CADA componente cartesiana de J(tau) es
constante (a precision de maquina) con Jz=J (ec. 4.16) -- mientras que
las tres componentes de L(tau) oscilan.
"""
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import matplotlib as mpl

M, Q, Qe, Qm, gam, m, q = 1.0, 0.8, 0.48, 0.64, 0.05, 1.0, 0.5
K, J = 4.0, 3.0
K2 = K**2

def B(r): return 1 - 2*M/r + Q**2/r**2 - gam*r
def Bp(r): return 2*M/r**2 - 2*Q**2/r**3 - gam

E0 = 0.97

def rhs(tau, y):
    r, th, ph, rd, thd = y
    Bv = B(r)
    phdot = (J + q*Qm*np.cos(th)) / (r**2*np.sin(th)**2)
    rdd = (E0 - q*Qe/r)*(q*Qe/r**2) - 0.5*Bp(r)*(m**2 + K2/r**2) + Bv*K2/r**3
    s, c = np.sin(th), np.cos(th)
    bracket = (J + q*Qm*c)
    thdd = -(2*rd/r)*thd + (1.0/r**4)*((c/s**2)*bracket**2/s + q*Qm*bracket/s)
    return [rd, thd, phdot, rdd, thdd]

r0v, th0v, ph0v = 5.0, 1.15, 0.3
Bv0 = B(r0v)
csc2_term0 = (J + q*Qm*np.cos(th0v))**2/np.sin(th0v)**2
thdot0 = np.sqrt((K2 - csc2_term0)/r0v**4)
rdot0 = np.sqrt((E0 - q*Qe/r0v)**2 - Bv0*(m**2 + K2/r0v**2))
y0 = [r0v, th0v, ph0v, rdot0, thdot0]

tau_span = (0, 15.0)
sol = solve_ivp(rhs, tau_span, y0, method="DOP853", dense_output=True,
                 rtol=3e-13, atol=1e-14, max_step=0.05)
print("solve_ivp status:", sol.message)

tau = np.linspace(0, tau_span[1], 3000)
r_, th_, ph_, rd_, thd_ = sol.sol(tau)
phdot_ = (J + q*Qm*np.cos(th_)) / (r_**2*np.sin(th_)**2)

rhat = np.stack([np.sin(th_)*np.cos(ph_), np.sin(th_)*np.sin(ph_), np.cos(th_)], axis=1)
thhat = np.stack([np.cos(th_)*np.cos(ph_), np.cos(th_)*np.sin(ph_), -np.sin(th_)], axis=1)
phhat = np.stack([-np.sin(ph_), np.cos(ph_), np.zeros_like(ph_)], axis=1)

Ltheta_comp = -r_**2*np.sin(th_)*phdot_
Lphi_comp = r_**2*thd_
Lcart = Ltheta_comp[:, None]*thhat + Lphi_comp[:, None]*phhat

Lmag = np.linalg.norm(Lcart, axis=1)
Ldotr = np.sum(Lcart*rhat, axis=1)
print(f"|L(tau)|: min={Lmag.min():.10f} max={Lmag.max():.10f}  (debe ser K={K})")
print(f"max |L.rhat| = {np.max(np.abs(Ldotr)):.3e}  (debe ser ~0)")

Jcart = Lcart - q*Qm*rhat
Jmag = np.linalg.norm(Jcart, axis=1)
Jexp = np.sqrt(K2 + q**2*Qm**2)
print(f"|J(tau)|: min={Jmag.min():.10f} max={Jmag.max():.10f}  (debe ser J_cal={Jexp:.6f})")
Jstd = Jcart.std(axis=0)
print(f"desviacion estandar de (Jx,Jy,Jz) sobre la trayectoria: {Jstd}")
print(f"Jz medio = {Jcart[:,2].mean():.10f}  (debe ser J={J})")

mpl.rcParams.update({"font.size": 12, "axes.linewidth": 1.05, "figure.dpi": 150})

fig, axes = plt.subplots(3, 1, figsize=(8.6, 8.4), sharex=True)
labels = ["x", "y", "z"]
colors_L = ["#9ecae1", "#6baed6", "#3182bd"]
colors_J = ["#fdae6b", "#e6550d", "#2ca02c"]

for i in range(3):
    ax = axes[i]
    ax.plot(tau, Lcart[:, i], color="#1f77b4", lw=1.6, label=rf"$L_{labels[i]}(\tau)$" if i == 0 else None)
    ax.plot(tau, Jcart[:, i], color="#2ca02c", lw=2.0, label=rf"$\mathcal{{J}}_{labels[i]}(\tau)$" if i == 0 else None)
    ax.set_ylabel(rf"componente ${labels[i]}$")
    ax.text(0.985, 0.06, rf"$L_{labels[i]}$ oscila; $\mathcal{{J}}_{labels[i]}$ constante",
            transform=ax.transAxes, fontsize=9, ha="right", color="0.3")

axes[0].plot([], [], color="#1f77b4", lw=1.6, label=r"$\vec L(\tau)$ (no conservado como vector)")
axes[0].plot([], [], color="#2ca02c", lw=2.0, label=r"$\vec{\mathcal{J}}(\tau)=\vec L-qQ_m\hat r$ (conservado)")
axes[0].legend(loc="upper right", fontsize=9.3, framealpha=0.92)
axes[0].set_title(r"Componentes cartesianas de $\vec L(\tau)$ vs.\ $\vec{\mathcal{J}}(\tau)$"
                   "\n" r"$|\vec L|=K$ se conserva, pero $\vec L$ como vector no; "
                   r"$\vec{\mathcal{J}}$ es constante en magnitud y dirección",
                   fontsize=12.4)
axes[2].set_xlabel(r"$\tau$ (tiempo propio)")

fig.align_ylabels(axes)
fig.tight_layout()
out_png = "/home/claude/tesina/plots/L_vs_J_componentes.png"
out_pdf = "/home/claude/tesina/plots/L_vs_J_componentes.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
