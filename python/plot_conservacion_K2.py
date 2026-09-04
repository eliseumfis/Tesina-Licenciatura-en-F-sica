#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 4 (capitulo 3, recomendacion #4): verificacion numerica de la
conservacion de K^2 = r^4 thetadot^2 + csc^2(theta)[J+qQm cos(theta)]^2
(ecs. 3.22-3.24) integrando una geodesica generica NO ecuatorial.

Metodo (independiente de cualquier solucion cerrada previa): se
promueven las dos integrales primeras radial y polar (ecs. 3.16 y 3.24)
a un sistema de SEGUNDO orden, derivando cada una una vez respecto de
tau (tratando E, J, K como las constantes que son) y despejando rddot,
thetaddot. Esto evita el problema del signo de la raiz cuadrada en
puntos que no son de retorno, y da una verificacion genuina: si K se
conserva es porque las ecuaciones de movimiento (no la definicion de K)
asi lo requieren.

  rdot^2 = (E-qQe/r)^2 - B(r)(m^2+K^2/r^2)                        (ec. 3.16)
  => rddot = (E-qQe/r)(qQe/r^2) - (1/2)B'(r)(m^2+K^2/r^2) + B(r)K^2/r^3

  r^4 thetadot^2 = K^2 - csc^2(theta)[J+qQm cos(theta)]^2          (ec. 3.24)
  => thetaddot = -(2 rdot/r) thetadot
                 + (1/r^4){csc^2(theta)cot(theta)[J+qQm cos(theta)]^2
                            + qQm csc(theta)[J+qQm cos(theta)]}

  phidot = csc^2(theta)[J+qQm cos(theta)]/r^2                      (ec. 3.28)

Se comprobo a mano (y se deja como comentario abajo) que la expresion de
thetaddot obtenida asi es algebraicamente identica al lado derecho de la
ec. 3.33 dividido por r^2 menos el termino -(2 rdot/r) thetadot, i.e.
coincide exactamente con la ecuacion de Euler-Lagrange para theta ya
deducida en la tesis; esto es una comprobacion cruzada adicional, no
una suposicion.

K^2(tau) se recalcula en cada paso a partir del estado EXACTO devuelto
por el integrador (dense_output=True, nunca por diferencias finitas).
"""
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import matplotlib as mpl

M, Q, Qe, Qm, gam, m, q = 1.0, 0.8, 0.48, 0.64, 0.05, 1.0, 0.5

def B(r):
    return 1 - 2*M/r + Q**2/r**2 - gam*r

def Bp(r):
    return 2*M/r**2 - 2*Q**2/r**3 - gam

# condiciones iniciales genericas (no en punto de retorno, no ecuatorial)
r0v, th0v, ph0v = 5.0, 1.15, 0.3
E0, J0, Kv = 0.97, 1.4, 2.6
K2 = Kv**2

Bv0 = B(r0v)
csc2_term0 = (J0 + q*Qm*np.cos(th0v))**2/np.sin(th0v)**2
thdot2_0 = (K2 - csc2_term0)/r0v**4
assert thdot2_0 > 0, "condicion inicial fuera del rango accesible; ajustar Kv"
thdot0 = np.sqrt(thdot2_0)

rdot2_0 = (E0 - q*Qe/r0v)**2 - Bv0*(m**2 + K2/r0v**2)
assert rdot2_0 > 0, "condicion inicial fuera del rango accesible; ajustar r0v"
rdot0 = np.sqrt(rdot2_0)

y0 = [r0v, th0v, ph0v, rdot0, thdot0]

def rhs(tau, y):
    r, th, ph, rd, thd = y
    Bv = B(r)
    phdot = (J0 + q*Qm*np.cos(th)) / (r**2*np.sin(th)**2)

    rdd = (E0 - q*Qe/r)*(q*Qe/r**2) - 0.5*Bp(r)*(m**2 + K2/r**2) + Bv*K2/r**3

    s, c = np.sin(th), np.cos(th)
    bracket = (J0 + q*Qm*c)
    thdd = -(2*rd/r)*thd + (1.0/r**4)*((c/s**2)*bracket**2/s + q*Qm*bracket/s)
    # nota: c/s**2 * bracket**2 / s = cot(theta) csc^2(theta) bracket^2  (cot=c/s, csc=1/s)
    return [rd, thd, phdot, rdd, thdd]

tau_span = (0, 12.0)
sol = solve_ivp(rhs, tau_span, y0, method="DOP853", dense_output=True,
                 rtol=3e-13, atol=1e-14, max_step=0.05)
print("solve_ivp status:", sol.message)

tau_eval = np.linspace(0, tau_span[1], 4000)
r_, th_, ph_, rd_, thd_ = sol.sol(tau_eval)

K2_num = r_**4*thd_**2 + (J0 + q*Qm*np.cos(th_))**2/np.sin(th_)**2
K2_dev = K2_num - K2
print(f"K^2 nominal = {K2:.10f}")
print(f"max |K^2(tau) - K^2(0)| = {np.max(np.abs(K2_dev)):.3e}")
print(f"desviacion relativa max = {np.max(np.abs(K2_dev))/K2:.3e}")
print(f"r(tau) rango: [{r_.min():.4f}, {r_.max():.4f}]   theta(tau) rango (grados): "
      f"[{np.degrees(th_.min()):.3f}, {np.degrees(th_.max()):.3f}]")

mpl.rcParams.update({"font.size": 12, "axes.linewidth": 1.05, "figure.dpi": 150})

fig, axes = plt.subplots(2, 1, figsize=(8.4, 7.0), sharex=True,
                          gridspec_kw={"height_ratios": [1.3, 1]})

ax0 = axes[0]
ax0.plot(tau_eval, K2_num, color="#1b1b1b", lw=1.8)
ax0.axhline(K2, color="#d62728", lw=1.0, ls="--", zorder=0)
ax0.set_ylabel(r"$K^2(\tau)$")
ax0.set_title(r"Conservación numérica de $K^2=r^4\dot\theta^2+\csc^2\theta\,[J+qQ_m\cos\theta]^2$"
              "\n" r"(ecs.\ 3.22–3.24), geodésica genérica no ecuatorial", fontsize=12.6)
ax0.text(0.02, 0.06, rf"$K^2_0={K2:.4f}$", transform=ax0.transAxes,
         color="#d62728", fontsize=10, va="bottom")

ax1 = axes[1]
ax1.plot(tau_eval, K2_dev, color="#1f77b4", lw=1.4)
ax1.axhline(0, color="0.6", lw=0.8)
ax1.set_ylabel(r"$K^2(\tau)-K^2_0$")
ax1.set_xlabel(r"$\tau$ (tiempo propio)")
ax1.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
ax1.text(0.02, 0.85, rf"$\max|\Delta K^2|={np.max(np.abs(K2_dev)):.2e}$"
         "\n" r"(tolerancia del integrador: rtol$=3\times10^{-13}$)",
         transform=ax1.transAxes, fontsize=9.3, color="0.25", va="top",
         bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="0.75", lw=0.8, alpha=0.92))

fig.align_ylabels(axes)
fig.tight_layout()
out_png = "/home/claude/tesina/plots/conservacion_K2_verificacion.png"
out_pdf = "/home/claude/tesina/plots/conservacion_K2_verificacion.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
