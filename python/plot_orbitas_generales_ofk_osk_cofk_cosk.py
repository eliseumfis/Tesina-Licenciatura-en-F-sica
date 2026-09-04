#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura (e): correspondencia explicita entre los 4 regimenes de orbita
general (m!=0,K!=0) y los analogos fotonicos OFK/OSK/COFK/COSK del
Capitulo 7.2 (m->0):

  OFK  <-> dispersion: unico punto de retorno e1>r_U, vuelve al infinito
           (aqui, hasta 0.97 r_++).
  OSK  <-> mitad infalling de la rama rebote: arranca en el punto de
           retorno MAYOR de esa rama y cae hacia r_+ (se muestra solo ese
           primer tramo, no el rebote completo).
  COFK <-> mitad de la rama marginal aproximandose a r_U DESDE AFUERA.
  COSK <-> mitad de la rama marginal aproximandose a r_U DESDE ADENTRO.

Cuatro paneles en (x,y), estilo ya usado en plot_ofk_osk_combinado.py
(paleta viridis por energia, horizontes marcados).
"""
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import matplotlib as mpl
import os, sys
sys.path.insert(0, ".")
from orbitas_generales_common import (M, Q, gam, Qe, Qm, m, q, K, J,
                                       r_minus, r_plus, r_pp, P5, P5p,
                                       real_roots, R_U, E_U,
                                       phi_of_lambda_quadrature, setup_fonts)

setup_fonts()
mpl.rcParams.update({"font.size": 11.4, "axes.linewidth": 1.0, "figure.dpi": 150,
                      "font.family": "EB Garamond"})
cmap = plt.get_cmap("viridis")


def integ(E, r0, rdot0, lam_max, event=None, max_step=0.006, n=6000):
    def rhs(lam, y):
        return [y[1], 0.5*P5p(y[0], E)]
    kw = {"events": event} if event is not None else {}
    sol = solve_ivp(rhs, [0, lam_max], [r0, rdot0], max_step=max_step, rtol=1e-12,
                     atol=1e-14, dense_output=True, **kw)
    t_end = sol.t_events[0][0] if (event is not None and len(sol.t_events[0])) else sol.t[-1]
    lam = np.linspace(0, t_end, n)
    y = sol.sol(lam)
    return lam, y[0]


def draw_horizons(ax, r_lim):
    th = np.linspace(0, 2*np.pi, 300)
    ax.plot(r_pp*np.cos(th), r_pp*np.sin(th), color="0.45", ls="-.", lw=1.0, zorder=1)
    ax.plot(r_plus*np.cos(th), r_plus*np.sin(th), color="0.45", ls="--", lw=0.9, zorder=1)
    ax.plot(r_minus*np.cos(th), r_minus*np.sin(th), color="0.45", ls=":", lw=0.9, zorder=1)
    ax.set_aspect("equal")
    ax.set_xlim(-r_lim, r_lim); ax.set_ylim(-r_lim, r_lim)
    ax.set_xlabel("x"); ax.set_ylabel("y")


fig, axes = plt.subplots(2, 2, figsize=(12.6, 12.6))
r_far = 0.97*r_pp

# ---------------- OFK: dispersion, 4 energias -------------------------
axOFK = axes[0, 0]
E_list_disp = [0.70, 0.78, 0.83, 0.86]
colors = [cmap(t) for t in np.linspace(0.05, 0.85, len(E_list_disp))]
for E_, col in zip(E_list_disp, colors):
    rts = real_roots(E_)
    e1 = rts[-1]
    lam_h, r_h = integ(E_, e1, 0.0, 40.0, event=(lambda lam, y: y[0]-r_far))
    lam_full = np.concatenate([-lam_h[::-1], lam_h[1:]])
    r_full = np.concatenate([r_h[::-1], r_h[1:]])
    phi_full, _ = phi_of_lambda_quadrature(lam_full, lam0=lam_full[0])
    x, y = r_full*np.cos(phi_full), r_full*np.sin(phi_full)
    axOFK.plot(x, y, color=col, lw=1.5, label=rf"$E={E_:.2f}$")
draw_horizons(axOFK, 1.05*r_pp)
axOFK.set_title("OFK-análogo: dispersión (rama exterior)", fontsize=13)
axOFK.legend(fontsize=8.6, loc="upper right", framealpha=0.9)

# ---------------- OSK: primer tramo infalling de la rama rebote -------
axOSK = axes[0, 1]
for E_, col in zip(E_list_disp, colors):
    rts = real_roots(E_)
    r_lo, r_hi = rts[0], rts[1]
    lam_h, r_h = integ(E_, r_hi, 0.0, 40.0, event=(lambda lam, y: y[0]-(r_lo+1e-4)))
    lam_full = -lam_h  # cayendo desde lambda=0 en r_hi hacia r_+ y mas alla
    phi_full, _ = phi_of_lambda_quadrature(lam_full, lam0=lam_full[0])
    x, y = r_h*np.cos(phi_full[::-1]), r_h*np.sin(phi_full[::-1])
    axOSK.plot(x, y, color=col, lw=1.5, label=rf"$E={E_:.2f}$")
draw_horizons(axOSK, 1.15*real_roots(E_list_disp[-1])[1])
axOSK.set_title("OSK-análogo: primer tramo infalling (rama rebote)", fontsize=13)
axOSK.legend(fontsize=8.6, loc="upper right", framealpha=0.9)

# ---------------- COFK: aproximacion a r_U desde AFUERA ----------------
axCOFK = axes[1, 0]
eps_list = [1e-4, 1e-6, 1e-8, 1e-10]
colorsC = [cmap(t) for t in np.linspace(0.05, 0.85, len(eps_list))]
for eps_, col in zip(eps_list, colorsC):
    E_ = E_U*(1-eps_)
    rts = real_roots(E_)
    close = rts[rts > r_plus]
    r_out = close[1]
    lam_h, r_h = integ(E_, r_out, 0.0, 200.0, event=(lambda lam, y: y[0]-r_far), n=8000)
    phi_h, _ = phi_of_lambda_quadrature(lam_h)
    x, y = r_h*np.cos(phi_h), r_h*np.sin(phi_h)
    axCOFK.plot(x, y, color=col, lw=1.1, label=rf"$\varepsilon=10^{{{int(np.log10(eps_))}}}$")
circ = np.linspace(0, 2*np.pi, 200)
axCOFK.plot(R_U*np.cos(circ), R_U*np.sin(circ), color="0.4", lw=1.0, ls=":")
axCOFK.set_aspect("equal")
lim = 1.15*max(4.0, R_U*1.3)
axCOFK.set_xlim(-lim, lim); axCOFK.set_ylim(-lim, lim)
axCOFK.set_xlabel("x"); axCOFK.set_ylabel("y")
axCOFK.set_title(r"COFK-análogo: aproximación a $r_U$ desde AFUERA", fontsize=13)
axCOFK.legend(fontsize=8.6, loc="upper right", framealpha=0.9)

# ---------------- COSK: aproximacion a r_U desde ADENTRO ---------------
axCOSK = axes[1, 1]
for eps_, col in zip(eps_list, colorsC):
    E_ = E_U*(1-eps_)
    rts = real_roots(E_)
    close = rts[rts > r_plus]
    r_in = close[0]
    lam_h, r_h = integ(E_, r_in, 0.0, 25.0, max_step=0.003, n=8000)
    phi_h, _ = phi_of_lambda_quadrature(lam_h)
    x, y = r_h*np.cos(phi_h), r_h*np.sin(phi_h)
    axCOSK.plot(x, y, color=col, lw=0.9, label=rf"$\varepsilon=10^{{{int(np.log10(eps_))}}}$")
axCOSK.plot(R_U*np.cos(circ), R_U*np.sin(circ), color="0.4", lw=1.0, ls=":")
axCOSK.set_aspect("equal")
lim2 = 1.1*R_U
axCOSK.set_xlim(-lim2, lim2); axCOSK.set_ylim(-lim2, lim2)
axCOSK.set_xlabel("x"); axCOSK.set_ylabel("y")
axCOSK.set_title(r"COSK-análogo: aproximación a $r_U$ desde ADENTRO", fontsize=13)
axCOSK.legend(fontsize=8.0, loc="upper right", framealpha=0.9)

fig.suptitle(
    r"Correspondencia con las órbitas fotónicas OFK/OSK/COFK/COSK (Sección 7.2, límite $m\to0$)"
    "\n" rf"$M={M},\ Q={Q},\ \gamma={gam},\ m={m},\ q={q},\ K={K:.0f},\ J={J:.0f}$   "
    rf"($E_U={E_U:.4f}$, $r_U={R_U:.4f}$)", fontsize=13.6)
fig.tight_layout(rect=[0, 0, 1, 0.94])

out_png = "/home/claude/tesina/plots/orbitas_generales_ofk_osk_cofk_cosk.png"
out_pdf = "/home/claude/tesina/plots/orbitas_generales_ofk_osk_cofk_cosk.pdf"
os.makedirs("/home/claude/tesina/plots", exist_ok=True)
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
