#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura (c): las 4 trayectorias proyectadas (x,y)=(r cos(phi), r sin(phi))
en el plano ecuatorial efectivo (proyeccion; la trayectoria fisica real
vive sobre el cono de Poincare, ver figura (d)), con phi(lambda) obtenido
por cuadratura acumulada de dphi/dlambda (robusto para lambda-rangos
largos -- evita el problema de rama de tan(psi/2) cada pi de la forma
cerrada 6.14). Recorridos largos para que se vean varias vueltas,
especialmente en el caso marginal (varias vueltas cerca de r_U antes de
escapar/caer) y en captura/rebote (varios ciclos).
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
mpl.rcParams.update({"font.size": 11.6, "figure.dpi": 150, "font.family": "EB Garamond"})


def integrate_case(E, r0, rdot0, lam_max, event=None, max_step=0.008, n=9000):
    def rhs(lam, y):
        return [y[1], 0.5*P5p(y[0], E)]
    kw = {}
    if event is not None:
        kw["events"] = event
    sol = solve_ivp(rhs, [0, lam_max], [r0, rdot0], max_step=max_step, rtol=1e-12,
                     atol=1e-14, dense_output=True, **kw)
    t_end = sol.t_events[0][0] if (event is not None and len(sol.t_events[0])) else sol.t[-1]
    lam = np.linspace(0, t_end, n)
    y = sol.sol(lam)
    return lam, y[0]


def draw_horizons(ax, r_lim):
    th = np.linspace(0, 2*np.pi, 300)
    ax.plot(r_plus*np.cos(th), r_plus*np.sin(th), color="0.5", ls="--", lw=0.9, zorder=1)
    ax.plot(r_pp*np.cos(th), r_pp*np.sin(th), color="0.5", ls="-.", lw=0.9, zorder=1)
    ax.set_aspect("equal")
    ax.set_xlim(-r_lim, r_lim); ax.set_ylim(-r_lim, r_lim)


fig, axes = plt.subplots(2, 2, figsize=(12.0, 12.0))

# (a) rebote/ligada
E_a = 0.80
roots_a = real_roots(E_a)
lam_a, r_a = integrate_case(E_a, roots_a[0], 0.0, 60.0)
phi_a, _ = phi_of_lambda_quadrature(lam_a)
x_a, y_a = r_a*np.cos(phi_a), r_a*np.sin(phi_a)
ax = axes[0, 0]
ax.plot(x_a, y_a, color="#1f77b4", lw=0.85)
draw_horizons(ax, 1.15*roots_a[1])
ax.set_title(rf"(a) Rebote/ligada ($E={E_a}$)" "\n" r"varios ciclos radiales + precesión",
             fontsize=11.8)

# (b) dispersion/flyby
r_ret = roots_a[2]
r_far = 0.97*r_pp
lam_half, r_half = integrate_case(E_a, r_ret, 0.0, 40.0, event=(lambda lam, y: y[0]-r_far), n=6000)
lam_b = np.concatenate([-lam_half[::-1], lam_half[1:]])
r_b = np.concatenate([r_half[::-1], r_half[1:]])
phi_b, _ = phi_of_lambda_quadrature(lam_b, lam0=lam_b[0])
x_b, y_b = r_b*np.cos(phi_b), r_b*np.sin(phi_b)
ax = axes[0, 1]
ax.plot(x_b, y_b, color="#9467bd", lw=1.0)
draw_horizons(ax, 1.05*r_pp)
ax.set_title(rf"(b) Dispersión/flyby ($E={E_a}$, rama exterior)" "\n"
             r"llega desde $r_{++}$, rebota en $e_1$, regresa", fontsize=11.8)

# (c) marginal/critica: espiral logaritmica cerca de r_U, varias vueltas
eps = 1e-9
E_c = E_U*(1-eps)
roots_c = real_roots(E_c)
close = roots_c[roots_c > r_plus]
r_in_c = close[0]
lam_c, r_c = integrate_case(E_c, r_in_c, 0.0, 25.0, max_step=0.003, n=12000)
phi_c, _ = phi_of_lambda_quadrature(lam_c)
x_c, y_c = r_c*np.cos(phi_c), r_c*np.sin(phi_c)
ax = axes[1, 0]
ax.plot(x_c, y_c, color="#d62728", lw=0.55)
circ = np.linspace(0, 2*np.pi, 200)
ax.plot(R_U*np.cos(circ), R_U*np.sin(circ), color="0.55", lw=0.9, ls=":")
draw_horizons(ax, 1.15*roots_c[roots_c>r_plus][0] if False else 3.6)
ax.set_title(rf"(c) Marginal/crítica ($E\approx E_U={E_U:.4f}$)" "\n"
             r"espiral con varias vueltas cerca de $r_U$ (punteado)", fontsize=11.8)

# (d) captura
E_d = 0.96
r0_d = r_plus*1.0005
rdot0_d = np.sqrt(P5(r0_d, E_d))
lam_d, r_d = integrate_case(E_d, r0_d, rdot0_d, 200.0,
                             event=(lambda lam, y: y[0]-r_pp*0.999), n=9000)
phi_d, _ = phi_of_lambda_quadrature(lam_d)
x_d, y_d = r_d*np.cos(phi_d), r_d*np.sin(phi_d)
ax = axes[1, 1]
ax.plot(x_d, y_d, color="#2ca02c", lw=0.85)
draw_horizons(ax, 1.05*r_pp)
ax.set_title(rf"(d) Captura ($E={E_d}$)" "\n" r"cruce $r_+\to r_{++}$ con precesión",
             fontsize=11.8)

for ax in axes.flat:
    ax.set_xlabel("x"); ax.set_ylabel("y")

fig.suptitle(
    r"Trayectorias proyectadas $(x,y)=(r\cos\varphi,r\sin\varphi)$ — $\varphi(\lambda)$"
    " por cuadratura acumulada"
    "\n" rf"($M={M},Q={Q},\gamma={gam},m={m},q={q},K={K:.0f},J={J:.0f}$)", fontsize=14.2, y=1.005)
fig.tight_layout(rect=[0, 0, 1, 0.965])

out_png = "/home/claude/tesina/plots/orbitas_generales_trayectorias_xy.png"
out_pdf = "/home/claude/tesina/plots/orbitas_generales_trayectorias_xy.pdf"
os.makedirs("/home/claude/tesina/plots", exist_ok=True)
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
