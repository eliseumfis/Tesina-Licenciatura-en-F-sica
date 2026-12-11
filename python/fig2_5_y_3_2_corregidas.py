#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figuras 2.5 y 3.2 corregidas (revision dic-2026).

Fig. 2.5  Horizontes r_-, r_+, r_++ en funcion de (a) gamma con Q=0.8 y (b) Q con gamma=0.05 (M=1).
          Cambios respecto de xtremeg/xtremeQ_maquilleitor.pdf:
            - las curvas se cortan en el punto de fusion (mas alla, el par de raices es complejo);
            - rotulos (a)/(b), sin titulos internos, r_++ visible en todo el panel (b).
Fig. 3.2  Potencial polar Theta(theta) = K^2 - csc^2(theta) (J + q Qm cos theta)^2, K=4, J=3.
          Cambios respecto de pot_polar_maquilleitor.pdf:
            - la curva neutra usa los MISMOS K=4, J=3 (banda 48.6-131.4 grados), no K=J;
            - el caso ecuatorial K=|J| se muestra aparte, como caso particular.

Uso:    python fig2_5_y_3_2_corregidas.py
Salida: graficos/horizontes_gamma_Q_corregida.{pdf,png}, graficos/pot_polar_corregida.{pdf,png}
"""
import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from scipy.optimize import brentq, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(os.path.dirname(HERE), "gráficos")
os.makedirs(OUT_DIR, exist_ok=True)

for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
    p = os.path.join(HERE, "fonts", f)
    if os.path.exists(p):
        fm.fontManager.addfont(p)
mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12,
                     "axes.linewidth": 0.9, "figure.dpi": 150})

C_M, C_P, C_PP = "#2e8b3a", "#c8202b", "#1f4fbf"   # r_- verde, r_+ rojo, r_++ azul


def horizontes(M, Q, g):
    """Raices reales positivas de r^2 B(r) = -g r^3 + r^2 - 2 M r + Q^2, ordenadas."""
    ro = np.roots([-g, 1.0, -2*M, Q**2])
    re = np.sort(ro[np.abs(ro.imag) < 1e-7].real)
    return re[re > 0]


def disc(M, Q, g):
    """Discriminante de la cubica -g r^3 + r^2 - 2Mr + Q^2 (cero <=> raiz doble)."""
    a, b, c, d = -g, 1.0, -2*M, Q**2
    return 18*a*b*c*d - 4*b**3*d + b**2*c**2 - 4*a*c**3 - 27*a**2*d**2


# ======================= Fig. 2.5 =======================
M = 1.0
Q0, g0 = 0.8, 0.05

# (a) gamma critico con Q=0.8: fusion r_+ = r_++
g_c = brentq(lambda g: disc(M, Q0, g), 0.05, 0.2, xtol=1e-15)
r_dp = horizontes(M, Q0, g_c - 1e-9)[1:].mean()
# (b) Q critico con gamma=0.05: fusion r_- = r_+
Q_c = brentq(lambda Q: disc(M, Q, g0), 0.9, 1.15, xtol=1e-15)
r_dm = horizontes(M, Q_c - 1e-9, g0)[:2].mean()
print(f"gamma_2+ = {g_c:.6f}, r_d+ = {r_dp:.5f};  Q_c = {Q_c:.6f}, r_d- = {r_dm:.5f}")
print("horizontes por defecto:", horizontes(M, Q0, g0))

# rejilla que se acerca al punto critico como raiz cuadrada (donde las curvas tienen tangente vertical)
s = np.linspace(0, 1, 1500)
g_in = g_c * (1 - (1 - s)**2)[1:]            # (0, g_c]
g_in = np.clip(g_in, 2e-3, g_c*(1 - 1e-12))
g_out = np.linspace(g_c, 0.16, 200)[1:]
Q_in = np.clip(Q_c * (1 - (1 - s)**2), 1e-4, Q_c*(1 - 1e-12))
Q_out = np.linspace(Q_c, 1.15, 200)[1:]

ra = np.array([horizontes(M, Q0, g) for g in g_in])          # 3 raices
ra_out = np.array([horizontes(M, Q0, g)[0] for g in g_out])  # sobrevive r_-
rb = np.array([horizontes(M, Q, g0) for Q in Q_in])
rb_out = np.array([horizontes(M, Q, g0)[-1] for Q in Q_out]) # sobrevive r_++

fig, axs = plt.subplots(1, 2, figsize=(10.0, 4.0))
YMAX = 20.0

ax = axs[0]
ax.axvspan(g_c, 0.16, color="0.92", lw=0)
ax.plot(g_in, ra[:, 0], color=C_M, lw=1.8, label=r"$r_-$")
ax.plot(g_out, ra_out, color=C_M, lw=1.8)
ax.plot(g_in, ra[:, 1], color=C_P, lw=1.8, label=r"$r_+$")
ax.plot(g_in, ra[:, 2], color=C_PP, lw=1.8, label=r"$r_{++}$")
ax.axvline(g_c, color="0.35", ls="--", lw=0.9)
ax.plot([g_c], [r_dp], "o", ms=6, mfc="white", mec="k", mew=1.2, zorder=5)
for r in horizontes(M, Q0, g0):
    ax.plot([g0], [r], "o", ms=4.5, color="k", zorder=5)
ax.text(g_c + 0.0012, r_dp + 0.9, r"$r_d^{+}\simeq%.2f$" % r_dp, fontsize=10.5)
ax.text(g_c - 0.0015, YMAX*0.97, r"$\gamma_2^{+}\simeq%.4f$" % g_c, fontsize=10.5, va="top", ha="right")
ax.text(0.1487, 12.0, "solo\n" + r"$r_-$", fontsize=10.5, ha="center", color="0.3")
ax.set_xlim(0, 0.16); ax.set_ylim(0, YMAX)
ax.set_xlabel(r"$\gamma$"); ax.set_ylabel(r"$r/M$")
ax.text(0.02, 0.97, "(a)", transform=ax.transAxes, va="top", fontsize=13)
ax.text(0.09, 0.97, r"$Q=0.8$", transform=ax.transAxes, va="top", fontsize=11)
ax.legend(loc="center left", bbox_to_anchor=(0.03, 0.62), frameon=False, fontsize=11)

ax = axs[1]
ax.axvspan(Q_c, 1.15, color="0.92", lw=0)
ax.plot(Q_in, rb[:, 0], color=C_M, lw=1.8)
ax.plot(Q_in, rb[:, 1], color=C_P, lw=1.8)
ax.plot(Q_in, rb[:, 2], color=C_PP, lw=1.8)
ax.plot(Q_out, rb_out, color=C_PP, lw=1.8)
ax.axvline(Q_c, color="0.35", ls="--", lw=0.9)
ax.plot([Q_c], [r_dm], "o", ms=6, mfc="white", mec="k", mew=1.2, zorder=5)
for r in horizontes(M, Q0, g0):
    ax.plot([Q0], [r], "o", ms=4.5, color="k", zorder=5)
ax.annotate(r"$r_d^{-}\simeq%.2f$" % r_dm, xy=(Q_c, r_dm), xytext=(Q_c - 0.33, r_dm + 4.0),
            arrowprops=dict(arrowstyle="-", color="0.3", lw=0.7), fontsize=11)
ax.text(Q_c - 0.008, YMAX*0.83, r"$Q\simeq%.4f$" % Q_c, fontsize=10.5, va="top", ha="right")
ax.text(1.09, 9.5, "solo\n" + r"$r_{++}$", fontsize=10.5, ha="center", color="0.3")
ax.text(0.30, 15.2, r"$r_{++}$", color=C_PP, fontsize=11)
ax.text(0.30, 3.3, r"$r_+$", color=C_P, fontsize=11)
ax.text(0.30, 0.9, r"$r_-$", color=C_M, fontsize=11)
ax.set_xlim(0, 1.15); ax.set_ylim(0, YMAX)
ax.set_xlabel(r"$Q$"); ax.set_ylabel(r"$r/M$")
ax.text(0.02, 0.97, "(a)".replace("a", "b"), transform=ax.transAxes, va="top", fontsize=13)
ax.text(0.10, 0.97, r"$\gamma=0.05$", transform=ax.transAxes, va="top", fontsize=11)

fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT_DIR, f"horizontes_gamma_Q_corregida.{ext}"), bbox_inches="tight")
plt.close(fig)

# ======================= Fig. 3.2 =======================
q, Qm, K, J = 0.5, 0.64, 4.0, 3.0
th = np.linspace(1e-3, np.pi - 1e-3, 4000)
deg = np.degrees(th)
Th_q = K**2 - (J + q*Qm*np.cos(th))**2 / np.sin(th)**2
Th_0 = K**2 - J**2 / np.sin(th)**2
Th_eq = -J**2 / np.tan(th)**2                                # caso particular q=0, K=|J|


def bordes(f):
    a = brentq(f, 1e-3, np.pi/2 + 0.3)
    b = brentq(f, np.pi/2 - 0.3, np.pi - 1e-3)
    return np.degrees(a), np.degrees(b)


fq = lambda t: K**2 - (J + q*Qm*np.cos(t))**2/np.sin(t)**2
f0 = lambda t: K**2 - J**2/np.sin(t)**2
bq, b0 = bordes(fq), bordes(f0)
Jc2 = K**2 + q**2*Qm**2
xi0 = -q*Qm*J/Jc2
tmax = minimize_scalar(lambda t: -fq(t), bounds=(1.2, 1.9), method="bounded").x
print("banda cargada", bq, " banda neutra", b0, " centro cos=", xi0, np.degrees(np.arccos(xi0)),
      " max Theta en", np.degrees(tmax))

fig, ax = plt.subplots(figsize=(7.2, 4.2))
ax.axhline(0, color="k", lw=0.8)
ax.axvline(90, color="0.6", lw=0.7, ls=":")
ax.plot(deg, Th_q, color=C_PP, lw=2.0, label=r"$q=0.5,\ Q_m=0.64,\ K=4,\ J=3$")
ax.plot(deg, Th_0, color=C_P, lw=1.6, label=r"$q=0,\ K=4,\ J=3$")
ax.plot(deg, Th_eq, color="0.45", lw=1.2, ls="--", label=r"$q=0,\ K=|J|=3$:  $-J^2\cot^2\theta$")
# bandas permitidas, dibujadas como barras bajo el eje
for (a, b), c, y in ((bq, C_PP, -1.2), (b0, C_P, -3.0)):
    ax.plot([a, b], [y, y], color=c, lw=3.0, solid_capstyle="butt", alpha=0.85)
    ax.plot([a, a], [y, 0], color=c, lw=0.7, ls=":")
    ax.plot([b, b], [y, 0], color=c, lw=0.7, ls=":")
    ax.plot([a, b], [0, 0], "o", ms=4.5, color=c, zorder=5)
ax.text(92, -1.25 - 0.45, r"$\theta\in[%.1f^\circ,\ %.1f^\circ]$" % bq, color=C_PP, va="top", ha="center", fontsize=10.5)
ax.text(92, -3.05 - 0.45, r"$\theta\in[%.1f^\circ,\ %.1f^\circ]$" % b0, color=C_P, va="top", ha="center", fontsize=10.5)
ax.set_xlim(30, 150); ax.set_ylim(-10, 10)
ax.set_xticks([30, 45, 60, 75, 90, 105, 120, 135, 150])
ax.set_xlabel(r"$\theta$ (grados)"); ax.set_ylabel(r"$\Theta(\theta)=r^4\dot\theta^{\,2}$")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.0), frameon=False, fontsize=10.5, ncol=1)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT_DIR, f"pot_polar_corregida.{ext}"), bbox_inches="tight")
plt.close(fig)
print("listo")
