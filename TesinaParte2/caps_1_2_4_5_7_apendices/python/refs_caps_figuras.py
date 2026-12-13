# -*- coding: utf-8 -*-
"""Figuras de refs_caps_1_2_4_5_7_apendices.tex:
  cap5_cono_desarrollado  orbita de la Fig. 4.2 sobre el cono y desarrollada en el plano
  cap7_ergoesfera         V+ < 0 con qQe < 0: ergoesfera generalizada
  cap7_mareas             fuerzas de marea en caida radial, cambios de signo por Q y gamma
Uso (desde la raiz del repositorio):
    python TesinaParte2/caps_1_2_4_5_7_apendices/python/refs_caps_figuras.py
"""
import pathlib
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from refs_caps_comun import (B, DEF, FIG42, GRAFICOS, horizontes, P5, periodo_radial_mino,
                             registrar_fuentes, turning_points, Vmas)

registrar_fuentes()
GRAFICOS.mkdir(parents=True, exist_ok=True)


def guardar(fig, nombre):
    for ext in ("pdf", "png"):
        fig.savefig(GRAFICOS / f"{nombre}.{ext}", bbox_inches="tight")
    print("escrita", nombre)


# ---------------------------------------------------------------------------
# 1. Cono desarrollado
p = dict(FIG42)
q, Qm, Qe, K, E = p["q"], p["Qm"], p["Qe"], p["K"], p["E"]
Jcal = np.hypot(K, q * Qm)
sth, cth = K / Jcal, -q * Qm / Jcal
rp, ra = turning_points(p, E, K, 15.0, 40.0)[:2]
Lr = periodo_radial_mino(p, E, K, rp, ra)

# r(lambda) integrando d^2r/dlambda^2 = P5'(r)/2 desde el periastro
def dP5(r, h=1e-6):
    return (P5(r + h, p, E, K) - P5(r - h, p, E, K)) / (2 * h)

nper = 4
lam = np.linspace(0, nper * Lr, 6000)
sol = solve_ivp(lambda s, y: [y[1], dP5(y[0]) / 2], [0, lam[-1]], [rp, 0.0], t_eval=lam,
                rtol=1e-11, atol=1e-11)
r = sol.y[0]
psi = Jcal * lam               # azimut alrededor de Jcal (sec. 5.3)
psit = K * lam                 # angulo en el plano desarrollado, psi~ = psi sin(theta_c)
peri = np.arange(nper + 1) * Lr

fig = plt.figure(figsize=(11.2, 5.0))
ax = fig.add_subplot(1, 2, 1, projection="3d")
# cono (marco con z || Jcal)
rr, pp = np.meshgrid(np.linspace(0, 31, 30), np.linspace(0, 2 * np.pi, 80))
ax.plot_surface(rr * sth * np.cos(pp), rr * sth * np.sin(pp), rr * cth, color="0.8", alpha=0.25,
                linewidth=0, shade=False)
x, y, z = r * sth * np.cos(psi), r * sth * np.sin(psi), r * cth
ax.plot(x, y, z, color="C0", lw=1.0)
ip = [np.argmin(np.abs(lam - s)) for s in peri]
ax.scatter(x[ip], y[ip], z[ip], color="C3", s=14, depthshade=False)
# generatriz del corte (psi = 0)
ax.plot([0, 31 * sth], [0, 0], [0, 31 * cth], color="k", lw=1.2, ls="--")
ax.plot([0, 0], [0, 0], [0, 16], color="k", lw=1.0)
ax.text(0, 0, 17, r"$\vec{\mathcal{J}}$")
ax.scatter([0], [0], [0], color="k", s=25)
ax.set_box_aspect((1, 1, 0.55))
ax.set_xlabel(r"$x$"); ax.set_ylabel(r"$y$"); ax.set_zlabel(r"$z$")
ax.grid(False)
ax.xaxis.pane.fill = ax.yaxis.pane.fill = ax.zaxis.pane.fill = False
ax.view_init(elev=24, azim=-60)
ax.set_title(r"(a) Órbita sobre el cono, $\theta_c=%.1f^\circ$" % np.degrees(np.arccos(cth)))

ax2 = fig.add_subplot(1, 2, 2)
X, Y = r * np.cos(psit), r * np.sin(psit)
# hoja del cono desarrollado: sector de angulo 2 pi sin(theta_c); la brecha es el resto
R0 = 31
ang_hoja = 2 * np.pi * sth
t = np.linspace(ang_hoja, 2 * np.pi, 100)
ax2.fill(np.r_[0, R0 * np.cos(t), 0], np.r_[0, R0 * np.sin(t), 0], color="0.85", zorder=0,
         label=r"brecha $2\pi(1-\sin\theta_c)=%.1f^\circ$" % np.degrees(2 * np.pi * (1 - sth)))
for a_ in (0, ang_hoja):
    ax2.plot([0, R0 * np.cos(a_)], [0, R0 * np.sin(a_)], color="k", lw=1.2, ls="--")
ax2.plot(X, Y, color="C0", lw=1.0)
ax2.scatter(X[ip], Y[ip], color="C3", s=14, zorder=3, label="periastros")
for k, i in enumerate(ip[:4]):
    ax2.annotate(str(k), (X[i], Y[i]), textcoords="offset points", xytext=(4, 4), fontsize=9)
for rad, ls in ((rp, ":"), (ra, ":")):
    tt = np.linspace(0, 2 * np.pi, 200)
    ax2.plot(rad * np.cos(tt), rad * np.sin(tt), color="0.5", lw=0.7, ls=ls)
ax2.scatter([0], [0], color="k", s=25)
ax2.set_aspect("equal")
ax2.set_xlim(-32, 32); ax2.set_ylim(-32, 32)
ax2.set_xlabel(r"$r\cos\tilde\psi$"); ax2.set_ylabel(r"$r\sin\tilde\psi$")
ax2.set_title(r"(b) Cono desarrollado: $\tilde\psi=\psi\sin\theta_c$, $d\tilde\psi/d\lambda=K$")
ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False)
fig.tight_layout()
guardar(fig, "cap5_cono_desarrollado")
plt.close(fig)

# ---------------------------------------------------------------------------
# 2. Ergoesfera generalizada (parametros por defecto, K = 0)
pd = dict(DEF)
rm, rpl, rpp = horizontes(pd["M"], pd["Q"], pd["gam"])
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
rs = np.linspace(rpl * (1 + 1e-6), rpp * (1 - 1e-6), 3000)
for qv, c in [(0.0, "k"), (-1.0, "C0"), (-2.0, "C1"), (-4.0, "C3")]:
    v = Vmas(rs, dict(pd, q=qv))
    a1.plot(rs, v, color=c, lw=1.4, label=r"$q=%g$" % qv)
    a1.fill_between(rs, v, 0, where=v < 0, color=c, alpha=0.18, lw=0)
a1.axhline(0, color="0.4", lw=0.8)
for rad, lab in ((rpl, r"$r_+$"), (rpp, r"$r_{++}$")):
    a1.axvline(rad, color="0.5", ls="--", lw=0.8)
    a1.text(rad + 0.25, 0.88, lab, ha="left", va="top")
a1.set_xlim(1.5, 18.5); a1.set_ylim(-1.2, 1.0)
a1.set_xlabel(r"$r$"); a1.set_ylabel(r"$V_+(r)$ con $K=0$")
a1.set_title(r"(a) $V_+=qQ_e/r+\sqrt{B}$: baja de cero junto a $r_+$ si $qQ_e<0$")
a1.legend(frameon=False, loc="lower right")

qq = np.linspace(-14, 0, 400)
RR = np.linspace(rpl * (1 + 1e-6), rpp * (1 - 1e-6), 500)
QQ, RRm = np.meshgrid(qq, RR, indexing="ij")
V0 = QQ * pd["Qe"] / RRm + np.sqrt(np.clip(B(RRm, pd["M"], pd["Q"], pd["gam"]), 0, None))
V4 = QQ * pd["Qe"] / RRm + np.sqrt(np.clip(B(RRm, pd["M"], pd["Q"], pd["gam"]), 0, None) * (1 + 16 / RRm**2))
im = a2.contourf(RR, qq, V0, levels=np.linspace(-3, 1, 41), cmap="RdBu", extend="both")
a2.contour(RR, qq, V0, levels=[0], colors="k", linewidths=1.5)
a2.contour(RR, qq, V4, levels=[0], colors="k", linewidths=1.0, linestyles="--")
a2.plot([], [], color="k", lw=1.5, label=r"$V_+=0$, $K=0$")
a2.plot([], [], color="k", lw=1.0, ls="--", label=r"$V_+=0$, $K=4$")
a2.axhline(-np.sqrt(34.2892) / pd["Qe"], color="0.3", lw=0.8, ls=":")
a2.text(2.0, -np.sqrt(34.2892) / pd["Qe"] + 0.2, r"$|q|Q_e=\max\,r\sqrt{B}$", fontsize=9)
a2.set_xlabel(r"$r$"); a2.set_ylabel(r"$q$")
a2.set_title(r"(b) Ergorregión $\{V_+<0\}$ entre $r_+$ y $r_{++}$")
cb = fig.colorbar(im, ax=a2, pad=0.02)
cb.set_label(r"$V_+(r)$, $K=0$")
a2.legend(loc="upper right", framealpha=0.9)
fig.tight_layout()
guardar(fig, "cap7_ergoesfera")
plt.close(fig)

# ---------------------------------------------------------------------------
# 3. Fuerzas de marea (particula neutra; escaladas por r^3)
fig, (b1, b2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
r = np.linspace(0.2, 25, 3000)
for Qv, c in [(0.0, "k"), (0.4, "C0"), (0.8, "C3")]:
    b1.plot(r, 2 - 3 * Qv**2 / r, color=c, lw=1.4, label=r"$Q=%g$" % Qv)
    if Qv:
        b1.plot(1.5 * Qv**2, 0, "o", color=c, ms=4)
b1.axhline(0, color="0.4", lw=0.8)
b1.set_xscale("log"); b1.set_ylim(-4, 2.6)
b1.set_xlabel(r"$r$"); b1.set_ylabel(r"$r^3 A_r=r^3(-B''/2)=2M-3Q^2/r$")
b1.set_title(r"(a) Radial: no depende de $\gamma$; cero en $r=3Q^2/2M$")
b1.text(3.0, 2.25, "estiramiento", fontsize=10); b1.text(3.0, -0.45, "compresión", fontsize=10)
b1.legend(frameon=False, loc="lower right")
for (Qv, gv), c, ls in [((0.8, 0.05), "C3", "-"), ((0.8, 0.0), "C3", "--"), ((0.0, 0.05), "k", "-"),
                        ((0.0, 0.0), "k", "--"), ((0.8, 0.001), "C0", "-")]:
    yv = -1 + Qv**2 / r + gv * r**2 / 2
    b2.plot(r, yv, color=c, ls=ls, lw=1.3, label=r"$Q=%g,\ \gamma=%g$" % (Qv, gv))
    ro = np.roots([gv, 0, -2, 2 * Qv**2]) if gv else (np.array([Qv**2]) if Qv else np.array([]))
    for x0 in np.real(ro[(np.abs(np.imag(ro)) < 1e-12) & (np.real(ro) > 0)]) if len(ro) else []:
        if 0.2 < x0 < 25:
            b2.plot(x0, 0, "o", color=c, ms=4)
b2.axhline(0, color="0.4", lw=0.8)
for rad in (rpl, rpp):
    b2.axvline(rad, color="0.5", ls=":", lw=0.8)
b2.set_xscale("log"); b2.set_ylim(-1.5, 2.5)
b2.set_xlabel(r"$r$"); b2.set_ylabel(r"$r^3 A_\perp=r^3(-B'/2r)=-M+Q^2/r+\gamma r^2/2$")
b2.set_title(r"(b) Transversal: $Q$ y $\gamma$ la vuelven estiramiento")
b2.legend(frameon=False, loc="upper center", fontsize=9)
fig.tight_layout()
guardar(fig, "cap7_mareas")
plt.close(fig)
