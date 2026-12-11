# -*- coding: utf-8 -*-
"""Figuras y numeros del documento AP1: momento angular del campo carga-monopolo."""
import json
import numpy as np
import comun as C
C.estilo()
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
from scipy import integrate
from verificacion_ap1_util import green_l1, Jfield_curvo, kappa_schw

AZ, RO, VE, GR = "#1f5aa6", "#c0392b", "#2e8b57", "0.45"
res = {}

# ---------------------------------------------------------------- 1.1 densidades en el plano meridiano (plano)
a, q, g = 1.0, 1.0, 1.0
x = np.linspace(-2.6, 2.6, 601); zz = np.linspace(-2.2, 3.0, 601)
X, Z = np.meshgrid(x, zz)
R = np.sqrt(X**2 + Z**2) + 1e-12
dX, dZ = X, Z - a
d3 = (dX**2 + dZ**2) ** 1.5 + 1e-12
Ex, Ez = q * dX / d3, q * dZ / d3
Bx, Bz = g * X / R**3, g * Z / R**3
# E x B tiene solo componente azimutal (fuera del plano): S_phi = Ez Bx - Ex Bz  (en el plano y = 0, phi-hat = y-hat)
Sphi = (Ez * Bx - Ex * Bz) / (4 * np.pi)
# densidad de L_z: (r x (E x B))_z / 4pi = x * S_phi  (rho = |x|) ; con el peso 2 pi rho para integrar en (rho, z)
lz = X * Sphi
fig, axs = plt.subplots(1, 2, figsize=(11, 4.9))
for ax, campo, tit, lab in ((axs[0], Sphi, r"(a) Momento del campo  $(\mathbf{E}\times\mathbf{B})_\varphi/4\pi$", r"$g_\varphi$"),
                            (axs[1], 2 * np.pi * np.abs(X) * lz, r"(b) Densidad de $L_z$ por unidad de $\rho\,dz$:  $2\pi\rho\,\ell_z$", r"$2\pi\rho\,\ell_z$")):
    lim = 2.0
    im = ax.pcolormesh(X, Z, np.clip(campo, -lim, lim), cmap="RdBu_r", norm=SymLogNorm(1e-2, vmin=-lim, vmax=lim), shading="auto", rasterized=True)
    ax.streamplot(x, zz, Ex, Ez, color="0.25", density=1.0, linewidth=0.5, arrowsize=0.6)
    ax.plot([0], [a], "o", color=RO, ms=8, zorder=5); ax.plot([0], [0], "s", color=AZ, ms=8, zorder=5)
    ax.text(0.12, a + 0.12, r"$q$", color=RO, fontsize=14); ax.text(0.12, -0.3, r"$g$", color=AZ, fontsize=14)
    ax.set_aspect("equal"); ax.set_xlim(-2.6, 2.6); ax.set_ylim(-2.2, 3.0)
    ax.set_xlabel(r"$x/a$"); ax.set_ylabel(r"$z/a$"); ax.set_title(tit, fontsize=11.5)
    cb = fig.colorbar(im, ax=ax, shrink=0.85); cb.set_label(lab)
fig.tight_layout(); C.guarda(fig, "fig_ap1_densidad"); plt.close(fig)

# ---------------------------------------------------------------- 1.2 L_z dentro de una esfera de radio R (plano)
from verificacion_ap1_util import Lz_bola_analitico, Lz_bola_numerico
Rs = np.linspace(0.01, 8, 800)
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.plot(Rs, -Lz_bola_analitico(Rs, 1.0), color="k", lw=2, label=r"cerrada: $R^2/3a^2$ ($R<a$),  $1-2a/3R$ ($R>a$)")
Rn = np.array([0.3, 0.6, 0.9, 1.2, 1.6, 2.2, 3.0, 4.5, 6.5])
ax.plot(Rn, [-Lz_bola_numerico(r_, 1.0) for r_ in Rn], "o", color=RO, ms=6, label="cuadratura directa 2D")
ax.axhline(1, color=GR, ls="--", lw=1); ax.axvline(1, color=GR, ls=":", lw=1)
ax.text(5.2, 1.03, r"$-L_z\to qg$", color=GR)
ax.text(1.05, 0.08, r"$R=a$", color=GR)
ax.set_xlabel(r"$R/a$"); ax.set_ylabel(r"$-L_z^{\rm campo}(R)\,/\,qg$")
ax.set_title("Momento angular del campo dentro de una esfera de radio R")
ax.legend(loc="lower right", fontsize=10); ax.set_xlim(0, 8); ax.set_ylim(0, 1.1)
fig.tight_layout(); C.guarda(fig, "fig_ap1_LzR"); plt.close(fig)

# ---------------------------------------------------------------- 1.3 perfiles Phi_1(r) en el agujero negro
p = C.DEF
h = C.horizontes(p)
fig, ax = plt.subplots(figsize=(7.2, 4.3))
for r0, col in ((2.5, VE), (5.0, AZ), (10.0, RO)):
    G = green_l1(r0, p)
    r1 = np.linspace(G["rp"] * (1 + 1e-6), r0, 400); r2 = np.linspace(r0, G["rpp"] * (1 - 1e-6), 600)
    ax.plot(r1, G["c1"] * G["sin"].sol(r1)[0], color=col, lw=2)
    ax.plot(r2, G["c2"] * G["sout"].sol(r2)[0], color=col, lw=2, label=fr"$r_0={r0}$")
    rr = np.linspace(0.01, 18, 800)
    ax.plot(rr, p["q"] * np.minimum(rr, r0) / np.maximum(rr, r0) ** 2, color=col, lw=1, ls="--")
for hh, nm in ((h[1], r"$r_+$"), (h[2], r"$r_{++}$")):
    ax.axvline(hh, color=GR, ls=":", lw=1); ax.text(hh + 0.15, 0.185, nm, color=GR)
ax.plot([], [], color="k", ls="--", lw=1, label=r"espacio plano: $q\,r_</r_>^2$")
ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$\Phi_1(r)$")
ax.set_title(r"Modo dipolar $\ell=1$ del potencial de la carga de prueba ($q=0.5$, parámetros por defecto)", fontsize=11.5)
ax.set_xlim(0, 18.5); ax.set_ylim(0, 0.2); ax.legend(fontsize=10)
fig.tight_layout(); C.guarda(fig, "fig_ap1_Phi1"); plt.close(fig)

# ---------------------------------------------------------------- 1.4 fracciones en los horizontes
fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.4))
for ax, (nm, p) in zip(axs, (("Parámetros por defecto", C.DEF), (r"Juego Cap. 8 ($Q=0.3$, $\gamma=0.001$)", C.CAP8))):
    h = C.horizontes(p)
    r0s = np.geomspace(h[1] * 1.002, h[2] * 0.998, 70)
    kp, kc, tot = [], [], []
    for r0 in r0s:
        G = green_l1(r0, p)
        kp.append(G["D_mas"] / (3 * p["q"])); kc.append(-G["D_cos"] / (3 * p["q"]))
    kp, kc = np.array(kp), np.array(kc)
    ax.semilogx(r0s, 1 - kp - kc, color="k", lw=2.2, label=r"campo (bulk): $J_z^{\rm campo}/(-qQ_m)=1-\kappa_+-\kappa_{++}$")
    ax.semilogx(r0s, kp, color=RO, lw=1.8, label=r"$\kappa_+$ (horizonte de eventos)")
    ax.semilogx(r0s, kc, color=AZ, lw=1.8, label=r"$\kappa_{++}$ (horizonte cosmológico)")
    rS = np.geomspace(2.0005, h[2], 300)
    ax.semilogx(rS, kappa_schw(rS), color=RO, lw=1, ls="--", label=r"Schwarzschild exacto ($M=1$)")
    for hh in h[1:]:
        ax.axvline(hh, color=GR, ls=":", lw=1)
    ax.set_xlabel(r"$r_0/M$ (posición de la carga)"); ax.set_ylim(-0.02, 1.02)
    ax.set_title(nm, fontsize=12)
    if p is C.DEF:
        ax.set_ylabel("fracción de $-qQ_m$")
        res["DEF_kappas"] = {f"{r0:.3f}": [float(a_), float(b_)] for r0, a_, b_ in zip(r0s[::7], kp[::7], kc[::7])}
        i = np.argmax(1 - kp - kc); res["DEF_max_bulk"] = [float(r0s[i]), float((1 - kp - kc)[i])]
    else:
        i = np.argmax(1 - kp - kc); res["CAP8_max_bulk"] = [float(r0s[i]), float((1 - kp - kc)[i])]
axs[0].legend(fontsize=8.6, loc="upper center", bbox_to_anchor=(0.5, 0.5))
fig.tight_layout(); C.guarda(fig, "fig_ap1_kappas"); plt.close(fig)

for r0 in (3.0, 6.0, 10.0):
    Ji, Jd, G = Jfield_curvo(r0, C.DEF)
    res[f"DEF_r0_{r0}"] = dict(Jz=Jd, frac=Jd / (-C.DEF["q"] * C.DEF["Qm"]), kp=G["D_mas"] / (3 * C.DEF["q"]),
                                kc=-G["D_cos"] / (3 * C.DEF["q"]))

# ---------------------------------------------------------------- 1.5 geometria del vector de Poincare
from mpl_toolkits.mplot3d import Axes3D  # noqa
fig = plt.figure(figsize=(11, 4.6))
for j, (K, mu, tit) in enumerate(((4.0, 0.32, r"Tesina: $K=4$, $qQ_m=0.32$  ($\theta_c=94.57^\circ$)"),
                                   (1.0, 1.0, r"Ilustrativo: $K=qQ_m$  ($\theta_c=135^\circ$)"))):
    ax = fig.add_subplot(1, 2, j + 1, projection="3d")
    Jm = np.hypot(K, mu); thc = np.arccos(-mu / Jm)
    ph = np.linspace(0, 2 * np.pi, 60); uu = np.linspace(0, 1, 2)
    Pp, Uu = np.meshgrid(ph, uu)
    ax.plot_surface(Uu * np.sin(thc) * np.cos(Pp), Uu * np.sin(thc) * np.sin(Pp), Uu * np.cos(thc), color="0.8", alpha=0.25, lw=0)
    ax.plot(np.sin(thc) * np.cos(ph), np.sin(thc) * np.sin(ph), np.cos(thc) + 0 * ph, color=AZ, lw=2)
    s = 1.0 / Jm * 1.3
    for k_, ph0 in enumerate((0.3, 2.4, 4.4)):
        rh = np.array([np.sin(thc) * np.cos(ph0), np.sin(thc) * np.sin(ph0), np.cos(thc)])
        Lv = np.array([0, 0, Jm]) + mu * rh            # L = J + qQm rhat
        ax.quiver(0, 0, 0, *rh, color=AZ, lw=1.2, arrow_length_ratio=0.08)
        ax.quiver(0, 0, 0, *(Lv * s), color=VE, lw=1.8, arrow_length_ratio=0.08)
        ax.quiver(*(Lv * s), *(-mu * rh * s), color=RO, lw=1.8, arrow_length_ratio=0.25)
    ax.quiver(0, 0, 0, 0, 0, Jm * s, color="k", lw=2.5, arrow_length_ratio=0.1)
    ax.text(0, 0, Jm * s * 1.08, r"$\vec J$", fontsize=14)
    ax.set_box_aspect((1, 1, 1)); lim = 1.25
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim)
    ax.set_axis_off(); ax.view_init(18, -60); ax.set_title(tit, fontsize=11)
fig.text(0.5, 0.06, r"azul: $\hat r$ sobre el cono;  verde: $\vec L$ (mecánico, $\perp\hat r$);  rojo: $\vec L_{\rm campo}=-qQ_m\hat r$;  negro: $\vec J=\vec L+\vec L_{\rm campo}$ fijo",
         ha="center", fontsize=10.5)
C.guarda(fig, "fig_ap1_poincare"); plt.close(fig)

json.dump(res, open(C.os.path.join(C.RES, "ap1.json"), "w"), indent=1)
print(json.dumps(res, indent=1)[:1500])
