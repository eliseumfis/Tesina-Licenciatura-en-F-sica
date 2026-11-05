#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figuras de la idea de rotacion. Estilo de la tesina: texto en EB Garamond, matematica en
mathtext, sin grillas. Las del MCMC requieren haber corrido rot_mcmc.py.

  fig_rot_horizontes   : Delta(r) para varios a y r_-, r_+, r_c vs a  (defaults Q = 0.8, gamma = 0.05)
  fig_rot_ergorregion  : corte meridional de la ergorregion interior y de la cosmologica
  fig_rot_isco         : ISCO/OSCO pro- y retrograda vs a (Cap. 8: Q = 0.3, gamma = 0.001; q = 0, 0.5)
  fig_rot_frecuencias  : nu_phi, nu_r, nu_th (y nu_nod) en Hz para M = 5.4 M_sun, perfiles y vs a
  fig_rot_corner_Kerr, fig_rot_corner_Full : posteriores para GRO J1655-40 (tres QPOs)
  fig_rot_spin_modelos : posterior de a en cada modelo, con Motta et al. 2014
"""
import io
import json
import os
import time
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import rot_modelo as rm
from rot_analitico import a_max

AQUI = os.path.dirname(os.path.abspath(__file__))
for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
    font_manager.fontManager.addfont(os.path.join(AQUI, "..", "..", "python", "fonts", f))
mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12, "axes.grid": False,
                     "axes.titlesize": 13, "legend.frameon": False})
RES = os.path.join(AQUI, "..", "resultados")
FIG = os.path.join(AQUI, "..", "figuras")
os.makedirs(FIG, exist_ok=True)
CMAP = plt.get_cmap("viridis")
ETQ = {"M": r"$M\,[M_\odot]$", "x": r"$r/M$", "a": r"$a/M$", "Q": r"$Q/M$", "k": r"$qQ/M$",
       "G": r"$\gamma M$"}


def guarda(fig, nombre):
    """Renderiza en memoria y escribe con reintentos (en este Windows a veces queda retenido un PNG)."""
    for ext, kw in ((".pdf", {}), (".png", dict(dpi=200))):
        buf = io.BytesIO()
        fig.savefig(buf, format=ext[1:], bbox_inches="tight", **kw)
        for _ in range(20):
            try:
                with open(os.path.normpath(os.path.join(FIG, nombre + ext)), "wb") as fh:
                    fh.write(buf.getvalue())
                break
            except OSError:
                time.sleep(0.5)
        else:
            raise OSError(f"no se pudo escribir {nombre + ext}")
    plt.close(fig)
    print("  ", nombre)


# ------------------------------------------------------------------------------- horizontes
def fig_horizontes():
    Q, G = 0.8, 0.05
    am = a_max(Q, G)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    r = np.linspace(0.05, 20, 4000)
    for i, a in enumerate((0., 0.3, 0.5, am, 0.8)):
        lab = rf"$a = {a:.3f}$" + (r" $= a_{\max}$" if a == am else "")
        ax1.plot(r, rm.Delta(r, a, Q, G), color=CMAP(i/4.5), lw=1.6, ls="--" if a > am else "-", label=lab)
    ax1.axhline(0, color="k", lw=0.6)
    ax1.set_xscale("log"); ax1.set_ylim(-3, 6); ax1.set_xlim(0.05, 20)
    ax1.set_xlabel(r"$r/M$"); ax1.set_ylabel(r"$\Delta(r) = r^2 B(r) + a^2$")
    ax1.set_title("Función horizonte"); ax1.legend(fontsize=10, loc="upper left")
    aa = np.linspace(0, am, 400)
    H = np.array([rm.horizontes(a, Q, G) for a in aa[:-1]] + [[np.nan]*3])
    ax2.plot(aa, H[:, 0], color="#c0392b", label=r"$r_-$ (Cauchy)")
    ax2.plot(aa, H[:, 1], color="#1f5aa6", label=r"$r_+$ (eventos)")
    ax2.plot([], [], color="#2e8b57", label=r"$r_c$ (cosmológico, eje derecho)")
    ax2.axvline(am, color="0.4", lw=0.8, ls=":")
    ax2.text(am - 0.01, 0.42, rf"$a_{{\max}} = {am:.4f}$", ha="right", fontsize=11)
    ax2.set_xlabel(r"$a/M$"); ax2.set_ylabel(r"$r_\pm/M$"); ax2.set_title("Horizontes")
    ax2.legend(fontsize=10, loc="center left")
    ax3 = ax2.twinx()
    ax3.plot(aa, H[:, 2], color="#2e8b57")
    ax3.set_ylabel(r"$r_c/M$", color="#2e8b57")
    fig.suptitle(r"$M = 1,\ Q = 0.8,\ \gamma = 0.05$", y=1.01)
    guarda(fig, "fig_rot_horizontes")


# ------------------------------------------------------------------------------- ergorregion
def fig_ergorregion():
    Q, G = 0.8, 0.05
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
    th = np.linspace(0, np.pi, 721)
    for ax, a in zip(axs[:2], (0.4, 0.64)):
        h = rm.horizontes(a, Q, G)
        rE = np.array([rm.ergo(t, a, Q, G)[1] for t in th])
        for sgn in (1, -1):
            ax.fill(sgn*np.concatenate([rE*np.sin(th), h[1]*np.sin(th[::-1])]),
                    np.concatenate([rE*np.cos(th), h[1]*np.cos(th[::-1])]), color="#f0b27a", lw=0)
            ax.plot(sgn*rE*np.sin(th), rE*np.cos(th), color="#d35400", lw=1.4)
            ax.fill(sgn*h[1]*np.sin(th), h[1]*np.cos(th), color="k")
            ax.plot(sgn*h[0]*np.sin(th), h[0]*np.cos(th), color="w", lw=0.9, ls="--")
        ax.set_aspect("equal"); ax.set_xlim(-2.4, 2.4); ax.set_ylim(-2.4, 2.4)
        ax.set_xlabel(r"$r\sin\theta/M$"); ax.set_ylabel(r"$r\cos\theta/M$")
        ax.set_title(rf"$a = {a}$: $r_+ = {h[1]:.3f}$, $r_E(\pi/2) = {rE[360]:.3f}$", fontsize=12)
    # ergorregion cosmologica: r_Ec(th) < r < r_c
    ax = axs[2]
    for i, a in enumerate((0.3, 0.64)):
        h = rm.horizontes(a, Q, G)
        rEc = np.array([rm.ergo(t, a, Q, G)[2] for t in th])
        ax.plot(np.degrees(th), rEc - h[2], color=CMAP(0.2 + 0.5*i), lw=1.6, label=rf"$a = {a}$")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel(r"$\theta$ [°]"); ax.set_ylabel(r"$(r_{E,c}(\theta) - r_c)/M$")
    ax.set_title("Ergorregión cosmológica", fontsize=12); ax.legend(fontsize=10)
    fig.suptitle(r"Ergorregión ($g_{tt} > 0$), $Q = 0.8,\ \gamma = 0.05$", y=1.0)
    guarda(fig, "fig_rot_ergorregion")


# ------------------------------------------------------------------------------- ISCO
def fig_isco():
    Q, G = 0.3, 0.001
    am = a_max(Q, G)
    aa = np.linspace(0, am*0.995, 60)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for q, ls in ((0., "-"), (0.5, "--")):
        k = q*Q
        pro = np.array([rm.isco(a, Q, k, G, xmax=200, n=1500) for a in aa], dtype=float)
        ret = np.array([rm.isco(a, Q, k, G, xmax=200, n=1500, prograda=False) for a in aa], dtype=float)
        ax1.plot(aa, pro[:, 0], color="#1f5aa6", ls=ls, label=rf"prograda, $q = {q}$")
        ax1.plot(aa, ret[:, 0], color="#c0392b", ls=ls, label=rf"retrógrada, $q = {q}$")
        ax2.plot(aa, pro[:, 1], color="#1f5aa6", ls=ls, label=rf"prograda, $q = {q}$")
        ax2.plot(aa, ret[:, 1], color="#c0392b", ls=ls, label=rf"retrógrada, $q = {q}$")
    ak = np.linspace(0, 0.999, 200)
    ax1.plot(ak, rm.kerr_isco(ak), color="0.5", lw=0.9, ls=":", label="Kerr (BPT 1972)")
    h = np.array([rm.horizontes(a, Q, G)[1] for a in aa])
    ax1.plot(aa, h, color="k", lw=1.0, label=r"$r_+$")
    ax1.set_xlabel(r"$a/M$"); ax1.set_ylabel(r"$r_{\rm ISCO}/M$"); ax1.set_title("ISCO interior")
    ax1.legend(fontsize=9.5)
    ax2.set_xlabel(r"$a/M$"); ax2.set_ylabel(r"$r_{\rm OSCO}/M$")
    ax2.set_title("Radio estable exterior (quintaesencia)"); ax2.legend(fontsize=9.5)
    fig.suptitle(r"$M = 1,\ Q = Q_e = 0.3,\ Q_m = 0,\ \gamma = 0.001$ (parámetros del Cap. 8)", y=1.01)
    guarda(fig, "fig_rot_isco")


# ------------------------------------------------------------------------------- frecuencias
def fig_frecuencias():
    Q, G, q, Msol = 0.3, 0.001, 0.5, 5.4
    k = q*Q
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    for i, a in enumerate((0., 0.3, 0.6, 0.9)):
        xi, xo = rm.isco(a, Q, k, G, xmax=200, n=1500)
        xs = np.geomspace(xi*1.0005, min(xo*0.9995, 40), 400)
        F = np.array([rm.frecuencias_orbita(x, a, Q, k, G) for x in xs])*rm.NU0/Msol
        c = CMAP(i/3.6)
        ax1.plot(xs, F[:, 0], color=c, lw=1.6, label=rf"$a = {a}$")
        ax1.plot(xs, F[:, 1], color=c, lw=1.2, ls="--")
        ax1.plot(xs, F[:, 2], color=c, lw=1.0, ls=":")
    ax1.set_xscale("log"); ax1.set_yscale("log"); ax1.set_ylim(5, 2000)
    ax1.set_xticks([2, 3, 5, 10, 20, 30]); ax1.set_xticklabels(["2", "3", "5", "10", "20", "30"])
    ax1.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax1.set_xlabel(r"$r/M$"); ax1.set_ylabel(r"$\nu$ [Hz]  ($M = 5.4\,M_\odot$)")
    ax1.plot([], [], "k-", label=r"$\nu_\phi$"); ax1.plot([], [], "k--", label=r"$\nu_r$")
    ax1.plot([], [], "k:", label=r"$\nu_\theta$")
    ax1.legend(fontsize=9.5, ncol=2); ax1.set_title(r"Perfiles radiales ($q = 0.5$)")
    aa = np.linspace(0, 0.95, 120)
    for qq, ls in ((0., "-"), (0.5, "--")):
        F = np.array([rm.frecuencias(Msol, 6., a, Q, qq*Q, G) or (np.nan,)*3 for a in aa], dtype=float)
        Fo = np.array([rm.frecuencias_orbita(6., a, Q, qq*Q, G) or (np.nan,)*3 for a in aa], dtype=float)
        nu_r = rm.NU0*Fo[:, 1]/Msol
        ax2.plot(aa, F[:, 0], color="#1f5aa6", ls=ls, label=rf"$\nu_\phi$, $q={qq}$")
        ax2.plot(aa, nu_r, color="#c0392b", ls=ls, label=rf"$\nu_r$, $q={qq}$")
        ax2.plot(aa, F[:, 2], color="#2e8b57", ls=ls, label=rf"$\nu_{{\rm nod}} = \nu_\phi - \nu_\theta$, $q={qq}$")
    ax2.set_xlabel(r"$a/M$"); ax2.set_ylabel(r"$\nu$ [Hz] en $r = 6M$")
    ax2.set_title(r"Dependencia con el spin ($r = 6M$)"); ax2.set_ylim(-10, 560)
    ax2.legend(fontsize=9, ncol=2, loc="upper center")
    fig.suptitle(r"$Q = 0.3,\ \gamma = 0.001$, órbitas progradas", y=1.01)
    guarda(fig, "fig_rot_frecuencias")


# ------------------------------------------------------------------------------- MCMC
def figs_mcmc():
    import corner
    ch = np.load(os.path.join(RES, "cadenas_rot.npz"))
    with open(os.path.join(RES, "resumen_rot.json"), encoding="utf-8") as fh:
        resu = json.load(fh)
    for mod in ("Kerr", "Full"):
        clave = f"GRO3|{mod}"
        nombres = resu[clave]["parametros"]
        C = ch[clave].copy()
        lab = [ETQ[n] for n in nombres]
        if "G" in nombres:
            j = nombres.index("G"); C[:, j] *= 1e3; lab[j] = r"$10^3\,\gamma M$"
        fig = corner.corner(C, labels=lab, quantiles=[0.16, 0.5, 0.84], show_titles=True,
                            title_fmt=".3f", color="#1f5aa6", smooth=1.0,
                            truths=[5.31, 5.68, 0.290] + [None]*(len(nombres) - 3) if mod == "Kerr" else None,
                            truth_color="#c0392b", label_kwargs=dict(fontsize=13))
        if mod == "Kerr":
            fig.text(0.62, 0.78, "rojo: Motta et al. (2014)", color="#c0392b", fontsize=12)
        guarda(fig, f"fig_rot_corner_{mod}")
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for i, mod in enumerate(("Kerr", "KN", "Kq", "KK", "Full")):
        clave = f"GRO3|{mod}"
        a = ch[clave][:, resu[clave]["parametros"].index("a")]
        ax.hist(a, bins=120, range=(0.15, 0.40), density=True, histtype="step", lw=1.5,
                color=CMAP(i/4.5), label=f"{mod}  ($\\chi^2_{{\\min}} = {resu[clave]['chi2_min']:.2f}$)")
    ax.axvspan(0.290 - 0.003, 0.290 + 0.003, color="#c0392b", alpha=0.3, lw=0, label="Motta et al. (2014)")
    ax.set_xlabel(r"$a/M$"); ax.set_ylabel("densidad posterior")
    ax.set_title("GRO J1655-40, tres QPOs"); ax.legend(fontsize=9.5)
    guarda(fig, "fig_rot_spin_modelos")


if __name__ == "__main__":
    import sys
    fig_horizontes(); fig_ergorregion(); fig_isco(); fig_frecuencias()
    if os.path.exists(os.path.join(RES, "cadenas_rot.npz")) and "--sin-mcmc" not in sys.argv:
        figs_mcmc()
