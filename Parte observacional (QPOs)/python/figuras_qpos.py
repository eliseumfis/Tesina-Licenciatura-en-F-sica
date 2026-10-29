#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figuras de la seccion observacional (QPOs). Requiere haber corrido qpos_mcmc.py.
Estilo de la tesina: texto en EB Garamond, matematica en mathtext, sin grillas.

  fig_qpos_problema_masa : nu_U M en la condicion 3:2 vs Q/M, qQ/M y gamma M
  fig_qpos_trazas        : relacion nu_L(nu_U) del modelo RP con los datos
  fig_qpos_corner_<src>  : posterior del modelo completo
  fig_qpos_Q_k           : contornos (Q/M, qQ/M) de las tres fuentes
"""
import json
import os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.optimize import brentq
import corner
from qpos_modelo import FUENTES, NU0, circular, frecuencias

AQUI = os.path.dirname(os.path.abspath(__file__))
for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
    font_manager.fontManager.addfont(os.path.join(AQUI, "..", "..", "python", "fonts", f))
mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12, "axes.grid": False,
                     "axes.titlesize": 13, "legend.frameon": False})
RES = os.path.join(AQUI, "..", "resultados")
FIG = os.path.join(AQUI, "..", "figuras")
os.makedirs(FIG, exist_ok=True)
COL = {"GRO J1655-40": "#1f5aa6", "XTE J1550-564": "#c0392b", "GRS 1915+105": "#2e8b57"}
ETQ = {"M": r"$M\,[M_\odot]$", "x": r"$r/M$", "Q": r"$Q/M$", "k": r"$qQ/M$", "G": r"$\gamma M$"}


def guarda(fig, nombre):
    """Renderiza en memoria y escribe con reintentos: en este equipo Windows a veces retiene un
    PNG recien escrito unos instantes (OSError 22 al sobrescribirlo)."""
    import io
    import time
    for ext, kw in ((".pdf", {}), (".png", dict(dpi=200))):
        buf = io.BytesIO()
        fig.savefig(buf, format=ext[1:], bbox_inches="tight", **kw)
        for intento in range(20):
            try:
                with open(os.path.normpath(os.path.join(FIG, nombre + ext)), "wb") as fh:
                    fh.write(buf.getvalue())
                break
            except OSError:
                time.sleep(0.5)
        else:
            raise OSError(f"no se pudo escribir {nombre + ext}")
    plt.close(fig)


def x32(Qh, k, G):
    """Radio interior donde nu_phi/(nu_phi - nu_r) = 3/2 (rama cercana a la ISCO)."""
    def f(x):
        c = circular(x, Qh, k, G)
        return np.nan if c is None else c[2]/(c[2] - c[3]) - 1.5
    xs = np.linspace(2.0, 30, 2800); v = np.array([f(x) for x in xs])
    for i in range(len(xs) - 1):
        if np.isfinite(v[i]) and np.isfinite(v[i+1]) and v[i]*v[i+1] < 0:
            return brentq(f, xs[i], xs[i+1])
    return np.nan


def nuM(Qh, k, G):
    x = x32(Qh, k, G)
    return np.nan if not np.isfinite(x) else NU0*circular(x, Qh, k, G)[2]


# ---------------------------------------------------------------- figura 1
def fig_problema_masa():
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.9), sharey=True)
    barridos = [("Q", np.linspace(0, 0.97, 80), lambda v: nuM(v, 0, 0)),
                ("k", np.linspace(-1.5, 0.95, 90), lambda v: nuM(0, v, 0)),
                ("G", np.linspace(0, 0.0036, 80), lambda v: nuM(0, 0, v))]
    for ax, (n, vals, fun) in zip(axs, barridos):
        y = np.array([fun(v) for v in vals])
        for s, d in FUENTES.items():
            c = d["nuU"]*d["M"]; lo = d["nuU"]*(d["M"] - d["sMm"]); hi = d["nuU"]*(d["M"] + d["sMp"])
            ax.axhspan(lo, hi, color=COL[s], alpha=0.15, lw=0)
            ax.axhline(c, color=COL[s], lw=0.8, ls="--")
        ax.plot(vals, y, color="k", lw=1.8)
        ax.axhline(nuM(0, 0, 0), color="0.5", lw=0.8, ls=":")
        ax.set_xlabel(ETQ[n])
    axs[0].set_ylabel(r"$\nu_U\,M\ [\mathrm{Hz}\,M_\odot]$  (razón 3:2)")
    axs[0].text(0.03, 1830, "Schwarzschild", color="0.4", fontsize=10, va="top")
    for s in FUENTES:
        axs[2].plot([], [], color=COL[s], lw=6, alpha=0.3, label=s)
    axs[2].legend(loc="upper right", fontsize=10)
    axs[0].set_title("carga del agujero negro"); axs[1].set_title("acoplamiento de Coulomb")
    axs[2].set_title("quintaesencia")
    axs[0].set_ylim(1200, 3200)
    fig.tight_layout()
    guarda(fig, "fig_qpos_problema_masa")


# ---------------------------------------------------------------- figura 2
def fig_trazas(res):
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.9))
    estilos = [("RN", "RN neutro", "#7d3c98", "-."), ("qQ", r"carga $qQ$", "#d68910", "--")]
    xs = np.linspace(2.0, 30, 1500)
    for ax, (s, d) in zip(axs, FUENTES.items()):
        # Schwarzschild con la masa dinamica (banda +-1 sigma): no alcanza los datos
        trazas = []
        for Mv in (d["M"] - d["sMm"], d["M"], d["M"] + d["sMp"]):
            pts = np.array([p for p in (frecuencias(Mv, x) for x in xs) if p is not None])
            trazas.append(pts)
        # las trazas de distinta M terminan en la ISCO sobre la recta nu_L = nu_U: el poligono
        # cerrado entre las dos trazas extremas es exactamente la banda
        ax.fill(np.r_[trazas[0][:, 0], trazas[2][::-1, 0]], np.r_[trazas[0][:, 1], trazas[2][::-1, 1]],
                color="0.6", alpha=0.3, lw=0)
        ax.plot(trazas[1][:, 0], trazas[1][:, 1], color="0.4", ls=":", lw=1.5,
                label=f"Schwarzschild, $M_{{\\rm din}}$={d['M']:.1f}")
        for mod, etq, c, ls in estilos:
            b = dict(Q=0., k=0., G=0.); b.update(res[s][mod]["mejor"])
            xs = np.linspace(2.0, 30, 1500)
            pts = [frecuencias(b["M"], x, b["Q"], b["k"], b["G"]) for x in xs]
            pts = np.array([p for p in pts if p is not None])
            ax.plot(pts[:, 0], pts[:, 1], color=c, ls=ls, lw=1.5,
                    label=f"{etq} ($M$={b['M']:.2f})")
        ax.errorbar(d["nuU"], d["nuL"], xerr=d["snuU"], yerr=d["snuL"], fmt="o", color=COL[s], ms=5, capsize=3)
        ax.set_xlim(d["nuU"]*0.75, d["nuU"]*1.2); ax.set_ylim(d["nuL"]*0.6, d["nuL"]*1.25)
        ax.set_xlabel(r"$\nu_U=\nu_\phi\ [\mathrm{Hz}]$"); ax.set_title(s)
        ax.legend(fontsize=8.5, loc="lower right")
    axs[0].set_ylabel(r"$\nu_L=\nu_\phi-\nu_r\ [\mathrm{Hz}]$")
    fig.tight_layout()
    guarda(fig, "fig_qpos_trazas")


# ---------------------------------------------------------------- figuras 3 y 4
def fig_corner(cad, res, s):
    nombres = res[s]["Full"]["parametros"]
    ch = cad[f"{s}|Full"]
    fig = corner.corner(ch, labels=[ETQ[n] for n in nombres], color=COL[s], smooth=1.0,
                        quantiles=[0.16, 0.5, 0.84], show_titles=True, title_fmt=".3f",
                        label_kwargs=dict(fontsize=13), title_kwargs=dict(fontsize=10),
                        levels=(0.393, 0.865), plot_datapoints=False, fill_contours=True)
    guarda(fig, "fig_qpos_corner_" + s.split()[0].lower() + s.split()[1].replace("-", "").replace("+", "p").lower())


def fig_Q_k(cad, res):
    fig, ax = plt.subplots(figsize=(5.6, 4.4))
    for s in FUENTES:
        nombres = res[s]["Full"]["parametros"]; ch = cad[f"{s}|Full"]
        corner.hist2d(ch[:, nombres.index("Q")], ch[:, nombres.index("k")], ax=ax, color=COL[s],
                      levels=(0.393, 0.865), smooth=1.2, plot_datapoints=False, plot_density=False,
                      fill_contours=False, contour_kwargs=dict(linewidths=[1.1, 1.8], linestyles=["--", "-"]))
        ax.plot([], [], color=COL[s], label=s)
    ax.plot(0, 0, marker="*", color="k", ms=11, ls="none", label="Schwarzschild")
    ax.set_xlabel(ETQ["Q"]); ax.set_ylabel(ETQ["k"]); ax.set_xlim(0, 1); ax.set_ylim(-2, 1)
    ax.legend(fontsize=9, loc="lower left")
    fig.tight_layout()
    guarda(fig, "fig_qpos_Q_k")


if __name__ == "__main__":
    fig_problema_masa()
    res = json.load(open(os.path.join(RES, "resumen_qpos.json"), encoding="utf-8"))
    cad = np.load(os.path.join(RES, "cadenas_qpos.npz"))
    for s in FUENTES:   # cadenas del modelo completo para el notebook de Mathematica
        nombre = "posterior_Full_" + s.replace(" ", "_").replace("+", "p") + ".csv"
        np.savetxt(os.path.join(RES, nombre), cad[f"{s}|Full"], delimiter=",", fmt="%.8g",
                   header="M,x,Q,k,G", comments="")
    fig_trazas(res)
    for s in FUENTES:
        fig_corner(cad, res, s)
    fig_Q_k(cad, res)
    print("figuras en", os.path.abspath(FIG))
