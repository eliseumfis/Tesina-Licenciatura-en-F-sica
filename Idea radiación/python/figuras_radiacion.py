#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figuras de la Idea radiacion (estilo de la tesina: EB Garamond, mathtext, sin grillas).

  fig_rad_inspiral   : orbita integrada con Lorentz + Landau-Lifshitz (eps exagerado) y r(t) vs adiabatico
  fig_rad_flujos     : |dE/dt| de cada termino y cociente LL / dipolar -> k/(k - M)
  fig_rad_tiempos    : tiempo hasta la ISCO para proton y electron en las tres fuentes de QPOs
"""
import io
import os
import time
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.integrate import solve_ivp
import radiacion_modelo as R
from inspiral import integrar

AQUI = os.path.dirname(os.path.abspath(__file__))
for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
    font_manager.fontManager.addfont(os.path.join(AQUI, "..", "..", "python", "fonts", f))
mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12, "axes.grid": False,
                     "axes.titlesize": 13, "legend.frameon": False})
FIG = os.path.join(AQUI, "..", "figuras")
os.makedirs(FIG, exist_ok=True)
COL = {"GRO J1655-40": "#1f5aa6", "XTE J1550-564": "#c0392b", "GRS 1915+105": "#2e8b57"}
FUENTES = {"GRO J1655-40": 5.4, "XTE J1550-564": 9.1, "GRS 1915+105": 12.4}


def guarda(fig, nombre):
    for ext, kw in ((".pdf", {}), (".png", dict(dpi=200))):
        buf = io.BytesIO()
        fig.savefig(buf, format=ext[1:], bbox_inches="tight", **kw)
        for _ in range(20):
            try:
                with open(os.path.join(FIG, nombre + ext), "wb") as fh:
                    fh.write(buf.getvalue())
                break
            except OSError:
                time.sleep(0.5)
    plt.close(fig)
    print("->", nombre)


# =====================================================================================
def fig_inspiral():
    k, Qh, G, eps, r0 = -1.46, 0.3, 1e-3, 2e-2, 10.
    ri = R.isco(k, Qh, G)
    rh = np.sort(np.roots([-G, 1, -2, Qh**2]).real)
    rh = rh[rh > 0][1]                                  # horizonte de eventos r_+
    sol = integrar(r0, k, Qh, G, eps=eps, tau_max=1e5, r_stop=rh*1.02, max_step=0.5)
    t, r, ph = sol.y[0], sol.y[1], sol.y[2]
    fin = lambda tt, y: y[0] - ri - 2e-3
    fin.terminal = True
    ad = solve_ivp(lambda tt, y: [R.drdt(max(y[0], ri + 1e-3), k, Qh, G, eps, "LL")], (0, t[-1]), [r0],
                   rtol=1e-10, events=fin, dense_output=True)
    ta = np.linspace(0, ad.t[-1], 800)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.9), gridspec_kw=dict(width_ratios=[1, 1.35]))
    a1.plot(r*np.cos(ph), r*np.sin(ph), color="#1f5aa6", lw=0.7)
    th = np.linspace(0, 2*np.pi, 300)
    a1.fill(rh*np.cos(th), rh*np.sin(th), color="black")
    a1.plot(ri*np.cos(th), ri*np.sin(th), color="#c0392b", ls="--", lw=1.1, label=r"ISCO, $r=%.2f\,M$" % ri)
    a1.set_aspect("equal"); a1.set_xlabel(r"$x/M$"); a1.set_ylabel(r"$y/M$")
    a1.legend(loc="upper right", fontsize=10)
    a1.set_title("Órbita con reacción de radiación")

    a2.plot(t, r, color="#1f5aa6", lw=0.6, label="órbita integrada (Lorentz + Landau–Lifshitz)")
    a2.plot(ta, ad.sol(ta)[0], color="black", lw=1.6, ls="--", label=r"adiabático: $\dot r = \dot E/(dE_c/dr)$")
    a2.axhline(ri, color="#c0392b", ls=":", lw=1.2, label="ISCO")
    a2.axhline(rh, color="gray", ls="-", lw=1, label=r"horizonte $r_+$")
    a2.set_xlabel(r"$t/M$"); a2.set_ylabel(r"$r/M$")
    a2.set_title(r"$qQ=-1.46$, $Q=0.3$, $\gamma=0.001$, $\epsilon=0.02$ (exagerado)")
    a2.legend(fontsize=9.5, loc="lower left")
    guarda(fig, "fig_rad_inspiral")


# =====================================================================================
def fig_flujos():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.6))
    k, Qh, G = -1.46, 0.3, 1e-3
    ri = R.isco(k, Qh, G)
    rr = np.linspace(ri + 1e-3, 30, 500)
    LL = np.array([-R.dEdt(x, k, Qh, G, 1., "LL") for x in rr])
    LR = np.array([-R.dEdt(x, k, Qh, G, 1., "LL+Ric") for x in rr])
    dp = np.array([-R.dEdt(x, k, Qh, G, 1., "dip") for x in rr])
    Ric = np.array([R.dEdtau_Ric(x, k, Qh, G, 1.)/R.circular(x, k, Qh, G)[2] for x in rr])
    a1.semilogy(rr, dp, color="black", lw=1.8, label=r"dipolar $\frac{2}{3}\epsilon\,\Omega^4 r^2$ (local + cola)")
    a1.semilogy(rr, LL, color="#1f5aa6", lw=1.8, label="Landau–Lifshitz (local)")
    a1.semilogy(rr, LR, color="#1f5aa6", lw=1.2, ls="--", label="Landau–Lifshitz + Ricci")
    a1.semilogy(rr, Ric, color="#2e8b57", lw=1.2, ls=":", label="Ricci (ganancia)")
    a1.axvline(ri, color="#c0392b", ls=":", lw=1)
    a1.set_xlabel(r"$r/M$"); a1.set_ylabel(r"$|dE/dt|\,/\,\epsilon$")
    a1.set_title(r"Flujos en órbita circular: $qQ=-1.46$, $Q=0.3$, $\gamma=0.001$")
    a1.legend(fontsize=9.5)

    cols = ["#08306b", "#1f5aa6", "#6baed6", "#2e8b57", "#e67e22", "#c0392b"]
    for kk, c in zip((-5., -1.46, -0.5, -0.15, 0.15, 0.5), cols):
        ri_ = R.isco(kk)
        x = np.geomspace(ri_ + 1e-3, 3e3, 400)
        rat = [R.dEdt(xx, kk, 0, 0, 1., "LL")/R.dEdt(xx, kk, 0, 0, 1., "dip") for xx in x]
        a2.semilogx(x, rat, color=c, lw=1.6, label=r"$qQ=%g$" % kk)
        a2.axhline(kk/(kk - 1), color=c, ls=":", lw=0.9)
    a2.axhline(0, color="gray", lw=0.6)
    a2.set_xlabel(r"$r/M$"); a2.set_ylabel(r"$\dot E_{\rm LL}/\dot E_{\rm dip}$")
    a2.set_title(r"Fracción local; punteado: $qQ/(qQ-M)$ (campo débil)")
    a2.legend(fontsize=9.5, ncol=2, loc="upper right")
    guarda(fig, "fig_rad_flujos")


# =====================================================================================
def fig_tiempos():
    k = -1.46
    ri = R.isco(k)
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    r0s = ri + np.geomspace(1e-3, 30 - ri, 70)
    base = {m: np.array([R.t_inspiral(x, k, eps=1., modelo=m, n=1500)[0] for x in r0s]) for m in ("dip", "LL")}
    for nom, Ms in FUENTES.items():
        for part, (qc, mm), ls in (("p", (R.E_CH, R.M_P), "-"), ("e", (R.E_CH, R.M_E), "--")):
            eps = R.epsilon(qc, mm, Ms)
            ax.semilogy(r0s, base["dip"]/eps*Ms*R.TSUN/R.ANIO, color=COL[nom], ls=ls, lw=1.6,
                        label=f"{nom}, {'protón' if part == 'p' else 'electrón'}")
    ax.axvline(7.24, color="gray", ls=":", lw=1)
    ax.text(7.4, 1e4, r"$r_{\rm QPO}\approx 7.24\,M$", fontsize=10, color="gray")
    ax.axhline(1.38e10, color="black", lw=0.8, ls="-.")
    ax.text(20, 1.8e10, "edad del universo", fontsize=10)
    ax.set_xlabel(r"radio inicial $r_0/M$"); ax.set_ylabel("tiempo hasta la ISCO [años]")
    ax.set_title(r"Inspiral por radiación (dipolar), $qQ=-1.46$, $Q\to 0$, $\gamma\to 0$")
    ax.legend(fontsize=9, ncol=1, loc="lower right")
    guarda(fig, "fig_rad_tiempos")


if __name__ == "__main__":
    fig_flujos()
    fig_tiempos()
    fig_inspiral()
