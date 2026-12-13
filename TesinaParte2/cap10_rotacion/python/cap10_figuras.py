#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 10 — figuras (estilo de la tesina: EB Garamond, mathtext, sin grillas).

  cap10_angular   sector angular con a != 0: θ(λ) de Weierstrass frente al coseno del cap. 5 y
                  deriva del vector de Poincaré 𝒥⃗ (cono roto)
  cap10_penrose   regiones con estados de energía negativa (E_min < 0 con u^r = u^θ = 0):
                  fila 1 con los parámetros de Dyson y Pereñiguez (2023, Fig. 3) más γ = 0.001
                  (burbuja flotante sobre el eje); fila 2 con los parámetros por defecto de la
                  tesina (región interior y región junto al horizonte cosmológico)
  cap10_nodal     precesión nodal: exacta, a primer orden en a y Lense–Thirring
  cap10_qpos      espín de GRO J1655-40 en cada modelo (cadenas de Idea rotación/, solo lectura)

Las fórmulas están verificadas en cap10_verificacion.py.
Salida: TesinaParte2/cap10_rotacion/graficos/cap10_*.{pdf,png}
"""
import os
import sys
import numpy as np
import mpmath as mp
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.integrate import solve_ivp

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(AQUI, "..", "..", ".."))
OUT = os.path.join(os.path.dirname(AQUI), "graficos")
FONTS = os.path.join(RAIZ, "python", "fonts")
ROT = os.path.join(RAIZ, "Idea rotación")                 # solo lectura
sys.path.insert(0, os.path.join(ROT, "python"))
import rot_modelo as rm                                   # noqa: E402

for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
    font_manager.fontManager.addfont(os.path.join(FONTS, f))
mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12, "axes.titlesize": 12,
                     "legend.fontsize": 10, "axes.unicode_minus": False, "savefig.dpi": 220})
AZUL, ROJO, VERDE, GRIS = "#1f4fbf", "#c8202b", "#2a8c4a", "0.45"


def guardar(fig, nombre):
    os.makedirs(OUT, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{nombre}.{ext}"), bbox_inches="tight")
    plt.close(fig)
    print("  ->", nombre)


# =====================================================================
# 1. Sector angular
# =====================================================================
def theta_coefs(a, E, J, K2, p):
    C0 = J - a*E
    return [a**2*(1 - E**2), -2*a*E*p, -(K2 + a**2 + p**2 + 2*a*E*C0), -2*p*C0, K2 - C0**2]


def weierstrass_x(a, E, J, K2, p):
    """x(λ) = x1 + Θ'(x1)/(4℘(λ) - Θ''(x1)/6), con x1 la raíz superior en (-1,1) y λ = 0 en x1."""
    b = theta_coefs(a, E, J, K2, p)
    f = np.poly1d(b)
    if abs(b[0]) < 1e-15 and abs(b[1]) < 1e-15:           # a = 0: cap. 5
        Jc = np.sqrt(K2 + p**2)
        xi0, A = -p*J/Jc**2, K2**0.5*np.sqrt(Jc**2 - J**2)/Jc**2
        return (lambda lam: xi0 + A*np.cos(Jc*lam)), 2*np.pi/Jc, f
    rr = np.roots(b)
    rr = np.sort(rr[abs(rr.imag) < 1e-12].real)
    x1 = rr[(rr > -1) & (rr < 1)][-1]
    A0, A1, A2, A3, A4 = b[0], b[1]/4, b[2]/6, b[3]/4, b[4]
    g2 = A0*A4 - 4*A1*A3 + 3*A2**2
    g3 = A0*A2*A4 + 2*A1*A2*A3 - A2**3 - A0*A3**2 - A1**2*A4
    e3, e2, e1 = np.sort(np.roots([4, 0, -g2, -g3]).real)
    k2 = (e2 - e3)/(e1 - e3)
    d1, d2 = f.deriv(1)(x1), f.deriv(2)(x1)

    def wp(z):
        sn = np.array([float(mp.ellipfun("sn", mp.sqrt(e1 - e3)*zz, m=k2)) for zz in np.atleast_1d(z)])
        return e3 + (e1 - e3)/sn**2
    per = 2*float(mp.ellipk(k2))/np.sqrt(e1 - e3)
    return (lambda lam: x1 + d1/(4*wp(lam) - d2/6)), per, f


def fig_angular():
    E, J, K2, p = 0.95, 3.0, 16.0, 0.5*0.64
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    lam = np.linspace(1e-4, 6, 600)
    for a, c, lab in [(0.0, "black", r"$a=0$ (cap. 5)"), (0.3, AZUL, r"$a=0.3$"), (0.6, ROJO, r"$a=0.6$")]:
        xw, per, f = weierstrass_x(a, E, J, K2, p)
        ax[0].plot(lam, np.degrees(np.arccos(np.clip(xw(lam), -1, 1))), color=c, lw=1.4,
                   label=lab + rf", $\Lambda_\theta={per:.4f}$")
        if a > 0:      # puntos: integración numérica de x'' = Θ_x'(x)/2
            x1 = xw(np.array([1e-9]))[0]
            s = solve_ivp(lambda t, y: [y[1], f.deriv(1)(y[0])/2], [0, 6], [x1, 0], rtol=1e-11,
                          atol=1e-12, t_eval=np.linspace(0.15, 5.85, 16))
            ax[0].plot(s.t, np.degrees(np.arccos(s.y[0])), "o", ms=3.5, mfc="none", color=c)
    ax[0].set_xlabel(r"$\lambda$")
    ax[0].set_ylabel(r"$\theta(\lambda)$ [grados]")
    ax[0].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, fontsize=9.5)
    ax[0].set_title(r"(a) $\theta(\lambda)$: Weierstrass (línea) e integración numérica (círculos)")
    # (b) deriva del vector de Poincaré: proyección (𝒥_x, 𝒥_y) y 𝒥_z
    for a, c in [(0.0, "black"), (0.3, AZUL), (0.6, ROJO)]:
        f = np.poly1d(theta_coefs(a, E, J, K2, p))
        xw, per, _ = weierstrass_x(a, E, J, K2, p)
        x1 = xw(np.array([1e-9]))[0]

        def rhs(t, y):
            xx, v, ph = y
            return [v, f.deriv(1)(xx)/2, -a*E + (J + p*xx)/(1 - xx**2)]
        s = solve_ivp(rhs, [0, 8*per], [x1, 0, 0], rtol=1e-11, atol=1e-12, dense_output=True)
        tt = np.linspace(0, 8*per, 3000)
        xx, v, ph = s.sol(tt)
        st = np.sqrt(1 - xx**2)
        phd = -a*E + (J + p*xx)/(1 - xx**2)
        rh = np.array([st*np.cos(ph), st*np.sin(ph), xx])
        drh = (-v/st)*np.array([xx*np.cos(ph), xx*np.sin(ph), -st]) + st*phd*np.array([-np.sin(ph), np.cos(ph), 0*ph])
        Jv = np.cross(rh.T, drh.T).T - p*rh
        ax[1].plot(Jv[0], Jv[1], color=c, lw=1.0, label=rf"$a={a}$")
        ax[1].plot(Jv[0][0], Jv[1][0], "o", color=c, ms=4)
    ax[1].set_aspect("equal")
    ax[1].set_xlabel(r"$\mathcal{J}_x$")
    ax[1].set_ylabel(r"$\mathcal{J}_y$")
    ax[1].legend(frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax[1].set_title(r"(b) proyección de $\vec{\mathcal{J}}=\vec L-qQ_m\hat r$ (ocho períodos)")
    fig.tight_layout()
    guardar(fig, "cap10_angular")


# =====================================================================
# 2. Estados de energía negativa
# =====================================================================
def Emin(r, th, a, Qe, Qm, g, q, J, M=1.0):
    """Energía mínima (futuro) de una partícula de carga específica q y momento J con u^r = u^θ = 0."""
    c, s = np.cos(th), np.sin(th)
    Sig = r**2 + a**2*c**2
    D = r**2 - 2*M*r + a**2 + Qe**2 + Qm**2 - g*r**3
    At = (-Qe*r + Qm*a*c)/Sig
    Aph = (Qe*r*a*s**2 - Qm*c*(r**2 + a**2))/Sig
    W = (r**2 + a**2)**2 - a**2*D*s**2
    gpp = s**2*W/Sig
    om = a*(r**2 + a**2 - D)/W
    al = np.sqrt(np.maximum(Sig*D/W, 0))
    Pp = J - q*Aph
    return -q*At + om*Pp + al*np.sqrt(1 + Pp**2/gpp)


def horizontes(a, Q, g):
    rr = np.roots([-g, 1, -2, a*a + Q*Q]) if g > 0 else np.roots([1, -2, a*a + Q*Q])
    return np.sort(rr[abs(rr.imag) < 1e-10].real)


def panel_penrose(ax, a, Qe, Qm, g, q, J, rmax, titulo, norm):
    Q = np.hypot(Qe, Qm)
    h = horizontes(a, Q, g)
    rp = h[1] if g > 0 else h[-1]
    rc = h[2] if g > 0 else np.inf
    rs = np.linspace(rp*(1 + 1e-6), min(rmax, rc*(1 - 1e-9)), 700)
    ths = np.linspace(1e-4, np.pi - 1e-4, 700)
    RR, TT = np.meshgrid(rs, ths)
    EE = Emin(RR, TT, a, Qe, Qm, g, q, J)
    X, Z = np.sqrt(RR**2 + a**2)*np.sin(TT), RR*np.cos(TT)
    niv = np.linspace(norm, 0, 9)
    for sg in (1, -1):
        ax.contourf(sg*X, Z, np.where(EE < 0, EE, np.nan), levels=niv, cmap="YlOrRd_r", extend="min")
        ax.contour(sg*X, Z, EE, levels=[0], colors=ROJO, linewidths=1.1)
        # ergosuperficie mecánica g_tt = 0
        Dl = RR**2 - 2*RR + a**2 + Q**2 - g*RR**3
        ax.contour(sg*X, Z, Dl - a**2*np.sin(TT)**2, levels=[0], colors="purple", linewidths=0.9,
                   linestyles="--")
    tt = np.linspace(0, 2*np.pi, 400)
    ax.fill(np.sqrt(rp**2 + a**2)*np.sin(tt), rp*np.cos(tt), color="black", zorder=5)
    if np.isfinite(rc) and rc < rmax*1.05:
        ax.plot(np.sqrt(rc**2 + a**2)*np.sin(tt), rc*np.cos(tt), color=GRIS, lw=0.8, ls=":")
    L = min(rmax, rc)*1.04 if np.isfinite(rc) else rmax
    ax.set_xlim(-L, L)
    ax.set_ylim(-L, L)
    ax.set_aspect("equal")
    ax.set_title(titulo, fontsize=11)


def fig_penrose():
    fig, ax = plt.subplots(2, 3, figsize=(12.5, 8.4))
    # Fila 1: Dyson & Pereñiguez (Fig. 3) + quintaesencia γ = 0.001
    a, Qe, Qm, g, q = 0.9, -0.085, -0.16, 0.001, 100.0
    J0 = -q*Qm                                            # = 16: momento del dipolo de Thomson
    for k, (qq, JJ, tit) in enumerate([(q, 0.9*J0, r"(a) $q=100$, $J=0.9\,(-qQ_m)=14.4$"),
                                       (q, J0, r"(b) $q=100$, $J=-qQ_m=16$"),
                                       (0.0, -3.0, r"(c) neutra: $q=0$, $J=-3$")]):
        panel_penrose(ax[0, k], a, Qe, Qm, g, qq, JJ, 9.0, tit, -1.0)
    # Fila 2: parámetros por defecto de la tesina, a = 0.6, q = -5, J = -qQm = 3.2
    a, Qe, Qm, g, q = 0.6, 0.48, 0.64, 0.05, -5.0
    J0 = -q*Qm
    panel_penrose(ax[1, 0], a, Qe, Qm, g, q, J0, 4.0, r"(d) $q=-5$, $J=-qQ_m=3.2$ (interior)", -1.0)
    panel_penrose(ax[1, 1], a, Qe, Qm, g, q, J0, 19.0, r"(e) el mismo caso hasta $r_c$", -1.0)
    h = horizontes(a, np.hypot(Qe, Qm), g)
    rr = np.linspace(14.5, h[2]*(1 - 1e-10), 800)
    for th, ls, lab in [(np.pi/2, "-", r"$\theta=\pi/2$"), (1e-4, "--", r"$\theta\to0$")]:
        ax[1, 2].plot(rr, Emin(rr, th, a, Qe, Qm, g, q, J0), color=ROJO, ls=ls, lw=1.3, label=rf"$q=-5$, {lab}")
        ax[1, 2].plot(rr, Emin(rr, th, a, Qe, Qm, g, 0.0, -3.0), color="black", ls=ls, lw=1.0,
                      label=rf"$q=0$, $J=-3$, {lab}")
    ax[1, 2].axhline(0, color=GRIS, lw=0.6)
    ax[1, 2].axvline(h[2], color=GRIS, lw=0.8, ls=":")
    ax[1, 2].text(h[2] - 0.05, 0.5, r"$r_c$", color=GRIS, ha="right")
    ax[1, 2].set_ylim(-0.3, 0.6)
    ax[1, 2].set_xlabel(r"$r/M$")
    ax[1, 2].set_ylabel(r"$E_{\min}/m$")
    ax[1, 2].legend(frameon=False, fontsize=8.5, loc="lower left")
    ax[1, 2].set_title(r"(f) cerca del horizonte cosmológico", fontsize=11)
    for axx in list(ax[0]) + [ax[1, 0], ax[1, 1]]:
        axx.set_xlabel(r"$\sqrt{r^2+a^2}\,\sin\theta$")
        axx.set_ylabel(r"$r\cos\theta$")
    fig.text(0.5, 0.995, r"Fila superior: $a=0.9$, $Q_e=-0.085$, $Q_m=-0.16$, $\gamma=0.001$ "
             r"(Dyson y Pereñiguez con quintaesencia).   Fila inferior: $a=0.6$, $Q_e=0.48$, $Q_m=0.64$, $\gamma=0.05$.",
             ha="center", va="top", fontsize=11)
    fig.tight_layout(rect=(0, 0, 0.92, 0.97))
    sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(-1, 0), cmap="YlOrRd_r")
    cax = fig.add_axes([0.93, 0.56, 0.012, 0.35])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label(r"$E_{\min}/m$")
    guardar(fig, "cap10_penrose")


# =====================================================================
# 3. Precesión nodal
# =====================================================================
def fig_nodal():
    Q, G = 0.3, 0.001                                     # parámetros del cap. 8
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    a = 0.29
    xs = np.linspace(5.5, 24, 160)
    for k, c in [(0.0, "black"), (0.15, ROJO), (-0.15, AZUL)]:
        ex, ap = [], []
        for x in xs:
            cc = rm.circular(x, a, Q, k, G)
            c0 = rm.circular(x, 0.0, Q, k, G)
            if cc is None or c0 is None or cc["Ot2"] <= 0:
                ex.append(np.nan); ap.append(np.nan); continue
            B = 1 - 2/x + Q**2/x**2 - G*x
            ex.append((cc["Op"] - np.sqrt(cc["Ot2"]))*x**3/a)
            ap.append(((1 - B)/x**2 - k/(x**3*c0["ut"]))*x**3)
        ax[0].plot(xs, ex, color=c, lw=1.4, label=rf"$qQ_e={k:+.2f}$")
        ex5 = []
        for x in xs:
            cc = rm.circular(x, 0.05, Q, k, G)
            ex5.append(np.nan if cc is None or cc["Ot2"] <= 0 else (cc["Op"] - np.sqrt(cc["Ot2"]))*x**3/0.05)
        ax[0].plot(xs, ex5, color=c, lw=0.8, ls=":")
        ax[0].plot(xs, ap, color=c, lw=1.0, ls="--")
    ax[0].axhline(2, color=GRIS, lw=0.8, ls=":")
    ax[0].text(20.5, 2.03, "Lense–Thirring", color=GRIS, fontsize=10)
    ax[0].set_xlabel(r"$r/M$")
    ax[0].set_ylabel(r"$r^3\,\Omega_{\rm nod}/(aM)$")
    ax[0].set_title(r"(a) $Q=0.3$, $\gamma=0.001$: $a=0.29$ (llena), $0.05$ (puntos), $O(a)$ (discontinua)", fontsize=10.5)
    ax[0].legend(frameon=False, fontsize=9)
    # (b) GRO J1655-40: ν_C con el mejor ajuste de Kerr
    Mb, ab = 5.3045, 0.28598
    xs = np.linspace(4.6, 9, 200)
    nuK = np.array([rm.NU0*(rm.kerr_frecuencias(x, ab)[0] - rm.kerr_frecuencias(x, ab)[2])/Mb for x in xs])
    nuLT = rm.NU0*2*ab/xs**3/Mb
    nu1 = rm.NU0*ab*(2/xs**3)/Mb                         # = LT en Kerr a primer orden
    ax[1].plot(xs, nuK, color="black", lw=1.4, label="Kerr exacta")
    ax[1].plot(xs, nuLT, color=ROJO, lw=1.1, ls="--", label=r"Lense–Thirring $2aM/r^3$")
    ax[1].axhspan(17.2, 17.4, color=AZUL, alpha=0.6, lw=0)
    ax[1].text(8.0, 18.2, r"$\nu_C=17.3\pm0.1$ Hz", color=AZUL, fontsize=10)
    ax[1].axvline(5.679, color=GRIS, lw=0.8, ls=":")
    ax[1].text(5.73, 33, r"$r=5.68\,M$", color=GRIS, fontsize=10)
    ax[1].set_xlabel(r"$r/M$")
    ax[1].set_ylabel(r"$\nu_C=\nu_\phi-\nu_\theta$ [Hz]")
    ax[1].set_title(r"(b) GRO J1655-40: $M=5.30\,M_\odot$, $a=0.286$")
    ax[1].legend(frameon=False)
    fig.tight_layout()
    guardar(fig, "cap10_nodal")
    x0 = 5.679
    print(f"  ν_C(r=5.679): Kerr exacta {np.interp(x0, xs, nuK):.3f} Hz, LT {rm.NU0*2*ab/x0**3/Mb:.3f} Hz")


# =====================================================================
# 4. QPOs con espín (lectura de Idea rotación/resultados)
# =====================================================================
def fig_qpos():
    d = np.load(os.path.join(ROT, "resultados", "cadenas_rot.npz"))
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    estilos = [("GRO3|Kerr", 2, "Kerr", "black"), ("GRO3|KN", 2, r"$+Q$", AZUL),
               ("GRO3|Kq", 2, r"$+qQ$", VERDE), ("GRO3|KK", 2, r"$+\gamma$", ROJO),
               ("GRO3|Full", 2, r"completo", GRIS)]
    for clave, col, lab, c in estilos:
        ax.hist(d[clave][:, col], bins=np.linspace(0.22, 0.32, 120), density=True, histtype="step",
                color=c, lw=1.3, label=lab)
    ax.axvspan(0.290 - 0.003, 0.290 + 0.003, color=ROJO, alpha=0.12, lw=0)
    ax.set_xlabel(r"$a/M$")
    ax.set_ylabel("densidad posterior")
    ax.legend(frameon=False)
    ax.set_title("GRO J1655-40 con los tres QPOs (banda: Motta et al. 2014)", fontsize=11)
    fig.tight_layout()
    guardar(fig, "cap10_qpos")


if __name__ == "__main__":
    pedidas = sys.argv[1:] or ["angular", "penrose", "nodal", "qpos"]
    for p in pedidas:
        {"angular": fig_angular, "penrose": fig_penrose, "nodal": fig_nodal, "qpos": fig_qpos}[p]()
