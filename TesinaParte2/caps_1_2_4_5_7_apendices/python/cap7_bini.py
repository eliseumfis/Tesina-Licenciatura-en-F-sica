#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 7 — partícula cargada EN REPOSO frente al agujero negro diónico (K = 0):
condición de equilibrio y líneas de fuerza del campo eléctrico (formato de Bini,
Geralico y Ruffini, Phys. Rev. D 77, 064020 (2008), Figs. 1, 2 y 4).

Alcance (honesto): las líneas de fuerza se calculan con el potencial EXACTO de una carga
de prueba en reposo en el fondo RN (Léauté y Linet 1976), que vale para el dión con
gamma = 0 porque la ecuación de Maxwell estática solo ve la métrica (Q^2 = Qe^2 + Qm^2) y
el campo magnético radial no ejerce fuerza sobre una carga en reposo. Con gamma != 0 no hay
forma cerrada; la condición de equilibrio sí vale con gamma (punto [3]).

Convención: A_t = -phi, phi = Qe/r + phi_p (potencial "físico" phi > 0 para cargas > 0).
    phi_p = (q/(b r)) [(r-M)(b-M) - p^2 cos th] / sqrt[(r-M)^2 + (b-M)^2 - p^2
            - 2 (r-M)(b-M) cos th + p^2 cos^2 th]  +  q M/(b r),        p^2 = M^2 - Q^2.

Verifica:
  [1] phi_p satisface d_r(r^2 d_r phi) + (1/(B sin th)) d_th(sin th d_th phi) = 0.
  [2] carga total de phi_p en el infinito = q; flujo neto por el horizonte = 0 (el
      término de Linet q M/(b r) evita cargar el agujero negro).
  [3] equilibrio en reposo (V+' = 0 con K = 0):  q/m = r^2 B'(r)/(2 Qe sqrt(B))
      -> con gamma = 0: q/m = (M b - Q^2)/(Qe b sqrt(B(b)))  (ec. 7 de Bini et al. con Qm = 0);
      -> dión extremo (M = Q): q/m = Q/Qe para TODO b.
  [4] efecto Meissner eléctrico: en el dión extremo, d_r phi_p = 0 en r = M para todo th.
  [5] independencia del camino de la función de flujo Psi (dos caminos de integración).

Salida: TesinaParte2/caps_1_2_4_5_7_apendices/graficos/cap7_bini_lineas.{pdf,png}
"""
import os
import numpy as np
import sympy as sp
from scipy.integrate import cumulative_trapezoid, quad
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(AQUI, "..", "..", ".."))
OUT = os.path.join(os.path.dirname(AQUI), "graficos")
FONTS = os.path.join(RAIZ, "python", "fonts")

rs_, th_, Ms_, Qs_, bs_, qs_ = sp.symbols("r theta M Q b q", positive=True)
_p2 = Ms_**2 - Qs_**2
_c = sp.cos(th_)
_den = sp.sqrt((rs_ - Ms_)**2 + (bs_ - Ms_)**2 - _p2 - 2*(rs_ - Ms_)*(bs_ - Ms_)*_c + _p2*_c**2)
PHI_P = qs_/(bs_*rs_)*((rs_ - Ms_)*(bs_ - Ms_) - _p2*_c)/_den + qs_*Ms_/(bs_*rs_)
_args = (rs_, th_, Ms_, Qs_, bs_, qs_)
phi_p = sp.lambdify(_args, PHI_P, "numpy")
dphi_p_dr = sp.lambdify(_args, sp.diff(PHI_P, rs_), "numpy")
dphi_p_dth = sp.lambdify(_args, sp.diff(PHI_P, th_), "numpy")


# ----------------------------------------------------------------------------
# Verificaciones
# ----------------------------------------------------------------------------
def verificaciones():
    B = 1 - 2*Ms_/rs_ + Qs_**2/rs_**2
    maxw = sp.diff(rs_**2*sp.diff(PHI_P, rs_), rs_) + sp.diff(sp.sin(th_)*sp.diff(PHI_P, th_), th_)/(B*sp.sin(th_))
    f = sp.lambdify(_args, maxw, "mpmath")
    import mpmath as mp
    mp.mp.dps = 30
    rng = np.random.default_rng(1)
    res = max(abs(f(mp.mpf(rng.uniform(2.1, 9)), mp.mpf(rng.uniform(0.2, 2.9)), 1, mp.mpf(Q), 3, 1))
              for Q in (0.3, 0.8, 0.95) for _ in range(4))
    print(f"[1] residuo de Maxwell (mpmath, 30 dígitos, 12 puntos): {mp.nstr(res, 3)}")

    for (Q, nombre) in ((0.8, "no extremo Q=0.8"), (1.0, "extremo Q=1")):
        M, b, q = 1.0, 3.0, 1.0
        rp = M + np.sqrt(M**2 - Q**2)
        R = 1e4
        carga_inf = quad(lambda t: -R**2*np.sin(t)*dphi_p_dr(R, t, M, Q, b, q), 0, np.pi, limit=200)[0]/2
        rh = rp*(1 + 1e-9)
        flujo_h = quad(lambda t: -rh**2*np.sin(t)*dphi_p_dr(rh, t, M, Q, b, q), 0, np.pi, limit=200)[0]/2
        print(f"[2] {nombre}: carga de phi_p en r=1e4: {carga_inf:.6f} (q = 1);  flujo neto por r+: {flujo_h:.2e}")
    # [4] Meissner
    ths = np.linspace(0.01, np.pi - 0.01, 200)
    Er_ext = np.abs(dphi_p_dr(1.0 + 1e-10, ths, 1.0, 1.0, 3.0, 1.0)).max()
    Er_no = np.abs(dphi_p_dr(1.6 + 1e-10, ths, 1.0, 0.8, 3.0, 1.0)).max()
    print(f"[4] max_th |d_r phi_p| en el horizonte: extremo = {Er_ext:.2e}  (no extremo Q=0.8: {Er_no:.3f})")

    # [3] equilibrio
    r, M, Qe, Qm, g = sp.symbols("r M Q_e Q_m gamma", positive=True)
    Bg = 1 - 2*M/r + (Qe**2 + Qm**2)/r**2 - g*r
    qm = sp.simplify(r**2*sp.diff(Bg, r)/(2*Qe*sp.sqrt(Bg)))
    print("[3] equilibrio en reposo:  q/m =", qm)
    print("    gamma = 0:", sp.simplify(qm.subs(g, 0) - (M*r - Qe**2 - Qm**2)/(Qe*r*sp.sqrt(Bg.subs(g, 0)))), "(= 0 => forma de Bini)")
    ext = sp.simplify(qm.subs({g: 0, M: sp.sqrt(Qe**2 + Qm**2)}))
    print("    dión extremo (M = Q):", sp.simplify(ext), " (= Q/Qe para todo r)")
    # Bini (a): Q/M = 0.8, b = 3, q/Q = 0.1 (Qm = 0)
    Qv, bv = 0.8, 3.0
    qv = 0.1*Qv
    mv = qv*Qv*bv*np.sqrt(1 - 2/bv + Qv**2/bv**2)/(bv - Qv**2)
    print(f"    Bini (a) con su ec. (7): m/M = {mv:.4f}  (su pie de figura dice ≈ 0.06);  (b) extremo: m/M = {0.1:.4f}")
    # dión de la tesis con gamma: equilibrio en r_U (máximo de V+ con K = 0, cap. 7)
    q, m = 0.5, 1.0
    Bf = lambda x: 1 - 2/x + 0.64/x**2 - 0.05*x
    from scipy.optimize import brentq
    h = lambda x: x**2*(2/x**2 - 2*0.64/x**3 - 0.05)/(2*0.48*np.sqrt(Bf(x))) - q/m
    print(f"    tesis (Qe=0.48, Qm=0.64, gamma=0.05, q=0.5, m=1): equilibrio en r = {brentq(h, 2.5, 10):.4f}"
          f"  (r_U de la tesis ≈ 5.4169)")
    return mv


# ----------------------------------------------------------------------------
# Función de flujo y figura
# ----------------------------------------------------------------------------
def psi_malla(M, Qe, Qm, b, q, total, nr=900, nth=3000, rmax=12.0):
    """Psi(r, th) = -int_0^th r^2 sin th' d_r phi dth'   (líneas de fuerza: Psi = cte)."""
    Q = np.hypot(Qe, Qm)
    rp = M + np.sqrt(max(M**2 - Q**2, 0.0))
    r = rp + (rmax - rp)*np.linspace(1e-4, 1, nr)**1.5
    r = r[np.abs(r - b) > 1e-3]
    th = np.linspace(0, np.pi, nth)
    R, TH = np.meshgrid(r, th, indexing="ij")
    with np.errstate(all="ignore"):
        dr = dphi_p_dr(R, TH, M, Q, b, q) + (-Qe/R**2 if total else 0.0)
    integ = -R**2*np.sin(TH)*dr
    integ = np.nan_to_num(integ, nan=0.0, posinf=0.0, neginf=0.0)
    acum = cumulative_trapezoid(integ, th, axis=1, initial=0.0)
    # Se integra desde el eje SUR (th = pi), donde el integrando es suave y Psi se conoce
    # exactamente: Psi(r, pi) = 2(Qe + q) (campo total) o 2q (solo la partícula), a ambos
    # lados de r = b. Así el pico casi singular junto a la carga (r ≈ b, th ≈ 0) no
    # contamina el resto de la fila.
    Psi_pi = 2*(Qe + q) if total else 2*q
    Psi = Psi_pi - (acum[:, -1:] - acum)
    return R, TH, Psi, rp


def chequeo_continuidad(M, Qe, Qm, b, q):
    R, TH, Psi, rp = psi_malla(M, Qe, Qm, b, q, True)
    r = R[:, 0]
    i, j = np.where(r < b)[0][-1], np.where(r > b)[0][0]
    salto = np.abs(Psi[i, TH[0] > 0.3] - Psi[j, TH[0] > 0.3]).max()
    print(f"[6] Psi entre las dos filas vecinas a r = b (th > 0.3; varía suavemente con r): max diferencia = {salto:.2e}"
          f" (radios {r[i]:.4f} y {r[j]:.4f});  Psi(r, pi) = {Psi[i, -1]:.6f}, {Psi[j, -1]:.6f}"
          f" (2(Qe+q) = {2*(Qe + q):.6f})")


def chequeo_camino(M, Qe, Qm, b, q):
    """[5] Psi(r2, pi/2) - Psi(r1, pi/2) por el camino radial vs. por la integral en theta."""
    Q = np.hypot(Qe, Qm)
    B = lambda r: 1 - 2*M/r + Q**2/r**2
    th0 = np.pi/2
    a = lambda r: quad(lambda t: -r**2*np.sin(t)*(dphi_p_dr(r, t, M, Q, b, q) - Qe/r**2), 0, th0, limit=400)[0]
    r1, r2 = 4.0, 8.0
    via_th = a(r2) - a(r1)
    # d_r Psi = (sin th / B) d_th phi
    via_r = quad(lambda r: np.sin(th0)/B(r)*dphi_p_dth(r, th0, M, Q, b, q), r1, r2, limit=200)[0]
    print(f"[5] Psi(8, pi/2) - Psi(4, pi/2): camino en theta = {via_th:.10f}, camino radial = {via_r:.10f}")


def estilo():
    for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
        p = os.path.join(FONTS, f)
        if os.path.exists(p):
            font_manager.fontManager.addfont(p)
    mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 11, "axes.labelsize": 12,
                         "xtick.direction": "in", "ytick.direction": "in"})


def panel(ax, M, Qe, Qm, b, q, total, nlin, titulo):
    R, TH, Psi, rp = psi_malla(M, Qe, Qm, b, q, total)
    X, Z = R*np.sin(TH), R*np.cos(TH)
    flujo = 2*(Qe + q) if total else 2*q
    paso = flujo/nlin
    niv = paso*(np.arange(nlin) + 0.5)          # medio paso: ningún nivel coincide con el eje
    for sg in (1, -1):
        ax.contour(sg*X, Z, Psi, levels=np.sort(niv), colors="k", linewidths=0.6)
    ax.add_patch(plt.Circle((0, 0), rp, color="k", zorder=5))
    ax.plot([0], [b], "o", color="#c8202b", ms=4, zorder=6)
    ax.set_xlim(-8, 8); ax.set_ylim(-8, 8); ax.set_aspect("equal")
    ax.set_xlabel(r"$X=r\sin\theta$"); ax.set_ylabel(r"$Z=r\cos\theta$")
    ax.set_title(titulo, fontsize=11)


def figura():
    estilo()
    fig, ax = plt.subplots(2, 2, figsize=(10, 10.2))
    ne = (1.0, 0.48, 0.64)          # dión no extremo de la tesis (Q = 0.8), gamma = 0
    ex = (1.0, 0.60, 0.80)          # dión extremo, Q = M = 1, misma razón Qe:Qm = 3:4
    b = 3.0
    panel(ax[0, 0], *ne, b, 0.1*ne[1], True, 44, r"(a) campo total, $Q_e=0.48$, $Q_m=0.64$")
    panel(ax[0, 1], *ex, b, 0.1*ex[1], True, 44, r"(b) campo total, dión extremo ($Q=M$)")
    panel(ax[1, 0], *ne, b, 0.1*ne[1], False, 40, r"(c) solo la partícula, no extremo")
    panel(ax[1, 1], *ex, b, 0.1*ex[1], False, 40, r"(d) solo la partícula, extremo: efecto Meissner")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"cap7_bini_lineas.{ext}"), dpi=220, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    verificaciones()
    chequeo_camino(1.0, 0.48, 0.64, 3.0, 0.048)
    chequeo_continuidad(1.0, 0.48, 0.64, 3.0, 0.048)
    figura()
    print("\nFigura: TesinaParte2/caps_1_2_4_5_7_apendices/graficos/cap7_bini_lineas.{pdf,png}")
