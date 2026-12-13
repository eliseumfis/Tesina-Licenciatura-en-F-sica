# -*- coding: utf-8 -*-
"""Funciones comunes para refs_caps_verificacion.py y refs_caps_figuras.py.

Geometria: B(r) = 1 - 2M/r + Q^2/r^2 - gamma r, Q^2 = Qe^2 + Qm^2.
Convencion de la tesina: A_t = -Qe/r, A_phi = -Qm cos(theta), de modo que
    rdot^2 = (E - q Qe/r)^2 - B (m^2 + K^2/r^2),   V+ = q Qe/r + sqrt(B (m^2 + K^2/r^2))
(ecs. 3.17, 3.22 y 7.37 de la tesina). Mino: d lambda = d tau / r^2.
"""
import pathlib
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

RAIZ = pathlib.Path(__file__).resolve().parents[3]          # raiz del repositorio
CARPETA = pathlib.Path(__file__).resolve().parents[1]        # caps_1_2_4_5_7_apendices
GRAFICOS = CARPETA / "graficos"
FUENTES = RAIZ / "python" / "fonts"

# Parametros por defecto de la tesina
DEF = dict(M=1.0, Q=0.8, Qe=0.48, Qm=0.64, gam=0.05, m=1.0, q=0.5)
# Parametros de la Fig. 4.2 (orbita ligada sobre el cono)
FIG42 = dict(M=1.0, Q=0.8, Qe=0.48, Qm=0.64, gam=0.001, m=1.0, q=-6.0, K=10.0, E=0.905558)   # E ~ 0.9056 en la leyenda; 0.905558 da rp=20.21, ra=28.60


def B(r, M, Q, gam):
    return 1 - 2 * M / r + Q**2 / r**2 - gam * r


def dB(r, M, Q, gam):
    return 2 * M / r**2 - 2 * Q**2 / r**3 - gam


def d2B(r, M, Q, gam):
    return -4 * M / r**3 + 6 * Q**2 / r**4


def horizontes(M, Q, gam):
    """Raices reales positivas de r^2 B = -gam r^3 + r^2 - 2 M r + Q^2."""
    raices = np.roots([-gam, 1.0, -2 * M, Q**2]) if gam else np.roots([1.0, -2 * M, Q**2])
    return np.sort(raices[np.abs(raices.imag) < 1e-10].real)


def Vmas(r, p, K=0.0):
    return p["q"] * p["Qe"] / r + np.sqrt(np.clip(B(r, p["M"], p["Q"], p["gam"]), 0, None) * (p["m"]**2 + K**2 / r**2))


def P5(r, p, E, K):
    """(dr/dlambda)^2 = r^2[(E r - q Qe)^2 - B (m^2 r^2 + K^2)]."""
    return r**2 * ((E * r - p["q"] * p["Qe"])**2 - B(r, p["M"], p["Q"], p["gam"]) * (p["m"]**2 * r**2 + K**2))


def R(r, p, E, K):
    """rdot^2 en tiempo propio: R = (E - qQe/r)^2 - B(m^2 + K^2/r^2)."""
    return (E - p["q"] * p["Qe"] / r)**2 - B(r, p["M"], p["Q"], p["gam"]) * (p["m"]**2 + K**2 / r**2)


def orbita_circular(p, K, rmin, rmax, n=4000):
    """Extremos de V+(r; K) en (rmin, rmax). Devuelve lista (r0, E0, estable?)."""
    def dV(r, h=1e-6):
        return (Vmas(r + h, p, K) - Vmas(r - h, p, K)) / (2 * h)
    rs = np.linspace(rmin, rmax, n)
    d = np.array([dV(x) for x in rs])
    out = []
    for i in range(n - 1):
        if d[i] * d[i + 1] < 0:
            r0 = brentq(dV, rs[i], rs[i + 1], xtol=1e-13)
            out.append((r0, Vmas(r0, p, K), d[i] < 0))
    return out


def turning_points(p, E, K, a, b, n=20000):
    rs = np.linspace(a, b, n)
    f = P5(rs, p, E, K)
    raices = []
    for i in range(n - 1):
        if f[i] * f[i + 1] < 0:
            raices.append(brentq(lambda x: P5(x, p, E, K), rs[i], rs[i + 1], xtol=1e-14))
    return raices


def periodo_radial_mino(p, E, K, rp, ra):
    """Lambda_r = 2 int_rp^ra dr / sqrt(P5), con r = c + d cos(chi) (sin singularidades)."""
    c, d = (ra + rp) / 2, (ra - rp) / 2
    def f(chi):
        r = c + d * np.cos(chi)
        # P5 = (ra - r)(r - rp) g(r)  =>  dr/sqrt(P5) = dchi / sqrt(g)
        g = P5(r, p, E, K) / ((ra - r) * (r - rp)) if 1e-12 < chi < np.pi - 1e-12 else None
        if g is None:
            h = 1e-7 * d
            rr = r + (h if chi < 1 else -h)
            g = P5(rr, p, E, K) / ((ra - rr) * (rr - rp))
        return 1 / np.sqrt(g)
    val, _ = quad(f, 0, np.pi, limit=400, epsabs=1e-13, epsrel=1e-13)
    return 2 * val


def registrar_fuentes():
    import matplotlib as mpl
    from matplotlib import font_manager
    for nombre in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
        ruta = FUENTES / nombre
        if ruta.exists():
            font_manager.fontManager.addfont(str(ruta))
    mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 11, "axes.titlesize": 12,
                         "axes.labelsize": 12, "legend.fontsize": 9.5, "savefig.dpi": 200,
                         "axes.unicode_minus": False})
