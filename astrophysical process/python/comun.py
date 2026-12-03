# -*- coding: utf-8 -*-
"""Modulo comun de la carpeta 'astrophysical process'.

Convenciones de la tesina: G = c = 1, unidades gaussianas, signatura (-,+,+,+),
    ds^2 = -B dt^2 + dr^2/B + r^2 dOmega^2,  B(r) = 1 - 2M/r + Q^2/r^2 - gamma r,
    A_mu = (-Qe/r, 0, 0, -Qm cos(theta)),   Q^2 = Qe^2 + Qm^2.
Ecuaciones de movimiento (Cap. 3):  m = 1,
    rdot^2 = (E - q Qe/r)^2 - B (1 + K^2/r^2),   tdot = (E - q Qe/r)/B,
    Pi_phi = r^2 sin^2(th) phidot - q Qm cos(th) = J,   |L| = K,
    vector de Poincare  J = L - q Qm rhat,  |J| = sqrt(K^2 + q^2 Qm^2).
"""
import io
import os
import numpy as np
from scipy.optimize import brentq

AQUI = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(AQUI, "..", "figuras")
RES = os.path.join(AQUI, "..", "resultados")
os.makedirs(FIG, exist_ok=True)
os.makedirs(RES, exist_ok=True)

# Parametros por defecto de la tesina
DEF = dict(m=1.0, M=1.0, q=0.5, gam=0.05, Q=0.8, Qe=0.48, Qm=0.64)
# Juego "Cap. 8" (Q = 0.3, gamma = 0.001) con el mismo reparto 3:4:5 de la carga
CAP8 = dict(m=1.0, M=1.0, q=0.5, gam=0.001, Q=0.3, Qe=0.18, Qm=0.24)


def B(r, p=DEF):
    return 1 - 2 * p["M"] / r + p["Q"] ** 2 / r ** 2 - p["gam"] * r


def dB(r, p=DEF):
    return 2 * p["M"] / r ** 2 - 2 * p["Q"] ** 2 / r ** 3 - p["gam"]


def horizontes(p=DEF):
    """Raices positivas de r^2 B = -gam r^3 + r^2 - 2 M r + Q^2."""
    c = [-p["gam"], 1.0, -2 * p["M"], p["Q"] ** 2] if p["gam"] > 0 else [1.0, -2 * p["M"], p["Q"] ** 2]
    rr = np.roots(c)
    rr = np.sort(rr[(abs(rr.imag) < 1e-12) & (rr.real > 0)].real)
    return rr


def r_estatico(p=DEF):
    """Radio donde B'(r) = 0 (maximo de B entre r+ y r++): -gam r^3 + 2M r - 2Q^2 = 0."""
    rr = np.roots([-p["gam"], 0, 2 * p["M"], -2 * p["Q"] ** 2])
    rr = np.sort(rr[(abs(rr.imag) < 1e-12) & (rr.real > 0)].real)
    return rr[-1]


def circular(r, p=DEF, rama=+1):
    """Orbita circular de radio r (cualquier cono, el problema radial solo ve K).

    Con X = E - k/r = sqrt(B) w, w = sqrt(1 + K^2/r^2), k = q Qe, las condiciones
    R = R' = 0 dan la cuadratica   (B' - 2B/r) w^2 - (2 k sqrt(B)/r^2) w + 2B/r = 0.
    Devuelve dict con w, K, E, tdot, phidot (alrededor de J), Omega = phidot/tdot,
    v (velocidad local medida por el observador estatico) y gamma de Lorentz,
    o None si no hay solucion fisica (w >= 1, B > 0)."""
    m, q = p["m"], p["q"]
    k = q * p["Qe"] / m
    b, db = B(r, p), dB(r, p)
    if b <= 0:
        return None
    a2 = db - 2 * b / r
    a1 = -2 * k * np.sqrt(b) / r ** 2
    a0 = 2 * b / r
    if abs(a2) < 1e-15:
        ws = [-a0 / a1] if a1 != 0 else []
    else:
        disc = a1 ** 2 - 4 * a2 * a0
        if disc < 0:
            return None
        sq = np.sqrt(disc)
        ws = [(-a1 + sq) / (2 * a2), (-a1 - sq) / (2 * a2)]
    ws = [w for w in ws if w >= 1]
    if not ws:
        return None
    w = ws[0] if rama > 0 else ws[-1]
    K = r * np.sqrt(w ** 2 - 1)
    X = np.sqrt(b) * w
    E = k / r + X
    tdot = X / b
    Jm = np.sqrt(K ** 2 + (q * p["Qm"] / m) ** 2)      # |J| por unidad de masa
    phidot = Jm / r ** 2                              # giro uniforme alrededor de J (Cap. 4)
    sth = K / Jm if Jm > 0 else 1.0                   # sin(theta_c) = K/|J|
    cth = -(q * p["Qm"] / m) / Jm if Jm > 0 else 0.0  # cos(theta_c) = -qQm/|J|
    Om = phidot / tdot
    v = r * sth * Om / np.sqrt(b)                     # = K/(r w): velocidad local
    gL = 1 / np.sqrt(1 - v ** 2)                      # = w
    return dict(r=r, w=w, K=K, E=E, X=X, tdot=tdot, phidot=phidot, Om=Om, v=v, gL=gL,
                Jm=Jm, sth=sth, cth=cth, B=b)


def Rpp(r, E, K, p=DEF):
    """Segunda derivada (analitica) de R(r) = (E - k/r)^2 - B(1 + K^2/r^2); estable si R'' < 0."""
    k = p["q"] * p["Qe"] / p["m"]
    ddB = -4 * p["M"] / r ** 3 + 6 * p["Q"] ** 2 / r ** 4
    X = E - k / r
    return (2 * k ** 2 / r ** 4 - 4 * X * k / r ** 3 - ddB * (1 + K ** 2 / r ** 2)
            + 4 * dB(r, p) * K ** 2 / r ** 3 - 6 * B(r, p) * K ** 2 / r ** 4)


def estilo():
    import matplotlib as mpl
    mpl.use("Agg")
    from matplotlib import font_manager
    for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
        font_manager.fontManager.addfont(os.path.join(AQUI, "..", "..", "python", "fonts", f))
    mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12, "axes.grid": False,
                         "axes.titlesize": 13, "legend.frameon": False})


def guarda(fig, nombre):
    """Guarda PDF + PNG (reintenta: en este Windows a veces da OSError 22)."""
    import time
    for ext, kw in ((".pdf", {}), (".png", dict(dpi=200))):
        buf = io.BytesIO()
        fig.savefig(buf, format=ext[1:], bbox_inches="tight", **kw)
        for _ in range(20):
            try:
                with open(os.path.join(FIG, nombre + ext), "wb") as fh:
                    fh.write(buf.getvalue())
                break
            except OSError:
                time.sleep(0.3)
    print("  figura:", nombre)


def r_fotones(p=DEF):
    """Esfera de fotones de la metrica: r B' = 2 B (limite interior de la familia circular, w -> inf)."""
    f = lambda r: r * dB(r, p) - 2 * B(r, p)
    h = horizontes(p)
    xs = np.linspace(h[1] * 1.0001, r_estatico(p), 4000)
    v = f(xs)
    i = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0][0]
    return brentq(f, xs[i], xs[i + 1], xtol=1e-14)


def r_equilibrio(p=DEF):
    """Limite exterior de la familia (K -> 0, w -> 1): r^2 B' = 2 k sqrt(B) (carga en reposo)."""
    k = p["q"] * p["Qe"] / p["m"]
    f = lambda r: r ** 2 * dB(r, p) - 2 * k * np.sqrt(max(B(r, p), 0))
    h = horizontes(p)
    xs = np.linspace(r_fotones(p) * 1.0001, h[-1] * 0.9999, 20000)
    v = np.array([f(x) for x in xs])
    i = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0][-1]
    return brentq(f, xs[i], xs[i + 1], xtol=1e-13)


def familia(p=DEF, n=600, margen=1e-3):
    """Familia de orbitas circulares entre la esfera de fotones y el equilibrio estatico."""
    r1, r2 = r_fotones(p), r_equilibrio(p)
    rs = r1 + (r2 - r1) * (np.linspace(0, 1, n) ** 1.0) * (1 - 2 * margen) + (r2 - r1) * margen
    out = [circular(r, p) for r in rs]
    keys = out[0].keys()
    F = {k: np.array([o[k] for o in out]) for k in keys}
    F["Rpp"] = np.array([Rpp(o["r"], o["E"], o["K"], p) for o in out])
    return F


def isco_osco(p=DEF):
    """Bordes de la ventana estable (R'' = 0) sobre la familia circular."""
    F = familia(p, n=3000)
    s = np.sign(F["Rpp"])
    idx = np.where(s[:-1] != s[1:])[0]
    bordes = []
    for i in idx:
        g = lambda r: (lambda c: Rpp(r, c["E"], c["K"], p))(circular(r, p))
        bordes.append(brentq(g, F["r"][i], F["r"][i + 1], xtol=1e-10))
    return bordes


# constantes fisicas (SI) para ordenes de magnitud
G_N, C_L, E_CH, K_C = 6.67430e-11, 2.99792458e8, 1.602176634e-19, 8.9875517923e9
M_SUN, M_P, M_E = 1.98847e30, 1.67262192e-27, 9.1093837e-31


def epsilon(m_kg, M_sol):
    qhat = E_CH * np.sqrt(K_C / G_N) / m_kg
    return qhat ** 2 * m_kg / (M_sol * M_SUN), qhat


def t_M(M_sol):
    """Unidad de tiempo GM/c^3 en segundos."""
    return G_N * M_sol * M_SUN / C_L ** 3
