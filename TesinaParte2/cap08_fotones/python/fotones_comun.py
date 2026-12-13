# -*- coding: utf-8 -*-
"""
Funciones comunes de TesinaParte2/cap08_fotones/python/:
geometría B(r) = 1 - 2M/r + Q^2/r^2 - gamma r, horizontes, esfera de fotones,
parámetro de impacto crítico y estilo de figuras (EB Garamond + mathtext, sin grillas).
"""
import os
import numpy as np
import mpmath as mp
import matplotlib as mpl
from matplotlib import font_manager

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(AQUI, "..", "..", ".."))       # raíz del repositorio
OUT = os.path.join(os.path.dirname(AQUI), "graficos")                # TesinaParte2/cap08_fotones/graficos
FONTS = os.path.join(RAIZ, "python", "fonts")


def estilo():
    for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
        p = os.path.join(FONTS, f)
        if os.path.exists(p):
            font_manager.fontManager.addfont(p)
    mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12, "axes.labelsize": 13,
                         "legend.fontsize": 10.5, "xtick.direction": "in", "ytick.direction": "in",
                         "axes.grid": False})


def guardar(fig, nombre):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{nombre}.{ext}"), dpi=220, bbox_inches="tight")
    print(f"Figura: TesinaParte2/cap08_fotones/graficos/{nombre}.{{pdf,png}}")


# ----------------------------------------------------------------------------
# Geometría
# ----------------------------------------------------------------------------
def B(r, M=1.0, Q=0.3, g=0.001):
    return 1 - 2*M/r + Q**2/r**2 - g*r


def Bp(r, M=1.0, Q=0.3, g=0.001):
    return 2*M/r**2 - 2*Q**2/r**3 - g


def horizontes(M=1.0, Q=0.3, g=0.001):
    """Raíces positivas de r^2 B = -g r^3 + r^2 - 2Mr + Q^2 (de menor a mayor).
    Con g = 0 se devuelve (r_-, r_+, inf)."""
    if g == 0:
        d = np.sqrt(M**2 - Q**2)
        return M - d, M + d, np.inf
    raices = mp.polyroots([-g, 1, -2*M, Q**2], maxsteps=200, extraprec=60)
    rr = sorted(float(mp.re(x)) for x in raices if abs(mp.im(x)) < 1e-20 and mp.re(x) > 0)
    if len(rr) == 3:
        return tuple(rr)
    if len(rr) == 2:            # Q = 0: r_- = 0 es raíz de r^2 B / r ... se reporta 0
        return (0.0, rr[0], rr[1])
    raise ValueError(f"horizontes: raíces {raices}")


def r_fotones(M=1.0, Q=0.3, g=0.001):
    """Esfera de fotones: 2B - rB' = 0  <=>  -g r^3 + 2 r^2 - 6 M r + 4 Q^2 = 0 (rama exterior)."""
    raices = np.roots([-g, 2.0, -6*M, 4*Q**2]) if g else np.roots([2.0, -6*M, 4*Q**2])
    rh = horizontes(M, Q, g)[1]
    rr = sorted(x.real for x in raices if abs(x.imag) < 1e-12 and rh < x.real < 50*M)
    return rr[0]


def b_critico(M=1.0, Q=0.3, g=0.001):
    rp = r_fotones(M, Q, g)
    return rp/np.sqrt(B(rp, M, Q, g))


def r_estatico(M=1.0, Q=0.3, g=0.001):
    """Radio donde B'(r) = 0 (máximo de B en la región estática): g r^3 - 2 M r + 2 Q^2 = 0."""
    if g == 0:
        return np.inf
    raices = np.roots([g, 0.0, -2*M, 2*Q**2])
    rr = sorted(x.real for x in raices if abs(x.imag) < 1e-12 and x.real > 2*M)
    return rr[-1]
