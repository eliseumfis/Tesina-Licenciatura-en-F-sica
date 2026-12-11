# -*- coding: utf-8 -*-
"""Funciones numericas del documento AP1 (las usan verificacion.py y figuras_ap1.py)."""
import numpy as np
from scipy import integrate
import comun as C


def Lz_bola_analitico(R, a, qq=1.0, gg=1.0):
    return np.where(R > a, -qq * gg * (1 - 2 * a / (3 * R)), -qq * gg * R**2 / (3 * a**2))

def Lz_bola_numerico(R, a, qq=1.0, gg=1.0):
    """Cuadratura directa de (1/4pi) int r x (E x B) en la bola |x| < R (coordenadas esfericas)."""
    def integrando(th, r):
        # densidad de L_z integrada en phi: (g/4pi) * 2pi * [ E_z - rhat_z (rhat.E) ] / r * r^2 sin th
        st, ct = np.sin(th), np.cos(th)
        # campo de la carga en (0,0,a) en el punto (r st, 0, r ct)
        dx, dz = r * st, r * ct - a
        d3 = (dx**2 + dz**2) ** 1.5
        Ex, Ez = qq * dx / d3, qq * dz / d3
        rE = st * Ex + ct * Ez
        return gg / 2 * (Ez - ct * rE) * r * st
    pts = [a] if R > a else None
    val = 0.0
    # dividir en r para tratar la singularidad integrable en r = a, th = 0
    lims = [0, min(R, a)] + ([a, R] if R > a else [])
    for i in range(0, len(lims) - 1, 1 if R <= a else 1):
        r0, r1 = lims[i], lims[i + 1]
        if r1 <= r0:
            continue
        v, _ = integrate.dblquad(integrando, r0, r1, 0, np.pi, epsabs=1e-10, epsrel=1e-8)
        val += v
    return val


def green_l1(r0, p, n=4000):
    """Resuelve (r^2 Phi')' - 2 Phi / B = -3 q delta(r - r0), Phi(r+) = Phi(r++) = 0.
    Devuelve (r, Phi(r)) y los flujos de dipolo D(r_h) = r^2 Phi'(r_h) en ambos horizontes."""
    h = C.horizontes(p)
    rp, rpp = h[1], (h[2] if len(h) > 2 else None)
    qq = p["q"]

    def rhs(rv, yv):
        return [yv[1] / rv**2, 2 * yv[0] / C.B(rv, p)]     # y = (Phi, r^2 Phi')

    def desde_horizonte(rh, signo, r_fin):
        # cerca de un horizonte simple, Phi ~ c (r - rh): r^2 Phi' -> rh^2 c ; usar arranque en serie
        eps = 1e-7 * rh
        r_ini = rh + signo * eps
        # termino de 2o orden: (r^2 Phi')' = 2 Phi / B ~ 2 c (r - rh)/(B'(rh)(r - rh)) = 2c/B'(rh)
        Bp = C.dB(rh, p)
        y0 = [eps * signo, rh**2 + 2 / Bp * eps * signo]
        s = integrate.solve_ivp(rhs, (r_ini, r_fin), y0, rtol=1e-12, atol=1e-14, dense_output=True)
        return s

    sin_ = desde_horizonte(rp, +1, r0)
    if rpp is not None:
        sout = desde_horizonte(rpp, -1, r0)
    else:
        raise ValueError("sin horizonte cosmologico")
    # empalme: Phi continua, salto de r^2 Phi' = -3 q
    a_in, b_in = sin_.y[0, -1], sin_.y[1, -1]
    a_out, b_out = sout.y[0, -1], sout.y[1, -1]
    # c1 * a_in = c2 * a_out ;  c2 * b_out - c1 * b_in = -3 q
    Mx = np.array([[a_in, -a_out], [-b_in, b_out]])
    c1, c2 = np.linalg.solve(Mx, [0.0, -3 * qq])
    D_mas = c1 * rp**2            # r^2 Phi' en r+  (ambas soluciones arrancan con Phi' = 1)
    D_cos = c2 * rpp**2           # r^2 Phi' en r++
    return dict(sin=sin_, sout=sout, c1=c1, c2=c2, rp=rp, rpp=rpp, D_mas=D_mas, D_cos=D_cos)


def Jfield_curvo(r0, p):
    G = green_l1(r0, p)
    # J_z^campo = -(2 Qm/3) int Phi_1 / B dr ;  identidad: = -q Qm - (Qm/3)[r^2 Phi_1']_{r+}^{r++}
    f_in = lambda rv: G["c1"] * G["sin"].sol(rv)[0] / C.B(rv, p)
    f_out = lambda rv: G["c2"] * G["sout"].sol(rv)[0] / C.B(rv, p)
    I1, _ = integrate.quad(f_in, G["rp"] * (1 + 1e-7), r0, limit=400, epsabs=1e-12)
    I2, _ = integrate.quad(f_out, r0, G["rpp"] * (1 - 1e-7), limit=400, epsabs=1e-12)
    Jz_int = -(2 * p["Qm"] / 3) * (I1 + I2)
    Jz_id = -p["q"] * p["Qm"] - (p["Qm"] / 3) * (G["D_cos"] - G["D_mas"])
    return Jz_int, Jz_id, G



def kappa_schw(r0, M=1.0):
    """Fraccion exacta en el horizonte de Schwarzschild: kappa_+ = Phi_out(r0)/M."""
    return ((r0 - 2 * M) * np.log(1 - 2 * M / r0) + 2 * M - 2 * M**2 / r0) / M
