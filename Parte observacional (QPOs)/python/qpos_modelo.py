# -*- coding: utf-8 -*-
"""Modelo de precesion relativista (RP) para los QPOs gemelos de alta frecuencia en el
agujero negro RN + quintaesencia (w = -2/3) con particula cargada (Qm = 0).

Unidades M = 1:  x = r/M,  Qh = Q/M,  k = qQ/M (q carga especifica),  G = gamma M.
nu_U = nu_phi,  nu_L = nu_phi - nu_r  (Stella & Vietri 1998/1999).
Formulas verificadas en verificacion_qpos.py.
"""
import numpy as np

TSUN = 4.925490947e-6            # G M_sun / c^3 [s]
NU0 = 1/(2*np.pi*TSUN)           # 32312.5 Hz: nu = NU0 * (Omega M) / (M/M_sun)

# Stefanov & Tasheva (2022), Tabla 1 (frecuencias de Remillard et al. 2002, McClintock et al. 2006,
# Motta et al. 2014; masas de Reid et al. 2014, Orosz et al. 2011, Beer & Podsiadlowski 2002)
FUENTES = {
    "GRO J1655-40":  dict(nuU=441., snuU=2., nuL=298., snuL=4., M=5.4, sMm=0.3, sMp=0.3),
    "XTE J1550-564": dict(nuU=276., snuU=3., nuL=184., snuL=5., M=9.1, sMm=0.6, sMp=0.6),
    "GRS 1915+105":  dict(nuU=168., snuU=3., nuL=113., snuL=5., M=12.4, sMm=1.8, sMp=2.0),
}


def horizontes(Qh, G):
    """Raices positivas de x^2 B(x) = -G x^3 + x^2 - 2x + Qh^2 (ordenadas)."""
    rr = np.roots([-G, 1, -2, Qh**2]) if G > 0 else np.roots([1, -2, Qh**2])
    rr = np.sort(rr[(abs(rr.imag) < 1e-12) & (rr.real > 0)].real)
    return rr


def circular(x, Qh, k, G):
    """Orbita circular estable en x. Devuelve (E, J, Omega_phi, Omega_r) o None."""
    Bx = 1 - 2/x + Qh**2/x**2 - G*x
    if Bx <= 0:
        return None
    dB = 2/x**2 - 2*Qh**2/x**3 - G
    a = dB - 2*Bx/x; be = -2*k*np.sqrt(Bx)/x**2; c = 2*Bx/x
    if a >= 0:
        return None
    ww = (-be - np.sqrt(be**2 - 4*a*c))/(2*a)
    if ww <= 1:
        return None
    Xv = np.sqrt(Bx)*ww; Ev = Xv + k/x; Jv = x*np.sqrt(ww**2 - 1)
    R2 = 2*(2 - 2*Ev*k + G*Jv**2)/x**3 + 6*(k**2 - Jv**2 - Qh**2)/x**4 + 24*Jv**2/x**5 - 20*Qh**2*Jv**2/x**6
    if R2 >= 0:
        return None
    return Ev, Jv, Jv*Bx/(x**2*Xv), np.sqrt(-R2/2)*Bx/Xv


def fisico(x, Qh, G):
    """x fuera del horizonte de eventos r_+ y dentro del cosmologico r_++."""
    h = horizontes(Qh, G)
    if G > 0:
        return len(h) >= 2 and h[-2] < x < h[-1]
    return len(h) >= 1 and x > h[-1]


def frecuencias(M, x, Qh=0., k=0., G=0.):
    """(nu_U, nu_L) en Hz, o None."""
    if not fisico(x, Qh, G):
        return None
    c = circular(x, Qh, k, G)
    if c is None:
        return None
    _, _, Op, Or = c
    return NU0*Op/M, NU0*(Op - Or)/M
