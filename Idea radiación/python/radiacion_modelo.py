# -*- coding: utf-8 -*-
"""Formulas cerradas (verificadas en verificacion_radiacion.py) para la reaccion de radiacion de
una carga en orbita circular ecuatorial del agujero negro RN + quintaesencia (w = -2/3).

Unidades G = c = 1, M = 1 salvo que se diga, m = 1:
  q  carga especifica,  k = qQ,  Qh = Q/M,  G = gamma M,
  eps = q_fis^2/(m M) = q^2 (m/M)   (intensidad de la autofuerza).

Orbita circular de radio r (Cap. 8 / QPOs): w = sqrt(1 + J^2/r^2) es la raiz de
a w^2 + beta w + c = 0, a = B' - 2B/r, beta = -2 k sqrt(B)/r^2, c = 2B/r;
E = sqrt(B) w + k/r,  u^t = w/sqrt(B),  u^phi = J/r^2,  Omega = u^phi/u^t.

Perdidas (por unidad de masa, en tiempo propio tau):
  dE/dtau|LL  = (2/3) eps k B J^2/r^5 (1 - k u^t/r)                         [ec. R.20]
  dE/dtau|Ric = (1/3) eps (J^2/r^2) (2 Qh^2/r^4 + G/r) B u^t                [ec. R.22]
  dE/dt|dip   = -(2/3) eps Omega^4 r^2      (Larmor dipolar, local + cola) [ec. R.27]
y dJ = dE/Omega en todos los casos (u . f = 0).
"""
import numpy as np
from scipy.optimize import brentq

# ---------------------------------------------------------------- constantes fisicas (SI)
G_N = 6.67430e-11
C = 2.99792458e8
E_CH = 1.602176634e-19
K_C = 8.9875517923e9             # 1/(4 pi eps0)
M_SUN = 1.98847e30
M_P = 1.67262192e-27
M_E = 9.1093837e-31
TSUN = G_N*M_SUN/C**3            # 4.9255e-6 s
ANIO = 3.15576e7


def carga_especifica(qc, m):
    """q/m adimensional (unidades geometrizadas gaussianas): q/(m sqrt(4 pi eps0 G))."""
    return qc*np.sqrt(K_C/G_N)/m


def epsilon(qc, m, M_solar):
    """eps = (q/m)^2 (m/M)."""
    return carga_especifica(qc, m)**2*m/(M_solar*M_SUN)


# ---------------------------------------------------------------- orbitas circulares
def Bf(r, Qh, G):
    return 1 - 2/r + Qh**2/r**2 - G*r


def dBf(r, Qh, G):
    return 2/r**2 - 2*Qh**2/r**3 - G


def circular(r, k, Qh=0., G=0.):
    """(E, J, ut, uph, Omega) de la orbita circular (sin chequear estabilidad) o None."""
    B = Bf(r, Qh, G)
    if B <= 0:
        return None
    a = dBf(r, Qh, G) - 2*B/r; be = -2*k*np.sqrt(B)/r**2; c = 2*B/r
    if a >= 0:
        return None
    disc = be**2 - 4*a*c
    if disc < 0:
        return None
    w = (-be - np.sqrt(disc))/(2*a)
    if w <= 1:
        return None
    J = r*np.sqrt(w**2 - 1); ut = w/np.sqrt(B); uph = J/r**2
    return np.sqrt(B)*w + k/r, J, ut, uph, uph/ut


def R2(r, k, Qh, G):
    """R''(r) en la orbita circular (ec. 8.5 con m = M = 1). Estable si < 0."""
    c = circular(r, k, Qh, G)
    if c is None:
        return np.nan
    E, J = c[0], c[1]
    return (2*(2 - 2*E*k + G*J**2)/r**3 + 6*(k**2 - J**2 - Qh**2)/r**4 + 24*J**2/r**5
            - 20*Qh**2*J**2/r**6)


def isco(k, Qh=0., G=0., rmax=60.):
    """Radio interior de estabilidad marginal (R'' = 0), buscando desde afuera hacia adentro."""
    xs = np.linspace(rmax, 1.05, 6000)
    v = np.array([R2(x, k, Qh, G) for x in xs])
    for i in range(len(xs) - 1):
        if np.isfinite(v[i]) and v[i] < 0 and not (np.isfinite(v[i+1]) and v[i+1] < 0):
            if np.isfinite(v[i+1]):
                return brentq(lambda x: R2(x, k, Qh, G), xs[i+1], xs[i], xtol=1e-13)
            # sin orbita circular mas adentro: el borde es donde deja de existir
            return brentq(lambda x: 1. if circular(x, k, Qh, G) is None else -1., xs[i+1], xs[i], xtol=1e-12)
    return np.nan


def dEc_dr(r, k, Qh=0., G=0., h=1e-6):
    return (circular(r + h, k, Qh, G)[0] - circular(r - h, k, Qh, G)[0])/(2*h)


# ---------------------------------------------------------------- perdidas
def dEdtau_LL(r, k, Qh=0., G=0., eps=1.):
    E, J, ut, uph, Om = circular(r, k, Qh, G)
    B = Bf(r, Qh, G)
    return 2/3*eps*k*B*J**2/r**5*(1 - k*ut/r)


def dEdtau_Ric(r, k, Qh=0., G=0., eps=1.):
    E, J, ut, uph, Om = circular(r, k, Qh, G)
    B = Bf(r, Qh, G)
    return 1/3*eps*J**2/r**2*(2*Qh**2/r**4 + G/r)*B*ut


def dEdt(r, k, Qh=0., G=0., eps=1., modelo="LL"):
    """Tasa dE/dt (tiempo coordenado = tiempo de un observador lejano)."""
    c = circular(r, k, Qh, G)
    ut, Om = c[2], c[4]
    if modelo == "LL":
        return dEdtau_LL(r, k, Qh, G, eps)/ut
    if modelo == "LL+Ric":
        return (dEdtau_LL(r, k, Qh, G, eps) + dEdtau_Ric(r, k, Qh, G, eps))/ut
    if modelo == "dip":
        return -2/3*eps*Om**4*r**2
    raise ValueError(modelo)


def drdt(r, k, Qh=0., G=0., eps=1., modelo="LL"):
    return dEdt(r, k, Qh, G, eps, modelo)/dEc_dr(r, k, Qh, G)


def t_inspiral(r0, k, Qh=0., G=0., eps=1., modelo="LL", n=4000):
    """T = int_{r_isco}^{r0} (dE_c/dr) / |dE/dt| dr  (en unidades de M, por eps dado).
    Cambio de variable r = ri + (r0-ri) s^2 para suavizar el borde (dE_c/dr ~ sqrt... -> 0)."""
    ri = isco(k, Qh, G)
    s = np.linspace(0, 1, n + 1)[1:]
    rr = ri + (r0 - ri)*s**2
    f = np.array([-dEc_dr(x, k, Qh, G)/dEdt(x, k, Qh, G, eps, modelo) for x in rr])
    jac = 2*(r0 - ri)*s
    integrando = np.concatenate([[0.], f*jac])
    return np.trapezoid(integrando, np.concatenate([[0.], s])), ri
