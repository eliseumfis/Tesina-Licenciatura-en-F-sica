# -*- coding: utf-8 -*-
"""Kerr-Newman dionico + quintaesencia (w = -2/3), metrica de Newman-Janis (Toshmatov et al. 2017):

    Sigma = r^2 + a^2 cos^2 th,   Delta = r^2 - 2 M r + a^2 + Q^2 - gamma r^3 = r^2 B(r) + a^2,
    A = -(Qe r/Sigma)(dt - a sin^2 dphi) + (Qm cos th/Sigma)(a dt - (r^2 + a^2) dphi).

Unidades M = 1: x = r/M, a -> a/M, Qh = Q/M (Q^2 = Qe^2 + Qm^2 en la metrica), k = q Qe/M
(acoplamiento de Coulomb de la particula, q carga especifica), G = gamma M.
Orbitas ecuatoriales: exigen q Qm = 0 (ver verificacion_rotacion_simbolica.py), asi que el
monopolo solo entra en la metrica a traves de Q^2.

Convenciones: L = 1/2 g xdot xdot + q A xdot,  p_t = -E,  p_phi = L,  P = p - q A = u (m = 1).
En el ecuador: A_t = -Qe/r, A_phi = a Qe/r, de modo que
    P_t = -E + k/r,   P_phi = L - a k/r,
    R(r) = [(r^2 + a^2) E - a L - k r]^2 - Delta [r^2 + (L - a E)^2],   Sigma^2 rdot^2 = R.
Frecuencias (medidas en el infinito, por unidad de t):
    Omega_phi = u^phi/u^t,  Omega_r^2 = -R''/(2 r^4 (u^t)^2),
    Omega_th^2 = [L^2 - a^2 (E^2 - 1)]/(r^4 (u^t)^2).
"""
import numpy as np

TSUN = 4.925490947e-6            # G M_sun / c^3 [s]
NU0 = 1/(2*np.pi*TSUN)           # 32312.5 Hz:  nu = NU0 * (Omega M) / (M/M_sun)


def Delta(x, a, Qh, G):
    return x**2 - 2*x + a**2 + Qh**2 - G*x**3


def horizontes(a, Qh, G):
    """Raices positivas de Delta = -G x^3 + x^2 - 2 x + a^2 + Qh^2 (ordenadas):
    (r_-, r_+, r_c) si G > 0, (r_-, r_+) si G = 0. Lista vacia/corta si no hay horizonte."""
    c0 = a**2 + Qh**2
    rr = np.roots([-G, 1, -2, c0]) if G > 0 else np.roots([1, -2, c0])
    return np.sort(rr[(abs(rr.imag) < 1e-10) & (rr.real > 0)].real)


def ergo(th, a, Qh, G):
    """Radios donde g_tt = 0: raices de -G x^3 + x^2 - 2x + Qh^2 + a^2 cos^2 th."""
    return horizontes(a*np.cos(th), Qh, G)


def metrica_ecuador(x, a, Qh, G):
    """(g_tt, g_tph, g_phph, g_rr) y sus derivadas en r, en th = pi/2."""
    D = Delta(x, a, Qh, G)
    dD = 2*x - 2 - 3*G*x**2
    mu = 2/x - Qh**2/x**2 + G*x            # 1 - B(r)
    dmu = -2/x**2 + 2*Qh**2/x**3 + G
    gtt, gtp, gpp = -(1 - mu), -a*mu, x**2 + a**2 + a**2*mu
    dgtt, dgtp, dgpp = dmu, -a*dmu, 2*x + a**2*dmu
    return (gtt, gtp, gpp, x**2/D), (dgtt, dgtp, dgpp), D, dD


def omegas_circulares(x, a, Qh, k, G):
    """Velocidades angulares Omega = dphi/dt de las orbitas circulares ecuatoriales en x.
    Equilibrio radial:  u^t (g_tt' + 2 g_tph' W + g_phph' W^2) = -2 q (A_t' + A_phi' W),
    con q A_t' = k/x^2, q A_phi' = -a k/x^2 y (u^t)^-2 = -(g_tt + 2 g_tph W + g_phph W^2).
    Al cuadrar queda una cuartica en W; se devuelven las raices que cumplen el signo y u^t real."""
    (gtt, gtp, gpp, _), (d0, d1, d2), _, _ = metrica_ecuador(x, a, Qh, G)
    f = np.array([d2, 2*d1, d0])                      # coeficientes (grado 2 -> 0)
    nn = -np.array([gpp, 2*gtp, gtt])                 # N(W) = 1/(u^t)^2
    h = np.array([-a*k, k])/x**2                      # q h(W) = k (1 - a W)/x^2
    if k == 0:
        cand = np.roots(f) if abs(d2) > 0 else np.array([])
    else:
        cand = np.roots(np.polysub(np.polymul(f, f), 4*np.polymul(np.polymul(h, h), nn)))
    out = []
    for W in cand:
        if abs(W.imag) > 1e-9*max(1, abs(W.real)):
            continue
        W = W.real
        N = np.polyval(nn, W)
        if N <= 0:
            continue
        if k != 0:      # descarta las raices espurias del cuadrado (signo opuesto)
            escala = (abs(d0) + abs(2*d1*W) + abs(d2*W**2))/np.sqrt(N) + 2*abs(k)*(1 + abs(a*W))/x**2
            if abs(np.polyval(f, W)/np.sqrt(N) + 2*np.polyval(h, W)) > 1e-8*escala:
                continue
        out.append(W)
    return sorted(out)


def estado(x, a, Qh, k, G, W):
    """(E, L, u^t, R'', Omega_phi, Omega_r^2, Omega_th^2) para la orbita circular de velocidad W."""
    (gtt, gtp, gpp, _), _, D, dD = metrica_ecuador(x, a, Qh, G)
    ut = 1/np.sqrt(-(gtt + 2*gtp*W + gpp*W**2))
    E = -ut*(gtt + gtp*W) + k/x                       # E = -p_t = -(u_t + q A_t)
    L = ut*(gtp + gpp*W) + a*k/x                      # L = u_phi + q A_phi
    # R''(x) con R = P^2 - Delta (x^2 + (L - aE)^2),  P = (x^2 + a^2) E - a L - k x
    P = (x**2 + a**2)*E - a*L - k*x
    dP, d2P = 2*x*E - k, 2*E
    C = L - a*E
    d2D = 2 - 6*G*x
    R2 = 2*dP**2 + 2*P*d2P - d2D*(x**2 + C**2) - 4*dD*x - 2*D
    Or2 = -R2/(2*x**4*ut**2)
    Ot2 = (L**2 - a**2*(E**2 - 1))/(x**4*ut**2)
    return E, L, ut, R2, W, Or2, Ot2


def circular(x, a, Qh, k, G, prograda=True):
    """Orbita circular ecuatorial (prograda: W > 0 para a >= 0). Devuelve el dict o None.
    Con k != 0 puede haber mas de una rama con el mismo sentido de giro: se toma la conectada
    con la orbita neutra (la de |W| mas cercano al kepleriano neutro)."""
    Ws = omegas_circulares(x, a, Qh, k, G)
    Ws = [W for W in Ws if (W > 0) == prograda]
    if not Ws:
        return None
    if len(Ws) > 1:
        W0 = omegas_circulares(x, a, Qh, 0., G)
        W0 = [w for w in W0 if (w > 0) == prograda]
        ref = W0[0] if W0 else Ws[0]
        Ws = sorted(Ws, key=lambda w: abs(w - ref))
    E, L, ut, R2, Op, Or2, Ot2 = estado(x, a, Qh, k, G, Ws[0])
    return dict(E=E, L=L, ut=ut, R2=R2, Op=Op, Or2=Or2, Ot2=Ot2)


def fisico(x, a, Qh, G):
    """x fuera del horizonte de eventos r_+ y dentro del cosmologico r_c."""
    h = horizontes(a, Qh, G)
    if G > 0:
        return len(h) >= 2 and h[-2] < x < h[-1]
    return len(h) >= 1 and x > h[-1]


def frecuencias_orbita(x, a, Qh=0., k=0., G=0.):
    """(Omega_phi, Omega_r, Omega_th) en unidades de 1/M para la orbita prograda estable en x,
    o None (sin orbita, inestable o fuera de la region fisica)."""
    if not fisico(x, a, Qh, G):
        return None
    c = circular(x, a, Qh, k, G)
    if c is None or c["Or2"] <= 0 or c["Ot2"] <= 0:
        return None
    return c["Op"], np.sqrt(c["Or2"]), np.sqrt(c["Ot2"])


def frecuencias(M, x, a, Qh=0., k=0., G=0.):
    """Modelo de precesion relativista en Hz:
    nu_U = nu_phi,  nu_L = nu_per = nu_phi - nu_r,  nu_C = nu_nod = nu_phi - nu_th."""
    f = frecuencias_orbita(x, a, Qh, k, G)
    if f is None:
        return None
    Op, Or, Ot = f
    return NU0*Op/M, NU0*(Op - Or)/M, NU0*(Op - Ot)/M


def isco(a, Qh=0., k=0., G=0., xmax=60., n=1200, prograda=True):
    """ISCO interior: primer radio (desde el horizonte) donde Omega_r^2 pasa de < 0 a > 0.
    Devuelve (x_isco, x_osco): con quintaesencia hay ademas un radio exterior de estabilidad."""
    from scipy.optimize import brentq
    h = horizontes(a, Qh, G)
    if len(h) < (2 if G > 0 else 1):
        return None, None
    x0 = h[-2] if G > 0 else h[-1]
    x1 = min(h[-1], xmax) if G > 0 else xmax

    def f(x):
        c = circular(x, a, Qh, k, G, prograda)
        return np.nan if c is None else c["Or2"]
    xs = np.linspace(x0*(1 + 1e-6) + 1e-6, x1*(1 - 1e-6), n)
    v = np.array([f(x) for x in xs])
    cambios = []
    for i in range(n - 1):
        if np.isfinite(v[i]) and np.isfinite(v[i + 1]) and v[i]*v[i + 1] < 0:
            cambios.append((brentq(f, xs[i], xs[i + 1], xtol=1e-13), v[i] < 0))
    xin = next((c for c, sube in cambios if sube), None)
    xout = next((c for c, sube in cambios if not sube and (xin is None or c > xin)), None)
    return xin, xout


# --------------------------------------------------------------------- formulas cerradas (Kerr)
def kerr_frecuencias(x, a):
    """Kerr (M = 1), prograda: Omega_phi, Omega_r, Omega_th (Okazaki et al. 1987)."""
    Op = 1/(x**1.5 + a)
    return Op, Op*np.sqrt(1 - 6/x + 8*a/x**1.5 - 3*a**2/x**2), Op*np.sqrt(1 - 4*a/x**1.5 + 3*a**2/x**2)


def kerr_isco(a):
    """Bardeen, Press & Teukolsky (1972), prograda."""
    Z1 = 1 + (1 - a**2)**(1/3)*((1 + a)**(1/3) + (1 - a)**(1/3))
    Z2 = np.sqrt(3*a**2 + Z1**2)
    return 3 + Z2 - np.sqrt((3 - Z1)*(3 + Z1 + 2*Z2))
