#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
visualizaciones_dionico.py
==========================
Figuras de calidad publicación y animaciones para la tesina
"Movimiento de partículas cargadas en un agujero negro diónico rodeado por
quintaesencia" (M. Jélvez, 2026).

Cada figura muestra el mecanismo de una fórmula de la tesina y lleva su
verificación numérica impresa en el propio gráfico.

Figuras (PNG, carpeta ./salida/figuras):
  T1  Horizontes: B(r), Cardano trigonométrico (2.36–2.39) y diagrama (γ, Q) con extremales (2.41–2.43)
  T2  Potencial V± (3.21) y raíces de P5 (7.6); ¿depende el sector radial de Qm? (A.22)
  T3  Vector de Poincaré y cono invariante (4.16–4.24), banda θ1,2 (5.7) y θ(λ) (5.16)
  T4  φ(λ) cerrada (6.14) vs cuadratura; avance de φ por período de nutación
  T5  Sector temporal: residuos (6.31–6.39), identidades (6.21–6.23) y t(r) Lauricella (6.48)
  T6  Caída radial K = 0: P3 (7.10), raíces trigonométricas (7.33), séxtica (7.35)
  T7  λ(r) con Lauricella F_D^(4) (7.57) vs cuadratura; r(λ) y órbitas proyectadas
  T8  Precesión del periastro (8.4–8.7) y límite de Schwarzschild (A.44–A.46)
  T9  Deflexión ultrarrelativista (8.8–8.70), resolvente Λ (8.24) y límite de campo débil (A.37)
  T10 Fotones (A.5): OFK, OSK, órbitas críticas y zona de captura (A.68–A.78)
  P1  Póster resumen: la cadena HJ → 𝒥 → θ → φ → t → r → observables

Animaciones (GIF + MP4, carpeta ./salida/animaciones):
  A1  Promedio temporal sobre el cono: ⟨dφ/dλ⟩ → 𝒥 y ⟨cos θ⟩ → ξ0
  A2  Barrido de energía E a través de la barrera E_U (K = 4): V₊ y órbita proyectada
  A3  Barrido de la carga q: apertura del cono θc(q) y banda θ1,2

Uso:
  python visualizaciones_dionico.py            → todo (chequeos + figuras + animaciones)
  python visualizaciones_dionico.py T3 A1      → sólo esas
  python visualizaciones_dionico.py chequeos   → sólo la tabla de verificación

Dependencias: numpy, scipy, matplotlib, pillow (ffmpeg opcional para MP4).
Estilo: texto en EB Garamond, matemática en mathtext, sin grillas (estilo fijado
para la tesina). Parámetros por defecto: M=1, Qe=0.48, Qm=0.64 (Q=0.8),
γ=0.05, m=1, q=0.5, K=4, J=3.
"""
import os
import sys
import glob
import shutil
import warnings
import subprocess
import numpy as np
from scipy import integrate, optimize, special
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyArrowPatch
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401  (registra la proyección 3D)

# ----------------------------------------------------------------------------
# Estilo
# ----------------------------------------------------------------------------
for _f in glob.glob(os.path.expanduser("~/.fonts/*aramond*.ttf")) + \
          glob.glob(os.path.expanduser("~/.fonts/ebg*.ttf")):
    try:
        font_manager.fontManager.addfont(_f)
    except Exception:
        pass

C = dict(
    ink="#1B2430", ink2="#4A5563", ink3="#8A93A0", rule="#C9CFD6",
    bg="#FFFFFF", pos="#2F6DB5", neg="#C2453D", mid="#9AA1A9",
    s1="#2F6DB5", s2="#C2691A", s3="#16907F", s4="#8E5BB5",
    shade="#E9ECF0", forb="#F3E3E1",
)
SERIES = [C["s1"], C["s2"], C["s3"], C["s4"]]

plt.rcParams.update({
    "font.family": "EB Garamond",
    "font.size": 11.5,
    "axes.titlesize": 12.5,
    "axes.labelsize": 12,
    "axes.edgecolor": C["ink2"],
    "axes.labelcolor": C["ink"],
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": False,
    "xtick.color": C["ink2"], "ytick.color": C["ink2"],
    "text.color": C["ink"],
    "legend.frameon": False,
    "legend.fontsize": 10.5,
    "lines.linewidth": 1.8,
    "savefig.dpi": 150,
    "savefig.bbox": "tight",
    "figure.facecolor": "white",
})

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "salida")
FIG = os.path.join(OUT, "figuras")
ANI = os.path.join(OUT, "animaciones")

# ----------------------------------------------------------------------------
# Parámetros por defecto
# ----------------------------------------------------------------------------
P0 = dict(M=1.0, Qe=0.48, Qm=0.64, g=0.05, m=1.0, q=0.5, K=4.0, J=3.0)
P0["Q"] = float(np.hypot(P0["Qe"], P0["Qm"]))


# ----------------------------------------------------------------------------
# Núcleo: geometría (Cap. 2)
# ----------------------------------------------------------------------------
def lapse(r, M=1.0, Q=0.8, g=0.05):
    """B(r) = 1 − 2M/r + Q²/r² − γ r   (ec. 2.32)."""
    return 1 - 2 * M / r + Q**2 / r**2 - g * r


def horizons_cardano(M=1.0, Q=0.8, g=0.05):
    """r−, r+, r++ por la forma trigonométrica de Cardano (ecs. 2.36–2.39)."""
    rg = 1 / (3 * g)
    chi = np.sqrt(1 - 2 * M / rg)
    X0 = np.arccos((rg**2 - 3 * M * rg + 1.5 * Q**2) / (rg**2 * chi**3)) / 3
    Rpp = 1 + 2 * chi * np.cos(X0)
    Rp = 1 + np.sqrt(3) * chi * np.sin(X0) - chi * np.cos(X0)
    Rm = 1 - np.sqrt(3) * chi * np.sin(X0) - chi * np.cos(X0)
    return np.array([Rm, Rp, Rpp]) * rg


def horizons_numeric(M=1.0, Q=0.8, g=0.05):
    """Raíces positivas reales de r²B(r) = −γr³ + r² − 2Mr + Q² (numpy)."""
    rr = np.roots([-g, 1, -2 * M, Q**2])
    rr = np.sort(rr[np.abs(rr.imag) < 1e-9].real)
    return rr[rr > 0]


def gamma2_extremal(Q, M=1.0):
    """γ₂(Q) para el agujero negro extremo r+ = r++ (ec. 2.43)."""
    return 2 / (27 * Q**4) * (9 * M * Q**2 - 8 * M**3 + (4 * M**2 - 3 * Q**2) ** 1.5)


# ----------------------------------------------------------------------------
# Núcleo: dinámica radial (Caps. 3 y 7)
# ----------------------------------------------------------------------------
def Vpm(r, K, sign=+1, M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5):
    """V±(r) = qQe/r ± √(B (m² + K²/r²))   (ec. 3.21)."""
    return q * Qe / r + sign * np.sqrt(np.maximum(lapse(r, M, Q, g) * (m**2 + K**2 / r**2), 0))


def P5_coef(E, K, M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5):
    """Coeficientes [a5..a0] de P5(r) (ecs. 7.6 y 7.38–7.43)."""
    return np.array([m**2 * g, E**2 - m**2, 2 * m**2 * M + K**2 * g - 2 * E * q * Qe,
                     q**2 * Qe**2 - m**2 * Q**2 - K**2, 2 * M * K**2, -K**2 * Q**2])


def P3_coef(E, M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5):
    """Coeficientes [a3..a0] de P3(r) para K = 0 (ecs. 7.10, 7.13)."""
    return np.array([m**2 * g, E**2 - m**2, 2 * m**2 * M - 2 * E * q * Qe, -m**2 * Q**2 + q**2 * Qe**2])


def P3_trig_roots(E, M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5):
    """Tres raíces reales de P3 vía (7.31)–(7.33); NaN si Δ < 0."""
    a2 = E**2 - m**2
    w = m**2 * M - E * q * Qe
    Xi = (2 * a2**2 - 12 * m**2 * g * w) / 3
    chi = 18 * m**2 * g * a2 * w - 2 * a2**3 - 27 * m**4 * g**2 * (q**2 * Qe**2 - m**2 * Q**2)
    if Xi <= 0:
        return np.full(3, np.nan)
    arg = np.sqrt(6) * chi / (9 * Xi**1.5)
    if abs(arg) > 1:
        return np.full(3, np.nan)
    return np.sort([2 / (m**2 * g) * np.sqrt(Xi / 6) * np.cos(np.arccos(arg) / 3 - 2 * np.pi * k / 3)
                    - a2 / (3 * m**2 * g) for k in range(3)])


def sextic_coef(M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5):
    """Polinomio de grado 6 cuyas raíces contienen r_U (ec. 7.35, K = 0)."""
    return np.array([g**2 * m**2, 0, -4 * M * m**2 * g, 4 * g * (Q**2 * m**2 + q**2 * Qe**2),
                     4 * (M**2 * m**2 - q**2 * Qe**2), 8 * M * (q**2 * Qe**2 - m**2 * Q**2),
                     4 * Q**2 * (Q**2 * m**2 - q**2 * Qe**2)])


def barrier(K, rmin, rmax, **kw):
    """Máximo local de V₊ en (rmin, rmax): (r_U, E_U)."""
    rs = np.linspace(rmin, rmax, 20001)
    v = Vpm(rs, K, **kw)
    i = np.argmax(v[1:-1]) + 1
    res = optimize.minimize_scalar(lambda r: -Vpm(r, K, **kw), bounds=(rs[i - 1], rs[i + 1]), method="bounded",
                                   options=dict(xatol=1e-12))
    return res.x, -res.fun


# ----------------------------------------------------------------------------
# Núcleo: sector angular (Caps. 4–6)
# ----------------------------------------------------------------------------
def poincare(K=4.0, J=3.0, q=0.5, Qm=0.64):
    """Constantes del sector angular: 𝒥, ξ0, A, θ1, θ2, θc (ecs. 4.18, 4.24, 5.7, 5.10)."""
    Jc = np.sqrt(K**2 + (q * Qm) ** 2)
    xi0 = -q * Qm * J / Jc**2
    A = K * np.sqrt(max(Jc**2 - J**2, 0.0)) / Jc**2
    return dict(Jc=Jc, xi0=xi0, A=A, th1=np.arccos(np.clip(xi0 + A, -1, 1)),
                th2=np.arccos(np.clip(xi0 - A, -1, 1)), thc=np.arccos(-q * Qm / Jc))


def theta_of_lambda(lam, K=4.0, J=3.0, q=0.5, Qm=0.64, lam0=0.0):
    """θ(λ) = arccos[ξ0 + A cos 𝒥(λ − λ0)]   (ec. 5.16)."""
    p = poincare(K, J, q, Qm)
    return np.arccos(p["xi0"] + p["A"] * np.cos(p["Jc"] * (lam - lam0)))


def _atan_tan_unwrapped(c, psi):
    """arctan(c·tan(ψ/2)) continuado a través de las ramas (ψ = π, 3π, …).
    Identidad usada: arctan(c tan x) = x + arctan[(c−1) sin x cos x / (cos²x + c sin²x)],
    cuyo segundo término es continuo para c > 0 (denominador siempre positivo)."""
    x = psi / 2
    return x + np.arctan((c - 1) * np.sin(x) * np.cos(x) / (np.cos(x)**2 + c * np.sin(x)**2))


def phi_of_lambda(lam, K=4.0, J=3.0, q=0.5, Qm=0.64, lam0=0.0, unwrap=True):
    """φ(λ) − φ(λ0) en forma cerrada (ecs. 6.12–6.14), con desenrollado de rama."""
    p = poincare(K, J, q, Qm)
    Jc, xi0, A = p["Jc"], p["xi0"], p["A"]
    am, ap = 1 - xi0, 1 + xi0
    psi = Jc * (lam - lam0)
    f = _atan_tan_unwrapped if unwrap else (lambda c, s: np.arctan(c * np.tan(s / 2)))
    return ((J + q * Qm) / (Jc * np.sqrt(am**2 - A**2)) * f(np.sqrt((am + A) / (am - A)), psi)
            + (J - q * Qm) / (Jc * np.sqrt(ap**2 - A**2)) * f(np.sqrt((ap - A) / (ap + A)), psi))


def dphi_dlambda(lam, K=4.0, J=3.0, q=0.5, Qm=0.64):
    """dφ/dλ = (J + qQm ξ)/(1 − ξ²)   (ec. 6.1)."""
    xi = np.cos(theta_of_lambda(lam, K, J, q, Qm))
    return (J + q * Qm * xi) / (1 - xi**2)


def poincare_vector(lam, K=4.0, J=3.0, q=0.5, Qm=0.64):
    """r̂(λ), L⃗(λ) y 𝒥⃗ = L⃗ − qQm r̂ construidos sólo con las formas cerradas θ(λ), φ(λ).
    L⃗ = r²θ̇ φ̂ − r² sinθ φ̇ θ̂ = (dθ/dλ) φ̂ − sinθ (dφ/dλ) θ̂  (ec. 4.7 con dλ = dτ/r²)."""
    p = poincare(K, J, q, Qm)
    psi = p["Jc"] * lam
    xi = p["xi0"] + p["A"] * np.cos(psi)
    th = np.arccos(xi)
    ph = phi_of_lambda(lam, K, J, q, Qm)
    dth = p["A"] * p["Jc"] * np.sin(psi) / np.sqrt(1 - xi**2)
    dph = (J + q * Qm * xi) / (1 - xi**2)
    rhat = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
    thh = np.array([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)])
    phh = np.array([-np.sin(ph), np.cos(ph), 0 * ph])
    L = dth * phh - np.sin(th) * dph * thh
    return rhat, L, L - q * Qm * rhat


# ----------------------------------------------------------------------------
# Núcleo: Lauricella (Cap. 7, App. B)
# ----------------------------------------------------------------------------
_GL_U, _GL_W = np.polynomial.legendre.leggauss(240)
_GL_U = 0.5 * (_GL_U + 1)
_GL_W = 0.5 * _GL_W


def lauricella_FD(a, bs, c, xs):
    """F_D^(n)(a; b1..bn; c; x1..xn) por la representación integral de Euler (B.3).
    Sustitución s = u^(1/a) que elimina la singularidad s^(a−1); válida para x complejos
    fuera del corte [1, ∞)."""
    s = _GL_U ** (1 / a)
    integ = (1 - s) ** (c - a - 1) / a
    for x, b in zip(xs, bs):
        integ = integ * (1 - x * s + 0j) ** (-b)
    return special.gamma(c) / (special.gamma(a) * special.gamma(c - a)) * np.sum(_GL_W * integ)


def lambda_closed(r, e1, others, m=1.0, g=0.05):
    """λ(r) − λ(e1) = 2 C(r) F_D^(4)(½;½,½,½,½;3/2;x2..x5)   (ec. 7.57)."""
    xs = [(r - e1) / (e - e1) for e in others]
    Cr = np.sqrt((r - e1) / (m**2 * g * np.prod([e - e1 for e in others])) + 0j)
    return (2 * Cr * lauricella_FD(0.5, [0.5] * 4, 1.5, xs)).real


def lambda_quad(r, e1, coef):
    """Cuadratura directa ∫_{e1}^{r} dϱ/√P5(ϱ) con ϱ = e1 + (r−e1)t² (regulariza la raíz)."""
    f = lambda t: 2 * t * (r - e1) / np.sqrt(max(np.polyval(coef, e1 + (r - e1) * t**2), 1e-300))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", integrate.IntegrationWarning)
        return integrate.quad(f, 0, 1, limit=300, epsabs=1e-13, epsrel=1e-12)[0]


def split_roots(coef):
    """Raíces de un polinomio separadas en reales (ordenadas) y complejas."""
    rr = np.roots(coef)
    real = np.sort(rr[np.abs(rr.imag) < 1e-9].real)
    cpx = list(rr[np.abs(rr.imag) >= 1e-9])
    return real, cpx


def t_closed(r, e1, others, E, M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5):
    """t(r) − t(e1) en forma cerrada con tres instancias de Lauricella (ec. 6.48)."""
    rh = horizons_numeric(M, Q, g)
    rm, rp, rpp = rh
    rg = 1 / (3 * g)
    S1 = rh.sum()
    Dp = lambda x: (x - rp) * (rpp - x) + (x - rm) * (rpp - x) - (x - rm) * (x - rp)
    xs = [(r - e1) / (e - e1) for e in others]
    Cr = np.sqrt((r - e1) / (m**2 * g * np.prod([e - e1 for e in others])) + 0j)
    F1 = lauricella_FD(0.5, [0.5] * 4, 1.5, xs)
    F2 = lauricella_FD(1.5, [0.5] * 4, 2.5, xs)
    tot = -3 * rg * (E * (e1 + S1) - q * Qe) * F1 - E * rg * (r - e1) * F2
    for ri in rh:
        Res = ri**3 * (E * ri - q * Qe) / (g * Dp(ri))
        tot += Res / (e1 - ri) * lauricella_FD(0.5, [1, 0.5, 0.5, 0.5, 0.5], 1.5, [(r - e1) / (ri - e1)] + xs)
    return (2 * Cr * tot).real


def residues_t(E, M=1.0, Q=0.8, Qe=0.48, g=0.05, q=0.5):
    """Residuos Res_i de dt/dλ en los tres horizontes (ecs. 6.36–6.38)."""
    rm, rp, rpp = horizons_numeric(M, Q, g)
    rg = 1 / (3 * g)
    return np.array([
        -3 * rg * rm**3 * (E * rm - q * Qe) / ((rp - rm) * (rpp - rm)),
        3 * rg * rp**3 * (E * rp - q * Qe) / ((rp - rm) * (rpp - rp)),
        -3 * rg * rpp**3 * (E * rpp - q * Qe) / ((rpp - rm) * (rpp - rp))])


def integrate_radial(E, K, r0, lam_max, sign=-1, n=4000, rmin=None, rmax=None, **kw):
    """r(λ) integrando r'' = P5'(r)/2 (forma robusta de 2.º orden, sin raíz cuadrada)."""
    co = P5_coef(E, K, **kw)
    dco = np.polyder(co)
    P = np.polyval(co, r0)
    v0 = sign * np.sqrt(max(P, 0.0))
    events = []
    if rmin is not None:
        ev = lambda l, y: y[0] - rmin
        ev.terminal = True
        events.append(ev)
    if rmax is not None:
        ev2 = lambda l, y: y[0] - rmax
        ev2.terminal = True
        events.append(ev2)
    sol = integrate.solve_ivp(lambda l, y: [y[1], 0.5 * np.polyval(dco, y[0])], [0, lam_max], [r0, v0],
                              t_eval=np.linspace(0, lam_max, n), rtol=1e-11, atol=1e-12, events=events or None)
    return sol.t, sol.y[0]


# ----------------------------------------------------------------------------
# Núcleo: observables (Cap. 8, Qm = 0, Q ≡ Qe)
# ----------------------------------------------------------------------------
def Rpp_circ(r, E, J, M=1.0, Q=0.3, g=0.001, m=1.0, q=0.0):
    """R''(r0) (ec. 8.5)."""
    return (2 * (2 * M * m**2 - 2 * E * q * Q + g * J**2) / r**3 + 6 * (q**2 * Q**2 - J**2 - Q**2 * m**2) / r**4
            + 24 * M * J**2 / r**5 - 20 * Q**2 * J**2 / r**6)


def V8(r, J, M=1.0, Q=0.3, g=0.001, m=1.0, q=0.0):
    return q * Q / r + np.sqrt(np.maximum(lapse(r, M, Q, g) * (m**2 + J**2 / r**2), 0))


def circular_orbits(J, M=1.0, Q=0.3, g=0.001, m=1.0, q=0.0, rmin=2.2, rmax=80):
    """Radios r0 con V₊'(r0) = 0 (R = R' = 0, ec. 8.3)."""
    f = lambda r: (V8(r + 1e-6, J, M, Q, g, m, q) - V8(r - 1e-6, J, M, Q, g, m, q)) / 2e-6
    rs = np.linspace(rmin, rmax, 60000)
    d = f(rs)
    idx = np.where(np.diff(np.sign(d)))[0]
    return [optimize.brentq(f, rs[i], rs[i + 1], xtol=1e-13) for i in idx]


def precession_formula(r0, J, **kw):
    """Δφ = 2π (J / (r0² √(−R''/2)) − 1)   (ec. 8.7)."""
    E0 = V8(r0, J, **kw)
    R2 = Rpp_circ(r0, E0, J, **kw)
    return 2 * np.pi * (J / (r0**2 * np.sqrt(-R2 / 2)) - 1)


def precession_direct(r0, J, dE=1e-5, M=1.0, Q=0.3, g=0.001, m=1.0, q=0.0):
    """Δφ medido: 2∫_{rp}^{ra} (J/r²) dr/√R − 2π para una órbita levemente excéntrica (E = E0 + δE)."""
    E = V8(r0, J, M, Q, g, m, q) + dE
    R = lambda r: (E - q * Q / r) ** 2 - lapse(r, M, Q, g) * (m**2 + J**2 / r**2)
    def bracket(direction):
        h = 1e-4 * r0
        x = r0
        while R(x + direction * h) > 0:
            x += direction * h
            h *= 1.3
        return x, x + direction * h
    lo = bracket(-1); hi = bracket(+1)
    rp = optimize.brentq(R, min(lo), max(lo))
    ra = optimize.brentq(R, min(hi), max(hi))
    rr = lambda c: 0.5 * (ra + rp) - 0.5 * (ra - rp) * np.cos(c)
    f = lambda c: J / rr(c) ** 2 * 0.5 * (ra - rp) * np.sin(c) / np.sqrt(max(R(rr(c)), 1e-300))
    return 2 * integrate.quad(f, 1e-10, np.pi - 1e-10, limit=400)[0] - 2 * np.pi


def P4_deflection(b, q, E=1.0, M=1.0, Q=0.3, g=0.001):
    """c3..c0 de b²(dr/dφ)² = P4(r) para m → 0, Qm = 0, K = J = bE (ecs. 8.9–8.11)."""
    J = b * E
    return np.array([1, b**2 * (g - 2 * E * q * Q / J**2), -b**2 * (1 - q**2 * Q**2 / J**2), 2 * M * b**2, -Q**2 * b**2])


def resolvent_Lambda(b, q, **kw):
    """Λ = (3/2) η3 √(3/η2³) de la cúbica resolvente (ecs. 8.13, 8.22–8.24)."""
    _, c3, c2, c1, c0 = P4_deflection(b, q, **kw)
    E_ = c2 - 3 * c3**2 / 8
    T = c1 - c2 * c3 / 2 + c3**3 / 8
    G = c0 - c1 * c3 / 4 + c2 * c3**2 / 16 - 3 * c3**4 / 256
    e2 = E_**2 / 48 + G / 4
    e3 = E_**3 / 864 + T**2 / 64 - E_ * G / 24
    return 1.5 * e3 * np.sqrt(3 / e2**3)


def deflection_closed(b, q, **kw):
    """δφ = 4b/√((rD−rf)(rF−r4)) F(ψ,k) − π   (ec. 8.70). Devuelve (δφ, sin²ψ, k², raíces)."""
    rr = np.sort(np.roots(P4_deflection(b, q, **kw)).real)[::-1]
    rD, rF, rf, r4 = rr
    k2 = (rF - rf) * (rD - r4) / ((rF - r4) * (rD - rf))
    s2 = (rF - r4) / (rD - r4)
    d = 4 * b / np.sqrt((rD - rf) * (rF - r4)) * special.ellipkinc(np.arcsin(np.sqrt(s2)), k2) - np.pi
    return d, s2, k2, rr


def deflection_quad(b, q, E=1.0, M=1.0, Q=0.3, g=0.001):
    """δφ por cuadratura independiente en u = 1/r de la ec. de órbita (8.8)."""
    J = b * E
    f = lambda u: 1 / b**2 + (g - 2 * E * q * Q / J**2) * u - (1 - q**2 * Q**2 / J**2) * u**2 + 2 * M * u**3 - Q**2 * u**4
    rD = np.sort(np.roots(P4_deflection(b, q, E, M, Q, g)).real)[-1]
    uD = 1 / rD
    I = integrate.quad(lambda s: 2 * s * uD / np.sqrt(max(f(uD * (1 - s**2)), 1e-300)), 0, 1, limit=400)[0]
    return 2 * I - np.pi


# ----------------------------------------------------------------------------
# chequeos(): valores clave contra el documento
# ----------------------------------------------------------------------------
def chequeos(verbose=True):
    """Imprime los valores clave contra lo que afirma la tesina. Devuelve lista de filas."""
    M, Qe, Qm, g, m, q, K, J = (P0[k] for k in ("M", "Qe", "Qm", "g", "m", "q", "K", "J"))
    Q = P0["Q"]
    kw = dict(M=M, Q=Q, Qe=Qe, g=g, m=m, q=q)
    rows = []

    def row(name, eq, got, expected, tol):
        ok = abs(got - expected) <= tol
        rows.append((name, eq, got, expected, ok))

    hc, hn = horizons_cardano(M, Q, g), horizons_numeric(M, Q, g)
    row("r−", "2.38", hc[0], 0.397391, 5e-6)
    row("r+", "2.37", hc[1], 1.810343, 5e-6)
    row("r++", "2.36", hc[2], 17.792266, 5e-6)
    row("|Cardano − numpy| máx", "2.36–2.39", np.max(np.abs(hc - hn)), 0.0, 1e-12)
    row("γ₂(Q=0.8) crítico", "2.43 / Fig 2.5", gamma2_extremal(0.8), 0.137, 5e-4)
    rU4, EU4 = barrier(4.0, 2.0, 10.0, **kw)
    row("r_U (K=4)", "Fig 3.1/7.3", rU4, 3.0012, 5e-5)
    row("E_U (K=4)", "Fig 7.3", EU4, 0.9207, 5e-5)
    re, _ = split_roots(P5_coef(0.85, 4.0, **kw))
    row("r1 (E=0.85,K=4)", "Fig 3.1", re[1], 2.3152, 5e-5)
    row("r2 (E=0.85,K=4)", "Fig 3.1", re[2], 4.6637, 5e-5)
    rU0, EU0 = barrier(0.0, 2.0, 15.0, **kw)
    row("r_U (K=0)", "Fig 7.2", rU0, 5.417, 5e-4)
    row("E_U = E1 (K=0)", "Fig 7.1/7.2", EU0, 0.662, 5e-4)
    sx = np.roots(sextic_coef(M, Q, Qe, g, m, q))
    sx = sx[np.abs(sx.imag) < 1e-9].real
    row("|r_U séxtica − máx V₊|", "7.35", np.min(np.abs(sx - rU0)), 0.0, 1e-6)
    disc = lambda E: (lambda a, b, c, d: 18*a*b*c*d - 4*b**3*d + b**2*c**2 - 4*a*c**3 - 27*a**2*d**2)(*P3_coef(E, **kw))
    E2 = optimize.brentq(disc, 1.1, 1.4)
    row("E2 (Δ = 0, raíces negativas)", "Fig 7.1", E2, 1.244, 1e-3)
    tr = P3_trig_roots(0.3, **kw)
    row("|raíces 7.33 − numpy| (E=0.3)", "7.33", np.max(np.abs(tr - np.sort(np.roots(P3_coef(0.3, **kw)).real))), 0, 1e-9)
    p = poincare(K, J, q, Qm)
    row("𝒥 = √(K²+q²Qm²)", "4.18", p["Jc"], 4.012780, 1e-6)
    row("θc [°]", "4.24 / Fig 4.1", np.degrees(p["thc"]), 94.574, 1e-3)
    row("θ1 [°]", "5.7 / Fig 4.2", np.degrees(p["th1"]), 52.96, 6e-3)
    row("θ2 [°]", "5.7 / Fig 4.2", np.degrees(p["th2"]), 136.19, 6e-3)
    lam = np.linspace(0, 3 * 2 * np.pi / p["Jc"], 4001)
    rhat, L, Jv = poincare_vector(lam, K, J, q, Qm)
    row("máx |r̂·𝒥 + qQm|", "4.21", np.max(np.abs((rhat * Jv).sum(0) + q * Qm)), 0, 1e-12)
    row("máx |𝒥_z − J|", "4.20", np.max(np.abs(Jv[2] - J)), 0, 1e-12)
    row("máx ||L| − K|", "4.12", np.max(np.abs(np.linalg.norm(L, axis=0) - K)), 0, 1e-12)
    Tth = 2 * np.pi / p["Jc"]
    dphiT = phi_of_lambda(np.array([Tth]), K, J, q, Qm)[0]
    row("Δφ por período (|J|>|qQm|)", "Fig 5.1", dphiT, 2 * np.pi, 1e-9)
    lam_f = np.linspace(0, Tth, 200001)
    num = integrate.trapezoid(dphi_dlambda(lam_f, K, 0.1, q, Qm), lam_f)
    row("Δφ por período (J=0.1<qQm)", "6.14 (nuevo)", num, 0.0, 1e-6)
    sq = (p["Jc"]**2 + q*Qm*J)**2 - K**2*(p["Jc"]**2 - J**2)
    row("√radicando 6.14 − 𝒥|J+qQm|", "6.14", np.sqrt(sq) - p["Jc"]*abs(J + q*Qm), 0, 1e-12)
    # Lauricella
    real, cpx = split_roots(P5_coef(0.85, 4.0, **kw))
    e1 = real[0]; others = [real[1], real[2]] + cpx
    errs = [abs(lambda_closed(r, e1, others, m, g) - lambda_quad(r, e1, P5_coef(0.85, 4.0, **kw))) for r in (0.6, 1.2, 2.0, 2.3)]
    row("máx |λ F_D − cuadratura| (ligada)", "7.57", max(errs), 0, 1e-9)
    e1 = real[2]; others = [real[1], real[0]] + cpx
    tq = integrate.quad(lambda r_: r_**2*(0.85 - q*Qe/r_)/lapse(r_, M, Q, g)/np.sqrt(np.polyval(P5_coef(0.85, 4.0, **kw), r_)), e1, 8.0, limit=300)[0]
    row("|t 6.48 − cuadratura| (r=8)", "6.48", abs(t_closed(8.0, e1, others, 0.85, **kw) - tq), 0, 1e-6)
    # Cap. 8
    co = circular_orbits(3.6)
    row("r0 estable (J=3.6)", "Fig 8.2", co[1], 9.15, 6e-3)
    row("Δφ (8.7), r0=9.15", "8.7", precession_formula(co[1], 3.6), 5.2106, 5e-4)
    row("Δφ directa vs 8.7", "Fig 8.3", precession_direct(co[1], 3.6) - precession_formula(co[1], 3.6), 0, 5e-3)
    d, s2, k2, _ = deflection_closed(8.0, 0.0)
    row("δφ 8.70 − cuadratura (b=8)", "8.70", d - deflection_quad(8.0, 0.0), 0, 1e-8)
    bc = optimize.brentq(lambda b: abs(resolvent_Lambda(b, 0.0)) - 1, 4.5, 6.0)
    row("b_c (|Λ|=1)", "8.25", bc, 5.1397, 5e-4)
    d, s2, k2, _ = deflection_closed(1e4, 0.0, Q=0.0, g=0.0)
    row("sin²ψ, b=10⁴ (Schw.)", "A.37 (errata)", s2, 0.5, 1e-3)
    row("δφ/(4M/b), b=10⁴ (Schw.)", "A.37", d / (4e-4), 1.0, 1e-3)
    # fotones A.52
    gq, Qq = 0.05, 0.8
    chu = 2*np.sqrt(4-18*gq)/(3*gq); Xu = np.sqrt(2)*(4-27*gq+27*Qq**2*gq**2)/(2*(2-9*gq)**1.5)
    rUp = 2/(3*gq) + chu*np.cos(np.arccos(Xu)/3 + 4*np.pi/3)
    row("r_U fotones", "A.52 / Fig A.1", rUp, 2.71, 5e-3)
    row("E_U² fotones (K=10)", "Fig A.1", 100*lapse(rUp, 1, Qq, gq)/rUp**2, 2.91, 5e-3)
    if verbose:
        print(f"{'cantidad':40s} {'ec.':16s} {'calculado':>16s} {'tesina':>12s}  ok")
        for n, e, gt, ex, ok in rows:
            print(f"{n:40s} {e:16s} {gt:16.9g} {ex:12.6g}  {'✓' if ok else '✗'}")
        print(f"\n{sum(r[-1] for r in rows)}/{len(rows)} chequeos dentro de tolerancia")
    return rows


# ----------------------------------------------------------------------------
# Utilidades de dibujo
# ----------------------------------------------------------------------------
def _save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    path = os.path.join(FIG, name)
    fig.savefig(path)
    plt.close(fig)
    print("  →", os.path.relpath(path))
    return path


def _horizon_lines(ax, rh, labels=("$r_-$", "$r_+$", "$r_{++}$"), ytext=None, xmax=None):
    """Líneas verticales de los horizontes con etiquetas desplazadas para no colisionar."""
    y0, y1 = ax.get_ylim()
    yt = y1 - 0.04 * (y1 - y0) if ytext is None else ytext
    last = -np.inf
    x0, x1 = ax.get_xlim()
    for r, lab in zip(rh, labels):
        if xmax is not None and r > xmax:
            continue
        ax.axvline(r, color=C["ink3"], lw=0.8, ls=(0, (4, 3)), zorder=0)
        xpix = (r - x0) / (x1 - x0)
        dy = 0.0
        if xpix - last < 0.06:
            dy = -0.08 * (y1 - y0)
        ax.text(r, yt + dy, " " + lab, color=C["ink2"], fontsize=10.5, va="top", ha="left")
        last = xpix


def _stamp(ax, text, loc="lower right", xy=None):
    """Sello de verificación (texto en tinta, nunca en color de serie)."""
    x, ha = (0.98, "right") if "right" in loc else (0.02, "left")
    y, va = (0.03, "bottom") if "lower" in loc else (0.97, "top")
    if xy is not None:
        x, y = xy
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=9.5, color=C["ink2"],
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C["rule"], lw=0.6))


def _sphere(ax, alpha=0.08):
    u, v = np.mgrid[0:2 * np.pi:40j, 0:np.pi:20j]
    ax.plot_wireframe(np.cos(u) * np.sin(v), np.sin(u) * np.sin(v), np.cos(v), color=C["ink3"], lw=0.3, alpha=0.35)


def _clean3d(ax):
    ax.set_box_aspect((1, 1, 1))
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.fill = False
        a.pane.set_edgecolor("none")
        a.line.set_color(C["rule"])
    ax.grid(False)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])


def _cone_surface(ax, axis, half_angle, length=1.0, color=C["s1"], alpha=0.12):
    axis = axis / np.linalg.norm(axis)
    a = np.array([1, 0, 0]) if abs(axis[0]) < 0.9 else np.array([0, 1, 0])
    e1 = np.cross(axis, a); e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    t, s = np.meshgrid(np.linspace(0, 2 * np.pi, 60), np.linspace(0, length, 12))
    pts = (s[..., None] * (np.cos(half_angle) * axis + np.sin(half_angle) * (np.cos(t)[..., None] * e1 + np.sin(t)[..., None] * e2)))
    ax.plot_surface(pts[..., 0], pts[..., 1], pts[..., 2], color=color, alpha=alpha, linewidth=0, shade=False)


# ----------------------------------------------------------------------------
# T1 — Horizontes
# ----------------------------------------------------------------------------
def fig_T1_horizontes():
    """B(r) y estructura de horizontes. Ecs. 2.32, 2.36–2.40, 2.41–2.43; Figs. 2.3, 2.5, 2.6."""
    M = 1.0
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.4), gridspec_kw=dict(width_ratios=[1.25, 1]))
    r = np.linspace(0.05, 22, 3000)
    worst = 0
    for gg, col, lab in [(0.0, C["mid"], r"$\gamma=0$ (RN)"), (0.05, C["s1"], r"$\gamma=0.05$"), (0.10, C["s2"], r"$\gamma=0.10$")]:
        a.plot(r, lapse(r, M, 0.8, gg), color=col, lw=1.8, ls="--" if gg == 0 else "-", label=lab)
        if gg > 0:
            hc = horizons_cardano(M, 0.8, gg)
            worst = max(worst, np.max(np.abs(hc - horizons_numeric(M, 0.8, gg))))
            a.plot(hc, 0 * hc, "o", ms=7, mfc="white", mec=col, mew=1.6, zorder=5)
    a.axhline(0, color=C["ink2"], lw=0.7)
    a.set_ylim(-1.0, 2.5); a.set_xlim(0, 22)
    a.set_xlabel(r"$r\;[M]$"); a.set_ylabel(r"$B(r)$")
    a.set_title("Función lapso: la quintaesencia agrega $r_{++}$ y $B\\to-\\infty$")
    a.legend(loc="upper right")
    hc = horizons_cardano(M, 0.8, 0.05)
    for x, lab, dx, dy in zip(hc, ["$r_-$", "$r_+$", "$r_{++}$"], [-0.25, 0.9, -1.4], [0.25, -0.35, -0.35]):
        a.annotate(lab, (x, 0), (x + dx, dy), fontsize=11, color=C["ink"], ha="left")
    _stamp(a, f"círculos: Cardano (2.36–2.39)\nmáx |Cardano − numérico| = {worst:.1e}")

    # (γ, Q): parametrización por la raíz doble r0
    r0 = np.linspace(1.0005, 12, 4000)
    gam = (2 * r0 - 2 * M) / (3 * r0**2)
    Qd = np.sqrt((4 * M * r0 - r0**2) / 3 + 0j)
    ok = Qd.imag == 0
    inner = ok & (r0 < 2 * M); outer = ok & (r0 > 2 * M)
    b.plot(gam[inner], Qd[inner].real, color=C["ink"], ls="--", lw=1.6, label=r"$r_-=r_+$ (extremal)")
    b.plot(gam[outer], Qd[outer].real, color=C["ink"], lw=1.6, label=r"$r_+=r_{++}$")
    Qs = np.linspace(0.05, 2 / np.sqrt(3) - 1e-4, 18)
    b.plot(gamma2_extremal(Qs), Qs, "o", ms=5, mfc="white", mec=C["s1"], mew=1.3, label=r"ec. 2.43, $\gamma_2(Q)$")
    # región con tres horizontes
    G, QQ = np.meshgrid(np.linspace(0.001, 0.2, 260), np.linspace(0.001, 1.3, 260))
    n3 = np.zeros_like(G)
    for i in range(G.shape[0]):
        for j in range(G.shape[1]):
            n3[i, j] = len(horizons_numeric(M, QQ[i, j], G[i, j])) == 3
    b.contourf(G, QQ, n3, levels=[0.5, 1.5], colors=[C["shade"]])
    b.plot([1 / 6], [2 / np.sqrt(3)], "*", ms=13, color=C["s2"], mec="white", label="ultraextremal $(1/6M,\;2M/\\sqrt{3})$")
    b.plot([0.05], [0.8], "o", ms=6, color=C["s1"])
    b.annotate("parámetros\npor defecto", (0.05, 0.8), (0.075, 0.55), fontsize=10, arrowprops=dict(arrowstyle="-", color=C["ink3"], lw=0.7))
    b.text(0.012, 0.42, "tres horizontes", fontsize=11, color=C["ink2"])
    b.set_xlim(0, 0.2); b.set_ylim(0, 1.3)
    b.set_xlabel(r"$\gamma\;[1/M]$"); b.set_ylabel(r"$Q\;[M]$")
    b.set_title("Dónde existen $r_-<r_+<r_{++}$")
    b.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=9.5)
    gq = [gamma2_extremal(x) for x in Qs]
    rr_dbl = [np.min(np.abs(np.diff(np.sort(np.roots([-gg, 1, -2, x**2]).real)))) for gg, x in zip(gq, Qs)]
    _stamp(b, f"en $\\gamma_2(Q)$ la cúbica tiene raíz doble:\nmáx sep. = {max(rr_dbl):.1e}", loc="lower left")
    fig.tight_layout()
    return _save(fig, "T1_horizontes.png")


# ----------------------------------------------------------------------------
# T2 — Potencial efectivo y P5
# ----------------------------------------------------------------------------
def fig_T2_potencial():
    """V±(r) (3.21) con raíces de P5 (7.6); el sector radial sólo ve Qe vía qQe/r (A.22)."""
    kw = dict(M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5)
    rh = horizons_numeric(1, 0.8, 0.05)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    r = np.linspace(rh[1] + 1e-6, rh[2] - 1e-6, 3000)
    a.plot(r, Vpm(r, 4, +1, **kw), color=C["s1"], label=r"$V_+(r)$")
    a.plot(r, Vpm(r, 4, -1, **kw), color=C["s4"], label=r"$V_-(r)$")
    rU, EU = barrier(4, 2, 10, **kw)
    worst = 0
    for E, col, lab in [(0.85, C["s3"], "E = 0.85"), (EU, C["ink"], f"$E_U$ = {EU:.4f}"), (1.02, C["s2"], "E = 1.02")]:
        a.axhline(E, color=col, lw=1.0, ls=":" if E == EU else "-", label=lab)
        re, _ = split_roots(P5_coef(E, 4, **kw))
        rin = re[(re > rh[1]) & (re < rh[2])]
        if E != EU and len(rin):
            a.plot(rin, [E] * len(rin), "o", ms=7, mfc="white", mec=col, mew=1.6, zorder=6)
            worst = max(worst, np.max(np.abs(Vpm(rin, 4, **kw) - E)))
    a.plot([rU], [EU], "o", color=C["neg"], ms=6, zorder=7)
    a.set_ylim(-1.1, 1.15); a.set_xlim(0, 18.5)
    _horizon_lines(a, rh[1:], labels=("$r_+$", "$r_{++}$"), ytext=-0.55)
    a.set_xlabel(r"$r\;[M]$"); a.set_ylabel(r"$V_\pm\;,\;E$")
    a.set_title(r"$V_\pm(r)$ para $K=4$; círculos: raíces reales de $\mathcal{P}_5$")
    a.legend(loc="center left", bbox_to_anchor=(0.05, 0.5), fontsize=10)
    _stamp(a, f"máx |V₊(eᵢ) − E| = {worst:.1e}\n$r_U$ = {rU:.4f}")

    r = np.linspace(2.0, 17.5, 2000)
    base = None
    disp = 0
    for (Qe_, Qm_), col in zip([(0.8, 0.0), (0.48, 0.64), (0.0, 0.8)], [C["s1"], C["s3"], C["s2"]]):
        k2 = dict(kw); k2["Qe"] = Qe_
        v = Vpm(r, 4, **k2)
        b.plot(r, v, color=col, label=f"$Q_e$={Qe_:.2f}, $Q_m$={Qm_:.2f}")
        g_ = v - 0.5 * Qe_ / r
        if base is None:
            base = g_
        disp = max(disp, np.max(np.abs(g_ - base)))
    b.plot(r, base, color=C["ink"], ls="--", lw=1.2, label=r"$V_+ - qQ_e/r$ (las tres)")
    b.set_xlabel(r"$r\;[M]$"); b.set_ylabel(r"$V_+(r)$")
    b.set_title(r"Misma $Q=0.8$, distinto reparto $(Q_e,Q_m)$")
    b.legend(loc="lower center", fontsize=9.5)
    _stamp(b, f"la parte gravitatoria no ve $Q_m$:\ndispersión = {disp:.0e}", loc="upper right")
    fig.tight_layout()
    return _save(fig, "T2_potencial_P5.png")


# ----------------------------------------------------------------------------
# T3 — Cono de Poincaré
# ----------------------------------------------------------------------------
def fig_T3_cono_poincare():
    """𝒥⃗ = L⃗ − qQm r̂ (4.16), cono cos θc = −qQm/𝒥 (4.22–4.24), banda θ1,2 (5.7), θ(λ) (5.16)."""
    fig = plt.figure(figsize=(12, 5.0))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    Kx, Jx, qx, Qm = 1.5, 0.6, 1.5, 0.64       # ejemplo de cono abierto
    p = poincare(Kx, Jx, qx, Qm)
    lam = np.linspace(0, 4 * 2 * np.pi / p["Jc"], 3000)
    rhat, L, Jv = poincare_vector(lam, Kx, Jx, qx, Qm)
    _sphere(ax)
    Jdir = Jv[:, 0] / np.linalg.norm(Jv[:, 0])
    _cone_surface(ax, Jdir, p["thc"], 1.0, C["s1"], 0.13)
    ax.plot(*rhat, color=C["s2"], lw=1.6, label=r"$\hat r(\lambda)$")
    ax.quiver(0, 0, 0, *(1.35 * Jdir), color=C["ink"], lw=1.6, arrow_length_ratio=0.08)
    ax.text(*(1.45 * Jdir), r"$\vec{\mathcal{J}}$", fontsize=14)
    ax.quiver(0, 0, 0, 0, 0, 1.35, color=C["ink3"], lw=1.0, arrow_length_ratio=0.08)
    ax.text(0, 0, 1.45, "z", fontsize=12, color=C["ink2"])
    for th in (p["th1"], p["th2"]):
        t = np.linspace(0, 2 * np.pi, 100)
        ax.plot(np.sin(th) * np.cos(t), np.sin(th) * np.sin(t), np.cos(th) + 0 * t, color=C["ink3"], lw=0.8, ls="--")
    _clean3d(ax)
    ax.view_init(elev=18, azim=-58)
    ax.set_title(f"Cono abierto: $K$={Kx}, $q$={qx}, $J$={Jx}\n$\\theta_c$ = {np.degrees(p['thc']):.2f}° alrededor de $\\vec{{\\mathcal{{J}}}}$; banda $\\theta_{{1,2}}$ respecto de z (trazos)", fontsize=11)

    a = fig.add_subplot(2, 2, 2)
    p0 = poincare()
    lam0 = np.linspace(0, 3 * 2 * np.pi / p0["Jc"], 2000)
    th = theta_of_lambda(lam0)
    a.plot(lam0, np.degrees(th), color=C["s1"], label=r"$\theta(\lambda)$, ec. 5.16")
    for v, lab in [(p0["th1"], r"$\theta_1$"), (p0["th2"], r"$\theta_2$"), (p0["thc"], r"$\theta_c$")]:
        a.axhline(np.degrees(v), color=C["ink3"], lw=0.8, ls="--")
        a.text(lam0[-1] * 1.01, np.degrees(v), f"{lab} = {np.degrees(v):.2f}°", va="center", fontsize=10)
    Tth = 2 * np.pi / p0["Jc"]
    for k in range(4):
        a.axvline(k * Tth, color=C["rule"], lw=0.6)
    a.set_ylabel(r"$\theta$ [°]"); a.set_xlim(0, lam0[-1])
    a.set_title(f"Parámetros por defecto: $T_\\theta=2\\pi/\\mathcal{{J}}$ = {Tth:.5f} (isócrono)", fontsize=11)
    a.set_xticklabels([])

    c = fig.add_subplot(2, 2, 4, sharex=a)
    rh0, L0, J0 = poincare_vector(lam0)
    res1 = np.abs((rh0 * J0).sum(0) + 0.5 * 0.64) + 1e-17
    res2 = np.abs(np.linalg.norm(J0, axis=0) - p0["Jc"]) + 1e-17
    res3 = np.linalg.norm(J0 - J0[:, :1], axis=0) + 1e-17
    c.semilogy(lam0, res1, color=C["s1"], lw=0.6, label=r"$|\hat r\cdot\vec{\mathcal{J}} + qQ_m|$  (4.21)")
    c.semilogy(lam0, res2, color=C["s2"], lw=0.6, label=r"$||\vec{\mathcal{J}}| - \sqrt{K^2+q^2Q_m^2}|$  (4.18)")
    c.semilogy(lam0, res3, color=C["s3"], lw=0.6, label=r"$|\vec{\mathcal{J}}(\lambda)-\vec{\mathcal{J}}(0)|$  (4.15)")
    c.set_ylim(1e-17, 1e-8)
    c.set_xlabel(r"tiempo de Mino $\lambda$"); c.set_ylabel("residuo")
    c.legend(loc="upper center", fontsize=9, ncol=3, handlelength=1.2, columnspacing=1.0)
    c.set_title("Construido sólo con las formas cerradas θ(λ), φ(λ): todo a precisión de máquina", fontsize=11)
    fig.subplots_adjust(left=0.02, right=0.88, wspace=0.18, hspace=0.42)
    return _save(fig, "T3_cono_poincare.png")


# ----------------------------------------------------------------------------
# T4 — φ(λ)
# ----------------------------------------------------------------------------
def fig_T4_azimutal():
    """φ(λ) cerrada (6.14) vs cuadratura de (6.1); avance de φ por período de nutación."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    p = poincare()
    T = 2 * np.pi / p["Jc"]
    lam = np.linspace(0, 3 * T, 3001)
    phc = phi_of_lambda(lam)
    phq = integrate.cumulative_trapezoid(dphi_dlambda(np.linspace(0, 3 * T, 300001)), np.linspace(0, 3 * T, 300001), initial=0)[::100]
    raw = phi_of_lambda(lam, unwrap=False)
    a.plot(lam, phc, color=C["s1"], label="forma cerrada (6.14), rama continuada")
    a.plot(lam[::120], phq[::120], "o", ms=6, mfc="white", mec=C["s2"], mew=1.4, label="cuadratura de dφ/dλ (6.1)")
    a.plot(lam, raw, color=C["mid"], lw=1.0, ls="--", label="arctan(tan ψ/2) sin continuar")
    for k in range(4):
        a.axhline(2 * np.pi * k, color=C["rule"], lw=0.6)
        a.axvline(k * T, color=C["rule"], lw=0.6)
    a.set_yticks([0, 2 * np.pi, 4 * np.pi, 6 * np.pi]); a.set_yticklabels(["0", "2π", "4π", "6π"])
    a.set_xlabel(r"$\lambda$"); a.set_ylabel(r"$\varphi(\lambda)-\varphi(\lambda_0)$")
    a.set_title(r"$\varphi$ avanza exactamente $2\pi$ por período $T_\theta$ ($K$=4, $J$=3)")
    a.legend(loc="upper left", fontsize=9.5)
    _stamp(a, f"máx |cerrada − cuadratura| = {np.max(np.abs(phc - phq)):.1e}")

    K, q, Qm = 4.0, 1.5, 0.64
    pq = poincare(K, 0, q, Qm)
    Js = np.linspace(-pq["Jc"] * 0.97, pq["Jc"] * 0.97, 41)
    num = []
    for J in Js:
        pp = poincare(K, J, q, Qm)
        ll = np.linspace(0, 2 * np.pi / pp["Jc"], 200001)
        num.append(integrate.trapezoid(dphi_dlambda(ll, K, J, q, Qm), ll))
    num = np.array(num)
    Jf = np.linspace(Js[0], Js[-1], 2000)
    pred = np.pi * (np.sign(Jf + q * Qm) + np.sign(Jf - q * Qm))
    b.plot(Jf, pred, color=C["s1"], label=r"$\pi[\mathrm{sgn}(J+qQ_m)+\mathrm{sgn}(J-qQ_m)]$")
    b.plot(Js, num, "o", ms=5.5, mfc="white", mec=C["s2"], mew=1.3, label="cuadratura sobre un período")
    for x in (-q * Qm, q * Qm):
        b.axvline(x, color=C["ink3"], ls="--", lw=0.8)
    b.text(q * Qm, 3.2, r" $J=qQ_m$", fontsize=10.5); b.text(-q * Qm, -3.6, r"$J=-qQ_m$ ", fontsize=10.5, ha="right")
    b.text(0, 0.6, "el eje z queda fuera\ndel cono: φ oscila", ha="center", fontsize=10, color=C["ink2"])
    b.set_yticks([-2 * np.pi, 0, 2 * np.pi]); b.set_yticklabels(["−2π", "0", "2π"])
    b.set_xlabel(r"$J$  (con $K$=4, $q$=1.5, $Q_m$=0.64)"); b.set_ylabel(r"$\Delta\varphi$ por período")
    b.set_title("El coeficiente de cada arctan en 6.14 vale ±1")
    b.legend(loc="upper left", fontsize=9.5)
    _stamp(b, f"máx |cuadratura − fórmula| = {np.max(np.abs(num - np.pi*(np.sign(Js+q*Qm)+np.sign(Js-q*Qm)))):.1e}")
    fig.tight_layout()
    return _save(fig, "T4_azimutal_phi.png")


# ----------------------------------------------------------------------------
# T5 — Sector temporal
# ----------------------------------------------------------------------------
def fig_T5_temporal():
    """dt/dλ = N/D = Q(r) + Σ Res_i/(r − r_i) (6.17–6.39) y t(r) por Lauricella (6.48)."""
    kw = dict(M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5)
    E = 0.85
    rh = horizons_numeric(1, 0.8, 0.05)
    rm, rp, rpp = rh
    rg = 1 / (3 * 0.05); S1, S2, S3 = rh.sum(), rm*rp + rm*rpp + rp*rpp, rm*rp*rpp
    Res = residues_t(E)
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.3), gridspec_kw=dict(width_ratios=[1.35, 0.8, 1.1]))
    a, b, c = axs
    r = np.linspace(0.05, 25, 6000)
    exact = r**2 * (E - 0.5 * 0.48 / r) / lapse(r, 1, 0.8, 0.05)
    exact[np.abs(lapse(r, 1, 0.8, 0.05)) < 2e-3] = np.nan
    dec = lambda x: -3 * rg * (E * x + E * S1 - 0.5 * 0.48) + sum(R / (x - ri) for R, ri in zip(Res, rh))
    a.plot(r, exact, color=C["s1"], label=r"$r^2(E-qQ_e/r)/B(r)$  (6.15)")
    rs = np.concatenate([np.linspace(0.08, 0.37, 6), np.linspace(0.45, 1.75, 9), np.linspace(1.9, 17.3, 14), np.linspace(18.4, 24.5, 5)])
    a.plot(rs, dec(rs), "o", ms=5.5, mfc="white", mec=C["s2"], mew=1.3, label=r"$Q(r)+\sum_i \mathrm{Res}_i/(r-r_i)$  (6.39)")
    a.set_yscale("symlog", linthresh=10)
    a.set_ylim(-1e4, 1e4); a.set_xlim(0, 25)
    _horizon_lines(a, rh, ytext=-1500)
    a.set_xlabel(r"$r\;[M]$"); a.set_ylabel(r"$dt/d\lambda$")
    a.set_title(f"Polos simples en los tres horizontes (E = {E})")
    a.legend(loc="lower center", bbox_to_anchor=(0.6, 0.12), fontsize=9.5)
    rr_ = np.array([0.2, 1.0, 5.0, 10.0, 20.0])
    ex_ = rr_**2 * (E - 0.24 / rr_) / lapse(rr_, 1, 0.8, 0.05)
    _stamp(a, f"máx |rel. dif.| = {np.max(np.abs(dec(rr_)/ex_ - 1)):.1e}")

    Dp = lambda x: (x - rp) * (rpp - x) + (x - rm) * (rpp - x) - (x - rm) * (x - rp)
    sums = [sum(ri**k / Dp(ri) for ri in rh) for k in range(5)]
    expct = [0, 0, -1, -S1, -S1**2 + S2]
    cols = [C["neg"] if v < 0 else C["pos"] for v in Res]
    b.barh([0, 1, 2], Res, color=cols, height=0.55)
    for i, v in enumerate(Res):
        b.text(1.5 if v < 0 else -1.5, i, f"{v:.4g}", va="center", ha="left" if v < 0 else "right", fontsize=10)
    b.set_yticks([0, 1, 2]); b.set_yticklabels(["$\\mathrm{Res}_-$", "$\\mathrm{Res}_+$", "$\\mathrm{Res}_{++}$"])
    b.set_xscale("symlog", linthresh=1)
    b.axvline(0, color=C["ink2"], lw=0.7)
    b.set_xlim(-3e4, 3e4)
    b.set_xticks([-1e4, -1e2, -1, 0, 1, 1e2, 1e4])
    b.set_xticklabels(["−10⁴", "−10²", "−1", "0", "1", "10²", "10⁴"])
    b.set_title("Residuos 6.36–6.38 (azul +, rojo −)")
    txt = "\n".join([f"Σ rᵢ^{k}/D′(rᵢ) = {s_:+.3e}  (esperado {e_:+.4g})" for k, (s_, e_) in enumerate(zip(sums, expct))])
    b.text(0.5, -0.32, txt, transform=b.transAxes, ha="center", va="top", fontsize=9, color=C["ink2"])

    real, cpx = split_roots(P5_coef(E, 4.0, **kw))
    e1 = real[2]; others = [real[1], real[0]] + cpx
    rr = np.linspace(e1 + 1e-4, 17.5, 40)
    tc = np.array([t_closed(x, e1, others, E, **kw) for x in rr])
    tq = np.array([integrate.quad(lambda x: x**2 * (E - 0.24 / x) / lapse(x, 1, 0.8, 0.05) / np.sqrt(np.polyval(P5_coef(E, 4.0, **kw), x)), e1, R_, limit=300)[0] for R_ in rr])
    c.plot(rr, tq, color=C["s1"], label="cuadratura de (6.15)/√P₅")
    c.plot(rr[::3], tc[::3], "o", ms=5.5, mfc="white", mec=C["s2"], mew=1.3, label="Lauricella (6.48)")
    c.set_xlabel(r"$r\;[M]$"); c.set_ylabel(r"$t(r)-t(e_1)$")
    c.set_title(f"Rama de dispersión, $e_1$ = {e1:.4f}")
    c.legend(loc="upper left", fontsize=9.5)
    _stamp(c, f"máx |rel. dif.| = {np.max(np.abs(tc[1:]/tq[1:] - 1)):.1e}")
    fig.tight_layout()
    return _save(fig, "T5_temporal_residuos.png")


# ----------------------------------------------------------------------------
# T6 — Caída radial K = 0
# ----------------------------------------------------------------------------
def fig_T6_caida_radial():
    """P3 (7.10), raíces trigonométricas (7.33), regímenes por Δ, séxtica (7.35) y V₊ (7.34)."""
    kw = dict(M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5)
    rh = horizons_numeric(1, 0.8, 0.05)
    rU, EU = barrier(0, 2, 15, **kw)
    disc = lambda E: (lambda a, b, c, d: 18*a*b*c*d - 4*b**3*d + b**2*c**2 - 4*a*c**3 - 27*a**2*d**2)(*P3_coef(E, **kw))
    E2 = optimize.brentq(disc, 1.1, 1.4)
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.3))
    a, b, c = axs
    r = np.linspace(0.01, 21, 2000)
    for E, col in zip([0.3, 0.6, EU, 1.0], [C["s1"], C["s2"], C["ink"], C["s3"]]):
        a.plot(r, np.polyval(P3_coef(E, **kw), r), color=col, ls=":" if E == EU else "-", label=f"E = {E:.3f}")
        re, _ = split_roots(P3_coef(E, **kw))
        re = re[re > 0]
        if E != EU:
            a.plot(re, 0 * re, "o", ms=6, mfc="white", mec=col, mew=1.4, zorder=5)
    a.plot([rU], [0], "o", color=C["neg"], ms=6, zorder=6)
    a.axhline(0, color=C["ink2"], lw=0.7)
    a.set_ylim(-3, 12); a.set_xlim(0, 21)
    _horizon_lines(a, rh, ytext=11.5)
    a.set_xlabel(r"$r\;[M]$"); a.set_ylabel(r"$\mathcal{P}_3(r)=r^2\dot r^2$")
    a.set_title(r"$\mathcal{P}_3\geq 0$ define las zonas permitidas")
    a.legend(loc="upper center", fontsize=9.5, ncol=2)

    Es = np.linspace(0.05, 1.8, 700)
    loci = np.full((len(Es), 3), np.nan)
    for i, E in enumerate(Es):
        rr = np.roots(P3_coef(E, **kw))
        rr = np.sort(rr[np.abs(rr.imag) < 1e-7].real)
        loci[i, :len(rr)] = rr
    for k in range(3):
        b.plot(Es, loci[:, k], color=C["s1"], lw=1.6, label="raíces reales (numpy)" if k == 0 else None)
    Et = np.linspace(0.06, 1.78, 36)
    trig = np.array([P3_trig_roots(E, **kw) for E in Et])
    for k in range(3):
        b.plot(Et, trig[:, k], "o", ms=4.5, mfc="white", mec=C["s2"], mew=1.2, label="forma trigonométrica (7.33)" if k == 0 else None)
    b.axvspan(EU, E2, color=C["shade"], zorder=0)
    for x, lab in [(EU, r"$E_1$" + f"={EU:.3f}"), (E2, r"$E_2$" + f"={E2:.3f}")]:
        b.axvline(x, color=C["ink3"], ls="--", lw=0.8)
        b.text(x, 19.5, " " + lab, fontsize=10, va="top")
    b.text((EU + E2) / 2, -12, "Δ < 0:\nuna raíz real", ha="center", fontsize=10, color=C["ink2"])
    b.axhline(0, color=C["ink2"], lw=0.7)
    b.set_ylim(-26, 20); b.set_xlim(0.05, 1.8)
    b.set_xlabel(r"$E$"); b.set_ylabel(r"raíces $r_k(E)$")
    b.set_title("Δ = 0 en E₁ (choque r₂=r₃) y E₂ (raíces negativas)")
    b.legend(loc="lower left", fontsize=9.5)
    ok = ~np.isnan(trig[:, 0])
    num_at = np.array([np.sort(np.roots(P3_coef(E, **kw)).real) for E in Et[ok]])
    _stamp(b, f"máx |7.33 − numpy| = {np.max(np.abs(trig[ok] - num_at)):.1e}", loc="upper right", xy=(0.98, 0.72))

    r = np.linspace(rh[1] + 1e-4, rh[2] - 1e-4, 2000)
    c.plot(r, Vpm(r, 0, **kw), color=C["s1"], label=r"$V_+$ (7.34)")
    c.plot(r, Vpm(r, 0, -1, **kw), color=C["s4"], label=r"$V_-$")
    sx = np.roots(sextic_coef(**{k: kw[k] for k in ("M", "Q", "Qe", "g", "m", "q")}))
    sx = np.sort(sx[(np.abs(sx.imag) < 1e-9) & (sx.real > rh[1]) & (sx.real < rh[2])].real)
    for x in sx:
        isplus = abs(x - rU) < 1e-4
        y = Vpm(x, 0, +1 if isplus else -1, **kw)
        c.plot([x], [y], "o", ms=7, color=C["neg"] if isplus else C["s4"], mec="white", zorder=6)
        c.annotate(f"r = {x:.4f}\n" + ("máx. de V₊" if isplus else "raíz extra: extremo de V₋"), (x, y), (x + 2.5, y + (-0.25 if isplus else 0.22)),
                   fontsize=9.5, arrowprops=dict(arrowstyle="-", color=C["ink3"], lw=0.7))
    c.axhline(0.6, color=C["s3"], lw=1.0, label="E = 0.6")
    c.set_xlabel(r"$r\;[M]$"); c.set_ylabel(r"$V_\pm(r)$")
    c.set_title("Séxtica 7.35: sus raíces en $(r_+,r_{++})$")
    c.legend(loc="lower left", fontsize=9.5)
    dVm = (Vpm(sx[-1] + 1e-6, 0, -1, **kw) - Vpm(sx[-1] - 1e-6, 0, -1, **kw)) / 2e-6 if len(sx) > 1 else np.nan
    _stamp(c, f"|r_U(séxtica) − argmax V₊| = {abs(sx[0]-rU):.1e}\nV₋′ en la raíz extra = {dVm:.1e}", xy=(0.97, 0.47))
    fig.tight_layout()
    return _save(fig, "T6_caida_radial_K0.png")


# ----------------------------------------------------------------------------
# T7 — λ(r) con Lauricella
# ----------------------------------------------------------------------------
def _bound_orbit_closed(E=0.85, K=4.0, nper=3, n=400, **kw):
    """r(λ) de la órbita ligada invirtiendo λ(r) cerrada (7.57); devuelve λ, r y medio período."""
    co = P5_coef(E, K, **kw)
    real, cpx = split_roots(co)
    e1, e2 = real[0], real[1]
    others = [real[1], real[2]] + cpx
    chi = np.linspace(0, np.pi / 2, n)
    rr = e1 + (e2 - e1) * np.sin(chi) ** 2
    rr[-1] = e2 - 1e-12
    lam = np.array([lambda_closed(x, e1, others, kw.get("m", 1.0), kw.get("g", 0.05)) if x > e1 else 0.0 for x in rr])
    # medio período: r = e1 + (e2−e1) sin²χ elimina ambas singularidades de raíz cuadrada
    rest = [real[2]] + cpx
    fh = lambda ch: (2 / np.sqrt(-co[0] * np.prod([e1 + (e2 - e1) * np.sin(ch)**2 - e for e in rest]))).real
    half = integrate.quad(fh, 0, np.pi / 2, epsabs=1e-13, epsrel=1e-13)[0]
    lam[-1] = half
    L, R = [], []
    for k in range(nper):
        L += list(2 * k * half + lam); R += list(rr)
        L += list(2 * k * half + 2 * half - lam[::-1]); R += list(rr[::-1])
    return np.array(L), np.array(R), half, e1, e2


def fig_T7_lauricella():
    """λ(r) cerrada (7.57) vs cuadratura; r(λ) invertida vs EDO; órbitas proyectadas (Fig. 7.5)."""
    kw = dict(M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5)
    E, K = 0.85, 4.0
    co = P5_coef(E, K, **kw)
    real, cpx = split_roots(co)
    rh = horizons_numeric(1, 0.8, 0.05)
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.5), gridspec_kw=dict(width_ratios=[1, 1.15, 1]))
    a, b, c = axs
    worst = 0
    for e1, others, rr, col, lab in [
            (real[0], [real[1], real[2]] + cpx, np.linspace(real[0], real[1] - 1e-3, 300), C["s1"], "rama ligada"),
            (real[2], [real[1], real[0]] + cpx, np.linspace(real[2], 17.7, 300), C["s3"], "rama de dispersión")]:
        lq = np.array([lambda_quad(x, e1, co) for x in rr])
        a.plot(rr, lq, color=col, label=f"{lab}: cuadratura")
        sel = rr[::25]
        lc = np.array([lambda_closed(x, e1, others) for x in sel])
        a.plot(sel, lc, "o", ms=5.5, mfc="white", mec=C["s2"], mew=1.3)
        worst = max(worst, np.max(np.abs(lc - lq[::25])))
    a.plot([], [], "o", ms=5.5, mfc="white", mec=C["s2"], mew=1.3, label=r"$2C(r)\,F_D^{(4)}$ (7.57)")
    a.set_xlim(0, 18.5)
    _horizon_lines(a, rh, ytext=0.12)
    a.set_xlabel(r"$r\;[M]$"); a.set_ylabel(r"$\lambda(r)-\lambda(e_1)$")
    a.set_title(f"E = {E}, K = {K}: dos raíces complejas en $\\mathcal{{P}}_5$")
    a.legend(loc="upper right", bbox_to_anchor=(1.0, 0.98), fontsize=9.5)
    _stamp(a, f"máx |F_D − cuadratura| = {worst:.1e}", xy=(0.97, 0.3))

    L, R, half, e1, e2 = _bound_orbit_closed(E, K, nper=3, **kw)
    b.plot(L, R, color=C["s1"], label="inversión de λ(r) cerrada")
    lt, rt = integrate_radial(E, K, e1, L[-1], sign=+1, n=60, **kw)
    b.plot(lt, rt, "o", ms=5, mfc="white", mec=C["s2"], mew=1.3, label=r"EDO $r''=\mathcal{P}_5'(r)/2$")
    for x, lab in zip(rh[:2], ["$r_-$", "$r_+$"]):
        b.axhline(x, color=C["ink3"], ls="--", lw=0.8)
        b.text(L[-1] * 1.005, x, lab, va="center", fontsize=10.5)
    b.set_xlabel(r"$\lambda$"); b.set_ylabel(r"$r(\lambda)$")
    b.set_title(f"Órbita ligada: período en λ = {2*half:.5f}, cruza $r_+$")
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, fontsize=9.5)
    rint = np.interp(lt, L, R)
    _stamp(b, f"máx |inversión − EDO| = {np.max(np.abs(rint - rt)):.1e}", loc="lower right")

    t = np.linspace(0, 2 * np.pi, 200)
    for x, lab in zip(rh, ["$r_-$", "$r_+$", "$r_{++}$"]):
        c.plot(x * np.cos(t), x * np.sin(t), color=C["ink3"], lw=0.8, ls=(0, (4, 3)))
    ph = phi_of_lambda(L, K, P0["J"], 0.5, 0.64)
    c.plot(R * np.cos(ph), R * np.sin(ph), color=C["s1"], lw=1.2, label="ligada (3 períodos)")
    ls_, rs_ = integrate_radial(E, K, real[2], 0.6, sign=+1, n=600, rmax=rh[2] - 1e-3, **kw)
    lam_s = np.r_[-ls_[::-1], ls_[1:]]; r_s = np.r_[rs_[::-1], rs_[1:]]
    ph_s = phi_of_lambda(lam_s, K, P0["J"], 0.5, 0.64)
    c.plot(r_s * np.cos(ph_s), r_s * np.sin(ph_s), color=C["s3"], lw=1.6, label="dispersión (OFK)")
    c.text(0, rh[2] * 1.02, "$r_{++}$", ha="center", va="bottom", fontsize=10.5)
    c.set_aspect("equal"); c.set_xlim(-19.5, 19.5); c.set_ylim(-19.5, 21)
    c.set_xlabel(r"$r\cos\varphi$"); c.set_ylabel(r"$r\sin\varphi$")
    c.set_title(r"Proyección $(r\cos\varphi,\,r\sin\varphi)$ con $\varphi(\lambda)$ de 6.14")
    c.legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    return _save(fig, "T7_lauricella_radial.png")


# ----------------------------------------------------------------------------
# T8 — Precesión del periastro
# ----------------------------------------------------------------------------
def fig_T8_precesion():
    """Frecuencias epicíclicas (8.4–8.5), Δφ (8.7) vs integración directa; límite de Schwarzschild (A.44–A.46)."""
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.3))
    a, b, c = axs
    J = 3.6
    r = np.linspace(2.4, 60, 3000)
    a.plot(r, V8(r, J), color=C["s1"], label=r"$V_+(r)$, $J$=3.6, $q$=0")
    co = circular_orbits(J)
    a.axvspan(co[0], co[2], color=C["shade"], zorder=0)
    for x, kind, off in zip(co, ["inestable", "estable", "inestable"], [(1.5, 0.002), (2, -0.006), (1, -0.0075)]):
        y = V8(x, J)
        a.plot([x], [y], "o", ms=7, color=C["pos"] if kind == "estable" else C["neg"], mec="white", zorder=5)
        a.annotate(f"$r_0$ = {x:.2f}\n{kind}", (x, y), (x + off[0], y + off[1]), fontsize=9.5)
    a.set_ylim(0.935, 0.962); a.set_xlim(2.4, 60)
    a.set_xlabel(r"$r\;[M]$"); a.set_ylabel(r"$V_+$")
    a.set_title("Q = 0.3, γ = 0.001: la quintaesencia cierra la ventana")
    a.legend(loc="upper right", fontsize=9.5)

    worst = 0
    for qq, col in zip([-0.2, 0.0, 0.2], [C["s4"], C["s1"], C["s2"]]):
        Js = np.linspace(2.9, 7.0, 90)
        R0, DP = [], []
        for Jx in Js:
            cc = circular_orbits(Jx, q=qq, rmin=2.3, rmax=120)
            if len(cc) >= 2:
                for x in cc:
                    E0 = V8(x, Jx, q=qq)
                    if Rpp_circ(x, E0, Jx, q=qq) < 0:
                        R0.append(x); DP.append(precession_formula(x, Jx, q=qq))
        R0, DP = np.array(R0), np.array(DP)
        o = np.argsort(R0)
        b.plot(R0[o], DP[o], color=col, label=f"q = {qq:+.1f}  (8.7)")
    # puntos numéricos para q = 0 (recalcula J para cada r0 elegido)
    pts_r, pts_n, pts_f = [], [], []
    for Jx in np.linspace(3.0, 6.8, 16):
        cc = circular_orbits(Jx, rmin=2.3, rmax=120)
        st = [x for x in cc if Rpp_circ(x, V8(x, Jx), Jx) < 0]
        if st:
            x = st[0]
            try:
                pts_n.append(precession_direct(x, Jx)); pts_r.append(x); pts_f.append(precession_formula(x, Jx))
            except ValueError:
                pass
    b.plot(pts_r, pts_n, "o", ms=6, mfc="white", mec=C["ink"], mew=1.3, label="integración directa (q = 0)")
    b.set_xlabel(r"$r_0\;[M]$"); b.set_ylabel(r"$\Delta\varphi$ por órbita [rad]")
    b.set_title("Precesión en la ventana de estabilidad")
    b.legend(loc="upper right", fontsize=9.5)
    _stamp(b, f"máx |directa/8.7 − 1| = {np.max(np.abs(np.array(pts_n)/np.array(pts_f) - 1)):.1e}\n(δE = 10⁻⁵)", loc="lower left")

    r0 = np.geomspace(6.6, 2000, 200)
    Jsch = np.sqrt(r0**2 / (r0 - 3))
    form = np.array([precession_formula(x, j, Q=0.0, g=0.0) for x, j in zip(r0, Jsch)])
    exact = 2 * np.pi * (1 / np.sqrt(1 - 6 / r0) - 1)
    c.loglog(r0, exact, color=C["s1"], label=r"$2\pi[(1-6M/r_0)^{-1/2}-1]$ (A.44)")
    c.loglog(r0, 6 * np.pi / r0, color=C["s2"], ls="--", label=r"$6\pi M/r_0$ (A.46)")
    c.loglog(r0[::14], form[::14], "o", ms=5.5, mfc="white", mec=C["ink"], mew=1.2, label="ec. 8.7 con Q = γ = q = 0")
    c.axvline(6, color=C["ink3"], ls="--", lw=0.8)
    c.set_xlabel(r"$r_0\;[M]$"); c.set_ylabel(r"$\Delta\varphi$ [rad]")
    c.set_title("Límite clásico de Schwarzschild")
    c.legend(loc="upper right", fontsize=9.5)
    _stamp(c, f"máx |8.7 − A.44| = {np.max(np.abs(form - exact)):.1e}", loc="lower left")
    fig.tight_layout()
    return _save(fig, "T8_precesion_periastro.png")


# ----------------------------------------------------------------------------
# T9 — Deflexión
# ----------------------------------------------------------------------------
def fig_T9_deflexion():
    """δφ (8.70) vs cuadratura (8.8); resolvente Λ (8.24–8.25); campo débil (A.37, errata)."""
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.3))
    a, b, c = axs
    worst = 0
    qs = [-0.2, -0.1, 0.0, 0.1, 0.2]
    cols = [C["s4"], C["mid"], C["s1"], C["s3"], C["s2"]]
    bcs = {}
    for qq, col in zip(qs, cols):
        bc = optimize.brentq(lambda bb: abs(resolvent_Lambda(bb, qq)) - 1, 4.0, 6.5)
        bcs[qq] = bc
        bb = np.linspace(bc + 0.02, 20, 300)
        d = np.array([deflection_closed(x, qq)[0] for x in bb])
        a.plot(bb, d, color=col, lw=1.5, label=f"q = {qq:+.1f}")
        a.axvline(bc, color=col, lw=0.7, ls=":")
        sel = bb[::50]
        dq = np.array([deflection_quad(x, qq) for x in sel])
        a.plot(sel, dq, "o", ms=4.5, mfc="white", mec=col, mew=1.2)
        worst = max(worst, np.max(np.abs(dq - np.array([deflection_closed(x, qq)[0] for x in sel]))))
    bb = np.linspace(5, 20, 200)
    a.plot(bb, 4 / bb, color=C["ink"], ls="--", lw=1.2, label=r"$4M/b$")
    a.set_ylim(0, 4); a.set_xlim(4.8, 20)
    a.set_xlabel(r"$b\;[M]$"); a.set_ylabel(r"$\delta\varphi$ [rad]")
    a.set_title("Q = 0.3, γ = 0.001, E = 1; círculos: cuadratura")
    a.legend(loc="upper right", fontsize=9, ncol=2)
    _stamp(a, f"máx |8.70 − cuadratura| = {worst:.1e}", loc="lower left")

    bb = np.linspace(3.5, 12, 600)
    L = np.array([resolvent_Lambda(x, 0.0) for x in bb])
    nreal = np.array([np.sum(np.abs(np.roots(P4_deflection(x, 0.0)).imag) < 1e-9) for x in bb])
    b.plot(bb, L, color=C["s1"], label=r"$\Lambda(b)$, q = 0")
    b.axhline(1, color=C["ink3"], ls="--", lw=0.8); b.axhline(-1, color=C["ink3"], ls="--", lw=0.8)
    b.fill_between(bb, -1.6, 4.2, where=nreal == 4, color=C["shade"], zorder=0, label="4 raíces reales (numpy)")
    b.axvline(bcs[0.0], color=C["neg"], lw=1.0)
    b.text(bcs[0.0], 3.6, f"  $b_c$ = {bcs[0.0]:.4f}", fontsize=10.5)
    b.text(5.4, 1.6, "|Λ| ≥ 1: rama cosh\n(sin retorno: captura)", fontsize=9.5, color=C["ink2"])
    b.text(5.4, -0.9, "|Λ| < 1: rama cos (dispersión)", fontsize=9.5, color=C["ink2"])
    b.set_ylim(-1.6, 4.2); b.set_xlim(3.5, 12)
    b.set_xlabel(r"$b\;[M]$"); b.set_ylabel(r"$\Lambda=\frac{3}{2}\eta_3\sqrt{3/\eta_2^3}$")
    b.set_title("La resolvente detecta $b_c$: |Λ| = 1 si y sólo si hay raíz doble")
    b.legend(loc="upper right", fontsize=9.5)
    rr = np.roots(P4_deflection(bcs[0.0], 0.0))
    rr = np.sort(rr.real[rr.real > 1])
    _stamp(b, f"en $b_c$: raíces {rr[0]:.6f}, {rr[-1]:.6f}", loc="lower left")

    bb = np.geomspace(20, 3e4, 40)
    ratio, s2s = [], []
    for x in bb:
        d, s2, k2, _ = deflection_closed(x, 0.0, Q=0.0, g=0.0)
        ratio.append(d / (4 / x)); s2s.append(s2)
    c.semilogx(bb, ratio, color=C["s1"], label=r"$\delta\varphi/(4M/b)$")
    c.semilogx(bb, s2s, color=C["s2"], label=r"$\sin^2\psi=(r_F-r_4)/(r_D-r_4)$")
    c.axhline(1, color=C["ink3"], ls="--", lw=0.8)
    c.axhline(0.5, color=C["ink3"], ls=":", lw=0.8)
    c.text(25, 0.95, "A.37 supone sin²ψ → 1", fontsize=9.5, color=C["ink2"], va="top")
    c.text(25, 0.53, "el límite real es sin²ψ → 1/2  (ψ → π/4)", fontsize=9.5, color=C["ink2"])
    c.set_ylim(0.4, 1.2)
    c.set_xlabel(r"$b\;[M]$  (Schwarzschild: Q = γ = q = 0)"); c.set_ylabel("cociente adimensional")
    c.set_title("Campo débil: 4M/b es correcto; el límite de ψ en A.37 no")
    c.legend(loc="upper right", fontsize=9.5)
    fig.tight_layout()
    return _save(fig, "T9_deflexion.png")


# ----------------------------------------------------------------------------
# T10 — Fotones (App. A.5)
# ----------------------------------------------------------------------------
def fig_T10_fotones():
    """OFK (A.68), OSK (A.74), críticas (A.75–A.76) y captura (A.78) vs integración de b²r'' = P4'/2."""
    M, Q, g, K = 1.0, 0.8, 0.05, 10.0
    rh = horizons_numeric(M, Q, g)
    rU = np.sort(np.roots([g, -2, 6 * M, -4 * Q**2]).real)[1]
    EU2 = K**2 * lapse(rU, M, Q, g) / rU**2
    P4 = lambda b: np.array([1, g * b**2, -b**2, 2 * M * b**2, -Q**2 * b**2])

    def ode_check(b, phi0, r0, dr0, phis):
        dco = np.polyder(P4(b))
        sol = integrate.solve_ivp(lambda p, y: [y[1], np.polyval(dco, y[0]) / (2 * b**2)], [phi0, phis[-1]], [r0, dr0],
                                  t_eval=phis, rtol=1e-11, atol=1e-12)
        return sol.t, sol.y[0]

    def circles(ax):
        t = np.linspace(0, 2 * np.pi, 200)
        for x in rh[:2]:
            ax.plot(x * np.cos(t), x * np.sin(t), color=C["ink3"], lw=0.8, ls=(0, (4, 3)))
        ax.plot(rU * np.cos(t), rU * np.sin(t), color=C["neg"], lw=0.6, ls=":")
        ax.fill(rh[1] * np.cos(t), rh[1] * np.sin(t), color=C["shade"], zorder=0)
        ax.set_aspect("equal")

    fig, axs = plt.subplots(1, 4, figsize=(15, 4.4))
    worst = []
    # OFK
    ax = axs[0]; circles(ax)
    for E2, col in [(1.2, C["s3"]), (2.4, C["s1"]), (2.85, C["s2"])]:
        b = K / np.sqrt(E2)
        rD, rF, rf, r4 = np.sort(np.roots(P4(b)).real)[::-1]
        k2 = (rD - r4) * (rF - rf) / ((rF - r4) * (rD - rf)); Lam = (rD - r4) / (rF - r4)
        kap = np.sqrt((rD - rf) * (rF - r4)) / (2 * b)
        phinf = special.ellipkinc(np.arcsin(np.sqrt(1 / Lam)), k2) / kap
        ph = np.linspace(-phinf * 0.985, phinf * 0.985, 800)
        sn = special.ellipj(kap * ph, k2)[0]
        r = (rD - rF * Lam * sn**2) / (1 - Lam * sn**2)
        m_ = r < 22
        ax.plot(r[m_] * np.cos(ph[m_]), r[m_] * np.sin(ph[m_]), color=col, lw=1.5, label=f"E² = {E2}")
        pp = np.linspace(0, phinf * 0.9, 12)
        tt, rr = ode_check(b, 0, rD, 0, pp)
        snp = special.ellipj(kap * tt, k2)[0]
        worst.append(np.max(np.abs(rr - (rD - rF * Lam * snp**2) / (1 - Lam * snp**2)) / rr))
        ax.plot(rr * np.cos(tt), rr * np.sin(tt), "o", ms=4, mfc="white", mec=C["ink"], mew=1.0)
    ax.set_xlim(-22, 22); ax.set_ylim(-22, 22)
    ax.set_title("OFK (A.68): desde ∞ hasta $r_D$ y de vuelta", fontsize=11)
    ax.legend(loc="lower left", fontsize=9)
    # OSK
    ax = axs[1]; circles(ax)
    for E2, col in [(1.2, C["s3"]), (2.4, C["s1"]), (2.85, C["s2"])]:
        b = K / np.sqrt(E2)
        rD, rF, rf, r4 = np.sort(np.roots(P4(b)).real)[::-1]
        k2 = (rD - r4) * (rF - rf) / ((rF - r4) * (rD - rf)); Lt = (rF - rf) / (rD - rf)
        kap = np.sqrt((rD - rf) * (rF - r4)) / (2 * b)
        ph = np.linspace(-special.ellipk(k2) / kap, special.ellipk(k2) / kap, 600)
        sn = special.ellipj(kap * ph, k2)[0]
        r = (rF - rD * Lt * sn**2) / (1 - Lt * sn**2)
        ax.plot(r * np.cos(ph), r * np.sin(ph), color=col, lw=1.5, label=f"E² = {E2}")
        pp = np.linspace(0, special.ellipk(k2) / kap * 0.95, 10)
        tt, rr = ode_check(b, 0, rF, 0, pp)
        snp = special.ellipj(kap * tt, k2)[0]
        worst.append(np.max(np.abs(rr - (rF - rD * Lt * snp**2) / (1 - Lt * snp**2)) / rr))
        ax.plot(rr * np.cos(tt), rr * np.sin(tt), "o", ms=4, mfc="white", mec=C["ink"], mew=1.0)
    ax.set_xlim(-3.2, 3.2); ax.set_ylim(-3.2, 3.2)
    ax.set_title("OSK (A.74): de $r_F$ a $r_f$ cruzando $r_+$", fontsize=11)
    ax.legend(loc="lower left", fontsize=9)
    # críticas
    ax = axs[2]; circles(ax)
    bU = K / np.sqrt(EU2)
    rr4 = np.sort(np.roots(P4(bU)).real)
    r4, rf = rr4[0], rr4[1]
    dt = 2 * rU - rf - r4; kt = np.sqrt((rU - rf) * (rU - r4)) / bU; de = np.arccosh(dt / (rf - r4))
    rI = lambda p: rU + 2 * (rU - rf) * (rU - r4) / ((rf - r4) * np.cosh(kt * p + de) - dt)
    rII = lambda p: rU - 2 * (rU - rf) * (rU - r4) / ((rf - r4) * np.cosh(kt * p) + dt)
    ph = np.linspace(0.02, 9, 1500)
    r = rI(ph); m_ = r < 12
    ax.plot(r[m_] * np.cos(ph[m_]), r[m_] * np.sin(ph[m_]), color=C["s1"], lw=1.5, label="COFK (A.75)")
    ax.plot(rII(ph) * np.cos(ph), rII(ph) * np.sin(ph), color=C["s2"], lw=1.5, label="COSK (A.76)")
    for fun, p0 in [(rI, 0.5), (rII, 0.5)]:
        h = 1e-6
        pp = np.linspace(p0, 4, 10)
        tt, rr = ode_check(bU, p0, fun(p0), (fun(p0 + h) - fun(p0 - h)) / (2 * h), pp)
        worst.append(np.max(np.abs(rr - fun(tt)) / rr))
        ax.plot(rr * np.cos(tt), rr * np.sin(tt), "o", ms=4, mfc="white", mec=C["ink"], mew=1.0)
    ax.set_xlim(-6, 6); ax.set_ylim(-6, 6)
    ax.set_title(f"Críticas: espirales hacia $r_U$ = {rU:.3f}", fontsize=11)
    ax.legend(loc="lower left", fontsize=9)
    # captura
    ax = axs[3]; circles(ax)
    for E2, col in [(3.2, C["s1"]), (4.5, C["s3"])]:
        b = K / np.sqrt(E2)
        rr4 = np.roots(P4(b))
        re = np.sort(rr4[np.abs(rr4.imag) < 1e-9].real); cp = rr4[np.abs(rr4.imag) >= 1e-9]
        r4c, rfc = re
        A_ = np.sqrt(((rfc - (cp[0] + cp[1]) / 2) ** 2 - ((cp[0] - cp[1]) / 2) ** 2).real)
        B_ = np.sqrt(((r4c - (cp[0] + cp[1]) / 2) ** 2 - ((cp[0] - cp[1]) / 2) ** 2).real)
        kb = np.sqrt(A_ * B_) / b; kb2 = ((A_ + B_) ** 2 - (rfc - r4c) ** 2) / (4 * A_ * B_)
        rc = lambda p: (A_ * r4c - B_ * rfc - (A_ * r4c + B_ * rfc) * special.ellipj(kb * p, kb2)[1]) / (A_ - B_ - (A_ + B_) * special.ellipj(kb * p, kb2)[1])
        ph = np.linspace(0, 12, 6000)
        r = rc(ph)
        bad = np.where((r < 0) | (r > 20))[0]
        end = bad[0] if len(bad) else len(ph)
        ph, r = ph[:end], r[:end]
        ax.plot(r * np.cos(ph), r * np.sin(ph), color=col, lw=1.5, label=f"E² = {E2}")
        ax.plot(r * np.cos(-ph), r * np.sin(-ph), color=col, lw=1.5)
        h = 1e-6; p0 = ph[len(ph) // 5]
        pp = np.linspace(p0, ph[int(len(ph) * 0.8)], 8)
        tt, rr = ode_check(b, p0, rc(p0), (rc(p0 + h) - rc(p0 - h)) / (2 * h), pp)
        worst.append(np.max(np.abs(rr - rc(tt)) / rr))
        ax.plot(rr * np.cos(tt), rr * np.sin(tt), "o", ms=4, mfc="white", mec=C["ink"], mew=1.0)
    ax.set_xlim(-12, 12); ax.set_ylim(-12, 12)
    ax.set_title(f"Captura (A.78): $E^2>E_U^2$ = {EU2:.3f}", fontsize=11)
    ax.legend(loc="lower left", fontsize=9)
    for ax in axs:
        ax.set_xlabel(r"$x\;[M]$")
    axs[0].set_ylabel(r"$y\;[M]$")
    fig.suptitle(f"Fotones, M = 1, Q = 0.8, γ = 0.05, K = 10 · líneas: formas cerradas sn/cn/cosh · círculos: EDO · máx dif. relativa = {max(worst):.1e}",
                 fontsize=12, y=1.02)
    fig.tight_layout()
    return _save(fig, "T10_fotones.png")


# ----------------------------------------------------------------------------
# P1 — Póster resumen
# ----------------------------------------------------------------------------
def fig_P1_poster():
    """Póster: la cadena de la tesina, cada eslabón con su ecuación y su verificación."""
    kw = dict(M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5)
    rh = horizons_numeric(1, 0.8, 0.05)
    fig = plt.figure(figsize=(16, 8.6))
    gs = fig.add_gridspec(2, 4, hspace=0.55, wspace=0.32)
    steps = ["1 · Geometría  B(r)  (2.32)", "2 · Hamilton–Jacobi  V±  (3.21)", "3 · Poincaré  $\\mathcal{J}$ = L − qQm r̂  (4.16)",
             "4 · Ángulo θ(λ)  (5.16)", "5 · Azimut φ(λ)  (6.14)", "6 · Radio λ(r) Lauricella  (7.57)",
             "7 · Precesión Δφ  (8.7)", "8 · Deflexión δφ(b)  (8.70)"]
    axs = []
    for i in range(8):
        proj = "3d" if i == 2 else None
        axs.append(fig.add_subplot(gs[i // 4, i % 4], projection=proj))
    r = np.linspace(0.05, 22, 1500)
    a = axs[0]
    a.plot(r, lapse(r), color=C["s1"]); a.axhline(0, color=C["ink2"], lw=0.7)
    a.plot(rh, 0 * rh, "o", mfc="white", mec=C["s1"], mew=1.4)
    a.set_ylim(-1, 2); a.set_xlabel("r")
    a = axs[1]
    rr = np.linspace(rh[1] + 1e-4, rh[2] - 1e-4, 1500)
    a.plot(rr, Vpm(rr, 4, **kw), color=C["s1"]); a.plot(rr, Vpm(rr, 4, -1, **kw), color=C["s4"])
    rU, EU = barrier(4, 2, 10, **kw)
    a.axhline(0.85, color=C["s3"], lw=1); a.plot([rU], [EU], "o", color=C["neg"])
    a.set_xlabel("r")
    a = axs[2]
    Kx, Jx, qx = 1.5, 0.6, 1.5
    p = poincare(Kx, Jx, qx, 0.64)
    lam = np.linspace(0, 2 * np.pi / p["Jc"], 600)
    rhat, L, Jv = poincare_vector(lam, Kx, Jx, qx, 0.64)
    _sphere(a); _cone_surface(a, Jv[:, 0], p["thc"], 1.0)
    a.plot(*rhat, color=C["s2"], lw=1.6)
    d = Jv[:, 0] / np.linalg.norm(Jv[:, 0]); a.quiver(0, 0, 0, *(1.3 * d), color=C["ink"], arrow_length_ratio=0.1)
    _clean3d(a); a.view_init(18, -58)
    a = axs[3]
    p0 = poincare(); lam = np.linspace(0, 2 * 2 * np.pi / p0["Jc"], 800)
    a.plot(lam, np.degrees(theta_of_lambda(lam)), color=C["s1"])
    for v in (p0["th1"], p0["th2"], p0["thc"]):
        a.axhline(np.degrees(v), color=C["ink3"], ls="--", lw=0.7)
    a.set_xlabel("λ"); a.set_ylabel("θ [°]")
    a = axs[4]
    a.plot(lam, phi_of_lambda(lam), color=C["s1"]); a.plot(lam[::60], integrate.cumulative_trapezoid(dphi_dlambda(lam), lam, initial=0)[::60], "o", mfc="white", mec=C["s2"])
    a.set_yticks([0, 2 * np.pi, 4 * np.pi]); a.set_yticklabels(["0", "2π", "4π"]); a.set_xlabel("λ")
    a = axs[5]
    Lb, Rb, half, e1, e2 = _bound_orbit_closed(0.85, 4.0, nper=2, n=200, **kw)
    a.plot(Lb, Rb, color=C["s1"]); a.axhline(rh[1], color=C["ink3"], ls="--", lw=0.7)
    a.set_xlabel("λ"); a.set_ylabel("r")
    a = axs[6]
    pts = []
    for Jx_ in np.linspace(3.0, 6.8, 50):
        st = [x for x in circular_orbits(Jx_, rmin=2.3, rmax=120) if Rpp_circ(x, V8(x, Jx_), Jx_) < 0]
        if st:
            pts.append((st[0], precession_formula(st[0], Jx_)))
    pts = np.array(sorted(pts))
    a.plot(pts[:, 0], pts[:, 1], color=C["s1"]); a.set_xlabel("r₀"); a.set_ylabel("Δφ")
    a = axs[7]
    bb = np.linspace(5.2, 20, 200)
    a.plot(bb, [deflection_closed(x, 0.0)[0] for x in bb], color=C["s1"]); a.plot(bb, 4 / bb, color=C["ink"], ls="--", lw=1)
    a.set_ylim(0, 3); a.set_xlabel("b")
    checks = chequeos(verbose=False)
    notes = ["Cardano = numérico, 1e-14", "raíces de P₅ sobre V₊, 1e-16", "r̂·$\\mathcal{J}$ = −qQm, 1e-15", "T_θ = 2π/$\\mathcal{J}$, isócrono",
             "Δφ = 2π si |J| > |qQm|", "F_D = cuadratura, 1e-13", "Δφ = 5.2106 en r₀ = 9.16", "b_c = 5.1397, |Λ| = 1"]
    for i, (a, t, n) in enumerate(zip(axs, steps, notes)):
        a.set_title(t, fontsize=12, loc="left")
        if i != 2:
            a.text(0.02, -0.32, r"$\checkmark$ " + n, transform=a.transAxes, fontsize=10, color=C["ink2"])
        else:
            a.text2D(0.02, -0.05, r"$\checkmark$ " + n, transform=a.transAxes, fontsize=10, color=C["ink2"])
    for i in range(7):
        if i == 3:
            continue
        x0 = axs[i].get_position().x1; x1 = axs[i + 1].get_position().x0; y = axs[i].get_position().y1 + 0.015
        fig.add_artist(FancyArrowPatch((x0 + 0.004, y), (x1 - 0.004, y), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=12, color=C["ink3"]))
    fig.suptitle("Partícula cargada en un agujero negro diónico con quintaesencia: de la métrica a los observables", fontsize=16, y=0.99)
    fig.text(0.5, 0.945, f"M = 1, Qe = 0.48, Qm = 0.64, γ = 0.05, m = 1, q = 0.5, K = 4, J = 3 (Cap. 8: Q = 0.3, γ = 0.001)  ·  {sum(c_[-1] for c_ in checks)}/{len(checks)} chequeos contra la tesina dentro de tolerancia",
             ha="center", fontsize=11.5, color=C["ink2"])
    return _save(fig, "P1_poster_resumen.png")


# ----------------------------------------------------------------------------
# Animaciones
# ----------------------------------------------------------------------------
def _write_anim(frames_fn, nframes, name, fps=14, figsize=(9.6, 4.2), dpi=80, pingpong=True):
    """Renderiza fotogramas con frames_fn(fig, k) y exporta GIF (pillow) + MP4 (ffmpeg)."""
    from PIL import Image
    os.makedirs(ANI, exist_ok=True)
    tmp = os.path.join(ANI, "_tmp_" + name)
    os.makedirs(tmp, exist_ok=True)
    imgs = []
    for k in range(nframes):
        fig = plt.figure(figsize=figsize, dpi=dpi)
        frames_fn(fig, k)
        p = os.path.join(tmp, f"f{k:04d}.png")
        fig.savefig(p, dpi=dpi, bbox_inches=None)
        plt.close(fig)
        imgs.append(Image.open(p).convert("RGB"))
    seq = imgs + imgs[-2:0:-1] if pingpong else imgs
    pal = [im.quantize(colors=96, method=Image.Quantize.MEDIANCUT) for im in seq]
    gif = os.path.join(ANI, name + ".gif")
    pal[0].save(gif, save_all=True, append_images=pal[1:], duration=int(1000 / fps), loop=0, optimize=True)
    print("  →", os.path.relpath(gif), f"{os.path.getsize(gif)/1e6:.2f} MB")
    if shutil.which("ffmpeg"):
        lst = os.path.join(tmp, "seq")
        os.makedirs(lst, exist_ok=True)
        for i, im in enumerate(seq):
            im.save(os.path.join(lst, f"s{i:04d}.png"))
        mp4 = os.path.join(ANI, name + ".mp4")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", os.path.join(lst, "s%04d.png"),
                        "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "26", mp4], check=True)
        print("  →", os.path.relpath(mp4), f"{os.path.getsize(mp4)/1e6:.2f} MB")
    shutil.rmtree(tmp)
    return gif


def anim_A1_promedio_cono():
    """Promedio temporal sobre el cono: ⟨dφ/dλ⟩ → 𝒥 (Fig. 5.1) y ⟨cos θ⟩ → ξ0 (5.10)."""
    Kx, Jx, qx, Qm = 1.5, 1.2, 1.5, 0.64
    p = poincare(Kx, Jx, qx, Qm)
    T = 2 * np.pi / p["Jc"]
    lam = np.linspace(1e-3, 6 * T, 3000)
    rhat, L, Jv = poincare_vector(lam, Kx, Jx, qx, Qm)
    ph = phi_of_lambda(lam, Kx, Jx, qx, Qm)
    xi = np.cos(theta_of_lambda(lam, Kx, Jx, qx, Qm))
    avg_dphi = ph / lam
    avg_xi = (integrate.cumulative_trapezoid(xi, lam, initial=0) + xi[0] * lam[0]) / lam
    N = 60
    idx = np.linspace(30, len(lam) - 1, N).astype(int)
    d = Jv[:, 0] / np.linalg.norm(Jv[:, 0])
    pred = p["Jc"] * 0.5 * (np.sign(Jx + qx * Qm) + np.sign(Jx - qx * Qm))   # Δφ por período / T_θ

    def draw(fig, k):
        i = idx[k]
        ax = fig.add_axes([0.0, 0.02, 0.42, 0.9], projection="3d")
        _sphere(ax); _cone_surface(ax, d, p["thc"], 1.0, alpha=0.10)
        ax.plot(*rhat[:, :i], color=C["s2"], lw=1.5)
        ax.plot(*rhat[:, i:i + 1], "o", color=C["s2"], ms=5)
        ax.quiver(0, 0, 0, *(1.3 * d), color=C["ink"], arrow_length_ratio=0.1)
        ax.text(*(1.4 * d), "$\\mathcal{J}$", fontsize=13)
        _clean3d(ax); ax.view_init(18, -58)
        ax.set_title("Cono de Poincaré: el vector r̂(λ) nunca sale del cono", fontsize=10.5)
        a1 = fig.add_axes([0.52, 0.58, 0.45, 0.32])
        a1.plot(lam[:i] / T, avg_dphi[:i], color=C["s1"])
        a1.axhline(pred, color=C["ink"], ls="--", lw=1)
        a1.set_xlim(0, 6); a1.set_ylim(0, 4.5); a1.set_xticklabels([])
        a1.set_ylabel("$\\langle d\\varphi/d\\lambda\\rangle$")
        a1.set_title(f"promedio acumulado = {avg_dphi[i]:.4f}   ·   predicción $\\mathcal{{J}}$ = {pred:.4f}", fontsize=10.5)
        a2 = fig.add_axes([0.52, 0.14, 0.45, 0.32])
        a2.plot(lam[:i] / T, avg_xi[:i], color=C["s3"])
        a2.axhline(p["xi0"], color=C["ink"], ls="--", lw=1)
        a2.set_xlim(0, 6); a2.set_ylim(-1, 1)
        a2.set_xlabel("λ / T_θ"); a2.set_ylabel("$\\langle\\cos\\theta\\rangle$")
        a2.set_title(f"promedio acumulado = {avg_xi[i]:+.4f}   ·   ξ₀ = {p['xi0']:+.4f}", fontsize=10.5)
    return _write_anim(draw, N, "A1_promedio_cono")


def anim_A2_barrido_energia():
    """Barrido de E a través de E_U (K = 4): V₊(r), raíces de P5 y órbita proyectada (Figs. 7.3–7.6)."""
    kw = dict(M=1.0, Q=0.8, Qe=0.48, g=0.05, m=1.0, q=0.5)
    K = 4.0
    rh = horizons_numeric(1, 0.8, 0.05)
    rU, EU = barrier(K, 2, 10, **kw)
    Es = np.linspace(0.80, 1.00, 60)
    rr = np.linspace(rh[1] + 1e-4, rh[2] - 1e-4, 1200)
    V = Vpm(rr, K, **kw)
    orbits = []
    for E in Es:
        real, cpx = split_roots(P5_coef(E, K, **kw))
        rin = real[(real > rh[1]) & (real < rh[2])]
        if E < EU and len(rin) >= 2:
            r0 = rin[-1]
            l, r = integrate_radial(E, K, r0, 1.2, sign=+1, n=900, rmax=rh[2] - 1e-3, **kw)
            l = np.r_[-l[::-1], l[1:]]; r = np.r_[r[::-1], r[1:]]
            kind = "dispersión (OFK): rebota en el punto de retorno"
        else:
            l, r = integrate_radial(E, K, rh[2] - 1e-3, 3.0, sign=-1, n=900, rmin=rh[0], **kw)
            kind = "captura (OSK): cruza r₊ sin retorno"
        orbits.append((l, r, rin, kind))

    def draw(fig, k):
        E = Es[k]
        l, r, rin, kind = orbits[k]
        a = fig.add_axes([0.07, 0.15, 0.4, 0.72])
        a.plot(rr, V, color=C["s1"])
        a.axhline(E, color=C["s2"], lw=1.2)
        a.plot([rU], [EU], "o", color=C["neg"], ms=5)
        if len(rin):
            a.plot(rin, [E] * len(rin), "o", mfc="white", mec=C["s2"], mew=1.4, ms=6)
        a.set_xlim(0, 18.5); a.set_ylim(0.3, 1.1)
        a.set_xlabel("r [M]"); a.set_ylabel("V₊(r), E")
        for x, lab in zip(rh[1:], ["r₊", "r₊₊"]):
            a.axvline(x, color=C["ink3"], ls="--", lw=0.7); a.text(x, 1.07, " " + lab, fontsize=10)
        a.set_title(f"E = {E:.4f}   ({'E < E_U' if E < EU else 'E > E_U'} = {EU:.4f})", fontsize=11)
        b = fig.add_axes([0.55, 0.1, 0.4, 0.8])
        t = np.linspace(0, 2 * np.pi, 200)
        for x in rh:
            b.plot(x * np.cos(t), x * np.sin(t), color=C["ink3"], lw=0.7, ls=(0, (4, 3)))
        b.plot(rU * np.cos(t), rU * np.sin(t), color=C["neg"], lw=0.6, ls=":")
        ph = phi_of_lambda(l, K, 3.0, 0.5, 0.64)
        b.plot(r * np.cos(ph), r * np.sin(ph), color=C["s2"], lw=1.5)
        b.set_aspect("equal"); b.set_xlim(-19, 19); b.set_ylim(-19, 19)
        b.set_xticks([]); b.set_yticks([])
        b.set_title(kind, fontsize=10.5)
    return _write_anim(draw, len(Es), "A2_barrido_energia")


def anim_A3_barrido_carga():
    """Barrido de q: cos θc = −qQm/𝒥 (4.23), banda θ1,2 (5.7) y T_θ = 2π/𝒥 (5.18)."""
    K, J, Qm = 1.5, 0.6, 0.64
    qs = np.linspace(-3, 3, 60)
    th = np.array([[poincare(K, J, q, Qm)[k] for k in ("thc", "th1", "th2")] for q in qs])

    def draw(fig, k):
        q = qs[k]
        p = poincare(K, J, q, Qm)
        lam = np.linspace(0, 2 * np.pi / p["Jc"], 400)
        rhat, L, Jv = poincare_vector(lam, K, J, q, Qm)
        d = Jv[:, 0] / np.linalg.norm(Jv[:, 0])
        ax = fig.add_axes([0.0, 0.02, 0.42, 0.9], projection="3d")
        _sphere(ax); _cone_surface(ax, d, p["thc"], 1.0, alpha=0.12)
        ax.plot(*rhat, color=C["s2"], lw=1.6)
        ax.quiver(0, 0, 0, *(1.3 * d), color=C["ink"], arrow_length_ratio=0.1)
        ax.quiver(0, 0, 0, 0, 0, 1.3, color=C["ink3"], arrow_length_ratio=0.1)
        _clean3d(ax); ax.view_init(18, -58)
        ax.set_title(f"q = {q:+.2f}:  θc = {np.degrees(p['thc']):.1f}°,  T_θ = {2*np.pi/p['Jc']:.3f}", fontsize=10.5)
        a = fig.add_axes([0.53, 0.28, 0.44, 0.6])
        a.plot(qs, np.degrees(th[:, 0]), color=C["s1"], label="θc (respecto de $\\mathcal{J}$)")
        a.plot(qs, np.degrees(th[:, 1]), color=C["s3"], label="θ₁, θ₂ (respecto de z)")
        a.plot(qs, np.degrees(th[:, 2]), color=C["s3"])
        a.axvline(q, color=C["ink3"], lw=0.8)
        a.plot([q] * 3, np.degrees(th[k]), "o", mfc="white", mec=C["ink"], ms=5)
        a.axhline(90, color=C["rule"], lw=0.7)
        a.set_xlabel("q  (K = 1.5, J = 0.6, Qm = 0.64)"); a.set_ylabel("ángulo [°]")
        a.set_ylim(0, 180); a.set_xlim(-3, 3)
        a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=9)
        a.set_title("q → 0: θc → 90° (plano)", fontsize=10.5)
    return _write_anim(draw, len(qs), "A3_barrido_carga")


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------
TAREAS = {
    "T1": fig_T1_horizontes, "T2": fig_T2_potencial, "T3": fig_T3_cono_poincare, "T4": fig_T4_azimutal,
    "T5": fig_T5_temporal, "T6": fig_T6_caida_radial, "T7": fig_T7_lauricella, "T8": fig_T8_precesion,
    "T9": fig_T9_deflexion, "T10": fig_T10_fotones, "P1": fig_P1_poster,
    "A1": anim_A1_promedio_cono, "A2": anim_A2_barrido_energia, "A3": anim_A3_barrido_carga,
}

if __name__ == "__main__":
    pedidas = [a.upper() for a in sys.argv[1:]]
    if not pedidas or "CHEQUEOS" in pedidas:
        print("== chequeos() ==")
        chequeos()
    for k, f in TAREAS.items():
        if not pedidas or k in pedidas:
            print(f"== {k}: {f.__doc__.strip().splitlines()[0]}")
            f()
