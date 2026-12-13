#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 10 — figuras de órbitas (estilo de la tesina: EB Garamond, mathtext, sin grillas).

  cap10_banda_theta        órbita ligada de una partícula cargada, a = 0 (cono de Poincaré) frente a
                           a ≠ 0 (banda θ_min–θ_max), formato de Hackmann y Xu (2013, Figs. 12-13)
  cap10_regiones_fotones   regiones de fotones (órbitas esféricas nulas) variando a y Q con γ pequeño,
                           formato de Sun et al. (2022, Fig. 2)
  cap10_regiones_fotones_gamma   idem variando γ (Sun et al. 2022, Fig. 3)
  cap10_regiones_cargadas  regiones de órbitas esféricas de una partícula masiva cargada con E fijo,
                           q > 0 frente a q < 0

Cada figura se guarda SÓLO si pasan sus verificaciones numéricas (assert):
  banda:     integración de las ecuaciones de Hamilton completas (fuerza de Lorentz del dión rotante)
             con H = ½ g^{μν}(Π_μ − qA_μ)(Π_ν − qA_ν); g^{μν} se invierte simbólicamente desde g_{μν}.
             Se exige |H + ½| < 1e-10, constante de Carter conservada, y r, θ dentro de los intervalos
             que dan las raíces de R(r) y Θ(θ) (fórmulas de Hamilton–Jacobi, independientes).
  fotones:   (i) las fórmulas cerradas (ξ, η, desigualdad de la región, signo de R'') se comparan con
             la resolución numérica directa de R = R' = 0 y Θ ≥ 0; (ii) con el Δ_r de Sun et al.
             (monopolo NO lineal, m(r) = M r³/(r³+Q³)) se reproducen sus valores críticos citados.
  cargadas:  cada punto de la región se comprueba resolviendo R = R' = 0 numéricamente.
Salida: TesinaParte2/cap10_rotacion/graficos/
"""
import os
import sys
import numpy as np
import sympy as sp
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import ListedColormap
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(AQUI, "..", "..", ".."))
OUT = os.path.join(os.path.dirname(AQUI), "graficos")
FONTS = os.path.join(RAIZ, "python", "fonts")
for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
    font_manager.fontManager.addfont(os.path.join(FONTS, f))
mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12, "axes.titlesize": 12,
                     "legend.fontsize": 10, "axes.unicode_minus": False, "savefig.dpi": 220})
AZUL, ROJO, VERDE, GRIS = "#1f4fbf", "#c8202b", "#2a8c4a", "0.45"
NARANJA, CELESTE = "#f08a24", "#2b6fd6"


def guardar(fig, nombre):
    os.makedirs(OUT, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{nombre}.{ext}"), bbox_inches="tight")
    plt.close(fig)
    print("  ->", nombre)


# =====================================================================
# 1. Banda θ_min – θ_max frente al cono de Poincaré
# =====================================================================
def hamiltoniano_simbolico():
    """H(r, θ, P_r, P_θ; E, J, a, Qe, Qm, γ, q) desde la métrica (13) y el potencial (14) del cap.,
    invirtiendo g_{μν} simbólicamente (no se usa ninguna fórmula cerrada de g^{μν})."""
    r, th, Pr, Pth, E, J, a, Qe, Qm, g, q, M = sp.symbols("r th Pr Pth E J a Qe Qm g q M", real=True)
    S = r**2 + a**2*sp.cos(th)**2
    D = -g*r**3 + r**2 - 2*M*r + Qe**2 + Qm**2 + a**2
    s2 = sp.sin(th)**2
    gtt = -(D - a**2*s2)/S
    gtp = -a*s2*(r**2 + a**2 - D)/S
    gpp = s2*((r**2 + a**2)**2 - a**2*D*s2)/S
    blk = sp.Matrix([[gtt, gtp], [gtp, gpp]]).inv()
    blk = blk.applyfunc(sp.simplify)
    At = (-Qe*r + Qm*a*sp.cos(th))/S
    Ap = (Qe*r*a*s2 - Qm*sp.cos(th)*(r**2 + a**2))/S
    Pt, Pp = -E - q*At, J - q*Ap
    H = sp.Rational(1, 2)*(blk[0, 0]*Pt**2 + 2*blk[0, 1]*Pt*Pp + blk[1, 1]*Pp**2 + D/S*Pr**2 + Pth**2/S)
    dt = blk[0, 0]*Pt + blk[0, 1]*Pp            # ∂H/∂Π_t
    dp = blk[1, 0]*Pt + blk[1, 1]*Pp            # ∂H/∂Π_φ
    args = (r, th, Pr, Pth, E, J, a, Qe, Qm, g, q, M)
    f = lambda e: sp.lambdify(args, e, "numpy")
    return dict(H=f(H), dr=f(sp.diff(H, Pr)), dth=f(sp.diff(H, Pth)), dPr=f(-sp.diff(H, r)),
                dPth=f(-sp.diff(H, th)), dt=f(dt), dph=f(dp))


def R_poly(a, E, J, K2, q, Qe, Qm, g, M=1.0):
    P = np.poly1d([E, -q*Qe, a*a*E - a*J])
    D = np.poly1d([-g, 1, -2*M, Qe**2 + Qm**2 + a*a])
    return P*P - D*np.poly1d([1, 0, K2]), D


def Theta(th, a, E, J, K2, p):
    T = J - a*E*np.sin(th)**2 + p*np.cos(th)
    return K2 - T**2/np.sin(th)**2 - a**2*np.cos(th)**2


def theta_rango(a, E, J, K2, p):
    b = [a*a*(1 - E*E), -2*a*E*p, -(K2 + p*p + a*a + 2*a*E*(J - a*E)), -2*p*(J - a*E), K2 - (J - a*E)**2]
    rr = np.roots(b) if a > 0 else np.roots(b[2:])
    x = np.sort(rr[(abs(rr.imag) < 1e-9) & (abs(rr.real) <= 1)].real)
    return np.arccos(x[-1]), np.arccos(x[0])          # θ_min, θ_max


def integrar_orbita(Hs, a, E, J, K, q, Qe, Qm, g, M, r0, th0, tau):
    K2 = K*K
    p = q*Qm
    R, D = R_poly(a, E, J, K2, q, Qe, Qm, g, M)
    Pr0 = np.sqrt(max(R(r0), 0.0))/D(r0)
    Pth0 = np.sqrt(max(Theta(th0, a, E, J, K2, p), 0.0))
    par = (E, J, a, Qe, Qm, g, q, M)

    def rhs(_, y):
        r, th, Pr, Pth, t, ph = y
        return [Hs["dr"](r, th, Pr, Pth, *par), Hs["dth"](r, th, Pr, Pth, *par),
                Hs["dPr"](r, th, Pr, Pth, *par), Hs["dPth"](r, th, Pr, Pth, *par),
                Hs["dt"](r, th, Pr, Pth, *par), Hs["dph"](r, th, Pr, Pth, *par)]
    sol = solve_ivp(rhs, (0, tau), [r0, th0, Pr0, Pth0, 0.0, 0.0], method="DOP853",
                    rtol=1e-13, atol=1e-13, dense_output=True)
    ts = np.linspace(0, tau, 40000)
    r, th, Pr, Pth, t, ph = sol.sol(ts)
    Hv = Hs["H"](r, th, Pr, Pth, *par)
    T = J - a*E*np.sin(th)**2 + p*np.cos(th)
    Kc = Pth**2 + T**2/np.sin(th)**2 + a**2*np.cos(th)**2       # constante de Carter (m = 1)
    return dict(r=r, th=th, ph=ph, H=Hv, K=Kc, R=R, H0=Hs["H"](r0, th0, Pr0, Pth0, *par))


def fig_banda():
    M, g, Qe, Qm, q, K, E, a1 = 1.0, 0.001, 0.2, 0.6, -4.0, 5.0, 0.934, 0.4
    p = q*Qm
    J = np.sqrt(K**2 + p**2)                      # J = 𝒥: con a = 0 el eje z de BL apunta según 𝒥⃗
    thc = np.arccos(-p/J)
    Hs = hamiltoniano_simbolico()
    fig = plt.figure(figsize=(11.0, 9.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], hspace=0.10, wspace=0.10)
    datos = []
    for col, a in enumerate((0.0, a1)):
        R, D = R_poly(a, E, J, K*K, q, Qe, Qm, g, M)
        rr = np.roots(R.coeffs)
        rr = np.sort(rr[abs(rr.imag) < 1e-9].real)
        hz = np.sort(np.roots(D.coeffs).real)
        ext = rr[(rr > hz[1]) & (rr < hz[2])]
        # par de raíces con R > 0 entre ellas (órbita ligada)
        k = [i for i in range(len(ext) - 1) if R(0.5*(ext[i] + ext[i + 1])) > 0][0]
        rp, ra = ext[k], ext[k + 1]
        thmin, thmax = (thc, thc) if a == 0 else theta_rango(a, E, J, K*K, p)
        th0 = thc if a == 0 else 0.5*(thmin + thmax)
        o = integrar_orbita(Hs, a, E, J, K, q, Qe, Qm, g, M, 0.5*(rp + ra), th0, 3000.0)
        # ---------------- verificaciones ----------------
        dH = np.max(abs(o["H"] + 0.5))
        dK = np.max(abs(o["K"] - K*K))
        assert dH < 1e-10, f"H no se conserva: {dH}"
        assert dK < 1e-8, f"Carter no se conserva: {dK}"
        assert o["r"].min() > rp - 1e-6 and o["r"].max() < ra + 1e-6, "r fuera de [r_p, r_a]"
        tol = 1e-6
        assert o["th"].min() > thmin - tol and o["th"].max() < thmax + tol, "θ fuera de la banda"
        # que la órbita recorra efectivamente los extremos (la banda es la envolvente)
        assert o["r"].min() < rp + 1e-2 and o["r"].max() > ra - 1e-2
        if a > 0:
            assert o["th"].min() < thmin + 1e-3 and o["th"].max() > thmax - 1e-3
        print(f"  a = {a}: r ∈ [{rp:.4f}, {ra:.4f}] (num. [{o['r'].min():.4f}, {o['r'].max():.4f}]),"
              f" θ ∈ [{np.degrees(thmin):.3f}°, {np.degrees(thmax):.3f}°]"
              f" (num. [{np.degrees(o['th'].min()):.3f}°, {np.degrees(o['th'].max()):.3f}°]),"
              f" max|H+½| = {dH:.1e}, max|ΔK²| = {dK:.1e}, r+ = {hz[1]:.4f}")
        datos.append((a, rp, ra, thmin, thmax, dH))
        # ---------------- dibujo ----------------
        r, th, ph = o["r"], o["th"], o["ph"]
        x, y, z = r*np.sin(th)*np.cos(ph), r*np.sin(th)*np.sin(ph), r*np.cos(th)
        ax = fig.add_subplot(gs[0, col], projection="3d")
        ax.plot(x, y, z, color=AZUL if a == 0 else ROJO, lw=0.45)
        u, v = np.mgrid[0:2*np.pi:40j, 0:np.pi:20j]
        ax.plot_surface(hz[1]*np.cos(u)*np.sin(v), hz[1]*np.sin(u)*np.sin(v), hz[1]*np.cos(v),
                        color="0.2", alpha=0.6, lw=0)
        L = 24
        ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.set_zlim(-4, 20)
        ax.set_box_aspect((1, 1, 0.5), zoom=1.25)
        ax.set_xlabel("$x$"); ax.set_ylabel("$y$"); ax.set_zlabel("$z$")
        ax.grid(False)
        for eje in (ax.xaxis, ax.yaxis, ax.zaxis):
            eje.pane.set_alpha(0.0)
        ax.view_init(elev=14, azim=-60)
        ax.set_title(("(a) $a=0$: cono de Poincaré" if a == 0 else rf"(b) $a={a}$: banda $\theta_{{\min}}$–$\theta_{{\max}}$"),
                     pad=-8)
        # proyección (ρ, z), ρ = r sin θ ≥ 0 (cada punto rotado al plano φ = 0)
        ax2 = fig.add_subplot(gs[1, col])
        rho = r*np.sin(th)
        ax2.plot(rho, z, color=AZUL if a == 0 else ROJO, lw=0.6 if a else 2.2, zorder=1)
        rl = np.linspace(0, 30, 2)
        for tt, ls in ((thmin, ":"), (thmax, ":")):
            ax2.plot(rl*np.sin(tt), rl*np.cos(tt), ls=ls, color="k", lw=0.9, zorder=2)
        if a > 0:
            ax2.plot(rl*np.sin(thc), rl*np.cos(thc), ls="--", color=AZUL, lw=0.9, alpha=0.8)
        for rad in (rp, ra):
            tl = np.linspace(0, np.pi, 200)
            ax2.plot(rad*np.sin(tl), rad*np.cos(tl), color=GRIS, lw=0.6, ls="--")
        tl = np.linspace(0, np.pi, 200)
        ax2.fill(np.r_[hz[1]*np.sin(tl), 0], np.r_[hz[1]*np.cos(tl), hz[1]], color="0.2")
        ax2.set_xlim(0, 28); ax2.set_ylim(-6, 22); ax2.set_aspect("equal")
        ax2.set_xlabel(r"$\rho=r\sin\theta$"); ax2.set_ylabel(r"$z=r\cos\theta$")
        if a == 0:
            ax2.set_title(rf"(c) proyección: recta $\cos\theta_c=-qQ_m/\mathcal{{J}}$, $\theta_c={np.degrees(thc):.1f}^\circ$",
                          fontsize=11)
        else:
            ax2.set_title(rf"(d) proyección: $\theta\in[{np.degrees(thmin):.1f}^\circ,\,{np.degrees(thmax):.1f}^\circ]$"
                          r" (discontinua: cono con $a=0$)", fontsize=11)
    fig.suptitle(rf"$M=1,\ Q_e={Qe},\ Q_m={Qm},\ \gamma={g},\ q={q:g},\ E={E},\ K={K:g},\ J=\mathcal{{J}}="
                 rf"\sqrt{{K^2+q^2Q_m^2}}={J:.4f}$", y=1.0, fontsize=12)
    fig.subplots_adjust(top=0.93)
    guardar(fig, "cap10_banda_theta")
    return datos


# =====================================================================
# 2. Regiones de fotones
# =====================================================================
def Delta_maxwell(r, a, Q, g, M=1.0):
    return r**2 - 2*M*r + Q**2 + a**2 - g*r**3


def Delta_sun(r, a, Q, g, M=1.0, w=-2/3):
    """Δ_r de Sun et al. (2022), ec. (2): monopolo magnético NO lineal, m(r) = M r³/(r³ + Q³)."""
    return r**2 + a**2 - 2*M*r**4/(Q**3 + r**3) - g*r**(1 - 3*w)


def derivadas(Df, r, h=1e-5, **kw):
    D0 = Df(r, **kw)
    D1 = (Df(r + h, **kw) - Df(r - h, **kw))/(2*h)
    D2 = (Df(r + h, **kw) - 2*D0 + Df(r - h, **kw))/h**2
    return D0, D1, D2


def region_fotones(Df, a, X, Z, **kw):
    """Desigualdad (19) de Sun et al.: 16 r² a² Δ sin²θ ≥ (4rΔ − ΣΔ')², y signo de R'' (ec. 20).
    Devuelve máscara de la región, máscara de estables (R'' < 0) y Δ en la grilla (r, θ) del plano."""
    r = np.sqrt(X**2 + Z**2)
    th = np.arctan2(X, Z)
    D0, D1, D2 = derivadas(Df, r, a=a, **kw)
    S = r**2 + a**2*np.cos(th)**2
    reg = (16*r**2*a**2*D0*np.sin(th)**2 >= (4*r*D0 - S*D1)**2) & (D0 > 0)
    Rpp = 8*(r**2 + 2*r*D0/D1 - 2*r**2*D0*D2/D1**2)
    return reg, reg & (Rpp < 0), D0


def chequeo_fotones_directo(Df, a, r, th, **kw):
    """Comprobación independiente de un punto (r, θ): resolver R(r) = R'(r) = 0 en (ξ, η) con un
    método numérico genérico, partiendo de varias semillas que NO usan las fórmulas cerradas, y
    derivando R por diferencias finitas. Devuelve (Θ(θ) ≥ 0, R'' < 0, Θ/η) o None si no converge."""
    from scipy.optimize import root
    h = 1e-5
    Rf = lambda rr, xi, eta: ((rr**2 + a**2) - a*xi)**2 - Df(rr, a=a, **kw)*eta
    ecs = lambda v: [Rf(r, *v), (Rf(r + h, *v) - Rf(r - h, *v))/(2*h)]
    for semilla in ([0.0, 10.0], [5.0, 30.0], [-5.0, 30.0], [2.0, 5.0], [10.0, 100.0], [-10.0, 100.0]):
        sol = root(ecs, semilla, method="hybr", tol=1e-14)
        xi, eta = sol.x
        if eta > 1e-6 and max(abs(np.array(ecs(sol.x)))) < 1e-8*max(1.0, eta):
            Rpp = (Rf(r + h, xi, eta) - 2*Rf(r, xi, eta) + Rf(r - h, xi, eta))/h**2
            Th = eta - (xi - a*np.sin(th)**2)**2/np.sin(th)**2   # Θ con m = 0, K = η (Carter de la tesina)
            return Th >= 0, Rpp < 0, Th/eta
    return None


def panel_fotones(ax, Df, a, Q, g, lim, titulo, **kw):
    n = 700
    xs = np.linspace(-lim, lim, n)
    X, Z = np.meshgrid(xs, xs)
    reg, est, D0 = region_fotones(Df, a, np.abs(X) + 1e-9, Z, Q=Q, g=g, **kw)
    ax.contourf(X, Z, (D0 < 0).astype(float), levels=[0.5, 1.5], colors=["0.75"])
    ax.contour(X, Z, D0, levels=[0], colors="0.35", linewidths=0.6)
    ax.contourf(X, Z, (reg & ~est).astype(float), levels=[0.5, 1.5], colors=[NARANJA])
    ax.contourf(X, Z, est.astype(float), levels=[0.5, 1.5], colors=[CELESTE])
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
    ax.set_title(titulo, fontsize=10)
    ax.tick_params(labelsize=8)
    # chequeo independiente: puntos al azar dentro de la región (naranja y celeste) y fuera de ella
    # (con Δ > 0), comparando la máscara con la resolución directa de R = R' = 0 y Θ(θ) ≥ 0
    rng = np.random.default_rng(1)
    nchk = 0
    if a == 0:
        # con a = 0 la región se reduce a esferas de fotones: raíces de 4Δ − rΔ' = 0 con Δ > 0
        rs = np.linspace(0.02, 1.5*lim, 300000)
        D0r, D1r, D2r = derivadas(Df, rs, a=0.0, Q=Q, g=g, **kw)
        f = 4*D0r - rs*D1r
        for k in np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0]:
            rph = brentq(lambda x: 4*Df(x, a=0.0, Q=Q, g=g, **kw) - x*derivadas(Df, x, a=0.0, Q=Q, g=g, **kw)[1],
                         rs[k], rs[k + 1])
            D0p, D1p, D2p = derivadas(Df, rph, a=0.0, Q=Q, g=g, **kw)
            if D0p <= 0:
                continue
            Rpp = 8*(rph**2 + 2*rph*D0p/D1p - 2*rph**2*D0p*D2p/D1p**2)
            tl = np.linspace(0, 2*np.pi, 400)
            ax.plot(rph*np.sin(tl), rph*np.cos(tl), color=CELESTE if Rpp < 0 else NARANJA, lw=2.0)
            if Q == 0 and g == 0:
                assert abs(rph - 3.0) < 1e-6
        return 0
    for mascara, esperado in ((reg & ~est, (True, False)), (est, (True, True)), (~reg & (D0 > 0), (False, None))):
        idx = np.argwhere(mascara & (np.abs(X) > 0.05*lim))
        if len(idx) == 0:
            continue
        for i, j in idx[rng.choice(len(idx), size=min(15, len(idx)), replace=False)]:
            x, z = abs(X[i, j]) + 1e-9, Z[i, j]
            rr, th = np.hypot(x, z), np.arctan2(x, z)
            out = chequeo_fotones_directo(Df, a, rr, th, Q=Q, g=g, **kw)
            if out is None or abs(out[2]) < 1e-3:      # punto pegado al borde: no decide
                continue
            assert out[0] == esperado[0], ("región", a, Q, g, rr, th, out)
            if esperado[1] is not None:
                assert out[1] == esperado[1], ("estabilidad", a, Q, g, rr, th, out)
            nchk += 1
    return nchk


def gamma_extremo(Df, a, Q):
    """γ para el cual r_+ y r_c se juntan: el máximo local de Δ entre ellos toca cero."""
    def maxD(g):
        rs = np.linspace(0.05, 80.0, 160000)
        D = Df(rs, a=a, Q=Q, g=g)
        k = np.argmin(D[rs < 3.0])                    # mínimo de Δ (entre r_- y r_+)
        return D[k:].max()
    return brentq(maxD, 1e-3, 0.3)


def fig_fotones():
    # ---- (0) validación contra Sun et al.: valores críticos citados en su texto ----
    def Qcrit(Df, a, g):
        def minD(Q):
            rs = np.linspace(0.05, 3.0, 6000)
            return Df(rs, a=a, Q=Q, g=g).min()
        return brentq(minD, 0.05, 1.5)
    Qc05, Qc09 = Qcrit(Delta_sun, 0.5, 0.0), Qcrit(Delta_sun, 0.9, 0.0)
    print(f"  Sun et al.: Q_c(a=0.5) = {Qc05:.4f} (texto: ≈0.908), Q_c(a=0.9) = {Qc09:.4f} (texto: ≈0.493)")
    assert abs(Qc05 - 0.908) < 2e-3 and abs(Qc09 - 0.493) < 2e-3
    # γ crítico (r_+ = r_c) para a = Q = 0.3: su Fig. 3 llega hasta γ = 0.1255
    gc = gamma_extremo(Delta_sun, 0.3, 0.3)
    print(f"  Sun et al.: γ_c(a=Q=0.3) = {gc:.4f} (último panel de su Fig. 3: 0.1255)")
    assert 0.1255 <= gc < 0.128
    Qc05m, Qc09m = Qcrit(Delta_maxwell, 0.5, 0.0), Qcrit(Delta_maxwell, 0.9, 0.0)
    print(f"  Maxwell (esta tesina): Q_c(a=0.5) = {Qc05m:.4f} (√0.75 = {np.sqrt(0.75):.4f}),"
          f" Q_c(a=0.9) = {Qc09m:.4f} (√0.19 = {np.sqrt(0.19):.4f})")
    assert abs(Qc05m - np.sqrt(0.75)) < 1e-4 and abs(Qc09m - np.sqrt(0.19)) < 1e-4
    # con Q = 0 ambas métricas coinciden exactamente (Kerr + quintaesencia, ω = −2/3)
    rs = np.linspace(0.1, 10, 50)
    assert np.allclose(Delta_sun(rs, a=0.7, Q=0.0, g=0.03), Delta_maxwell(rs, a=0.7, Q=0.0, g=0.03))

    # ---- (a) variando a y Q, γ = 0.001 (filas a = 0, 0.5, 0.9; columnas Q) ----
    g = 0.001
    filas = [0.0, 0.5, 0.9]
    fig, axs = plt.subplots(3, 4, figsize=(11.0, 8.6), sharex=True, sharey=True)
    ntot = 0
    for i, a in enumerate(filas):
        Qext = Qcrit(Delta_maxwell, a, g)
        for j, Q in enumerate(sorted([0.0, 0.3, 0.6, Qext])):
            if Q == Qext:
                tit = rf"$a={a:g},\ Q={Q:.3f}$ (extremo)"
            elif Q > Qext:
                tit = rf"$a={a:g},\ Q={Q:g}$ (sin horizonte)"
            else:
                tit = rf"$a={a:g},\ Q={Q:g}$"
            ntot += panel_fotones(axs[i, j], Delta_maxwell, a, Q, g, 4.0, tit)
    for ax in axs[-1]:
        ax.set_xlabel(r"$r\sin\theta$")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$r\cos\theta$")
    fig.suptitle(rf"Regiones de fotones, $M=1$, $\gamma={g}$, $Q^2=Q_e^2+Q_m^2$ ($Q$ extremo: $r_-=r_+$)",
                 y=0.995)
    fig.tight_layout()
    guardar(fig, "cap10_regiones_fotones")
    print(f"  {ntot} puntos de la región comprobados resolviendo R = R' = 0 directamente")

    # ---- (b) variando γ con a = Q ----
    fig, axs = plt.subplots(3, 4, figsize=(11.0, 8.6))
    ntot = 0
    for i, aq in enumerate([0.3, 0.5, 0.7]):
        gext = gamma_extremo(Delta_maxwell, aq, aq)
        print(f"  a = Q = {aq}: γ extremo = {gext:.5f}")
        for j, gg in enumerate([0.001, 0.05, 0.1, gext*0.999]):
            lim = 6.0
            ntot += panel_fotones(axs[i, j], Delta_maxwell, aq, aq, gg, lim,
                                  rf"$a=Q={aq:g},\ \gamma={gg:.4g}$")
            axs[i, j].set_xlim(-lim, lim); axs[i, j].set_ylim(-lim, lim)
    for ax in axs[-1]:
        ax.set_xlabel(r"$r\sin\theta$")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$r\cos\theta$")
    fig.suptitle(r"Regiones de fotones al variar $\gamma$ (última columna: $\gamma$ extremo, $r_+=r_c$)", y=0.995)
    fig.tight_layout()
    guardar(fig, "cap10_regiones_fotones_gamma")
    print(f"  {ntot} puntos comprobados (γ)")


# =====================================================================
# 3. Regiones de órbitas esféricas de una partícula cargada con E fijo
# =====================================================================
def mapa_cargadas(a, E, q, Qe, Qm, g, X, Z, M=1.0):
    """Con E fijo, R = R' = 0 en un radio r da una cuadrática para u = 𝒫(r) = (r²+a²)E − aJ − qQ_e r:
       (Δ'/Δ) u² − 2(2rE − qQ_e) u + 2rΔ = 0,  K² = u²/Δ − r²,  J = [(r²+a²)E − qQ_e r − u]/a.
    El punto (r, θ) pertenece a la región si alguna rama tiene K² ≥ 0, Θ(θ) ≥ 0 y dt/dλ > 0."""
    r = np.hypot(X, Z); th = np.arctan2(X, Z)
    D = r*r - 2*M*r + Qe**2 + Qm**2 + a*a - g*r**3
    D1 = 2*r - 2*M - 3*g*r*r; D2 = 2 - 6*g*r
    b = 2*r*E - q*Qe; disc = b*b - 2*r*D1
    ok = (D > 0) & (disc >= 0)
    reg = np.zeros_like(r, bool); est = np.zeros_like(r, bool)
    for s in (1, -1):
        with np.errstate(all="ignore"):
            u = D*(b + s*np.sqrt(disc))/D1
            K2 = u*u/D - r*r
            J = ((r*r + a*a)*E - q*Qe*r - u)/a
            T = J - a*E*np.sin(th)**2 + q*Qm*np.cos(th)
            Th = K2 - T**2/np.sin(th)**2 - a*a*np.cos(th)**2
            tdot = (r*r + a*a)*u/D + a*T
            Rpp = 2*b*b + 4*u*E - D2*(r*r + K2) - 4*r*D1 - 2*D      # R'' en la órbita esférica
        m = ok & (K2 >= 0) & (Th >= 0) & (tdot > 0)
        reg |= m
        est |= m & (Rpp < 0)
    return reg, est, D


def chequeo_cargada_directo(a, E, q, Qe, Qm, g, r, th, M=1.0):
    """Independiente: resolver R(r) = R'(r) = 0 en (J, K²) con root() desde semillas genéricas
    (R derivado por diferencias finitas) y evaluar Θ(θ), dt/dλ y R''. Devuelve (pertenece, estable)."""
    from scipy.optimize import root
    h = 1e-5
    def Rf(rr, J, K2):
        P = (rr*rr + a*a)*E - a*J - q*Qe*rr
        return P*P - (rr*rr - 2*M*rr + Qe**2 + Qm**2 + a*a - g*rr**3)*(rr*rr + K2)
    ecs = lambda v: [Rf(r, *v)/r**4, (Rf(r + h, *v) - Rf(r - h, *v))/(2*h)/r**3]
    sols = []
    for J0 in (-40, -15, -5, 0, 5, 15, 40):
        for K0 in (1, 10, 40, 150):
            sol = root(ecs, [J0, K0], method="hybr", tol=1e-14)
            if sol.success and max(abs(np.array(ecs(sol.x)))) < 1e-10:
                if not any(np.allclose(sol.x, s_, rtol=1e-6, atol=1e-6) for s_ in sols):
                    sols.append(sol.x)
    D = r*r - 2*M*r + Qe**2 + Qm**2 + a*a - g*r**3
    pert, estab = False, False
    for J, K2 in sols:
        T = J - a*E*np.sin(th)**2 + q*Qm*np.cos(th)
        Th = K2 - T**2/np.sin(th)**2 - a*a*np.cos(th)**2
        u = (r*r + a*a)*E - a*J - q*Qe*r
        if K2 >= 0 and Th >= 0 and (r*r + a*a)*u/D + a*T > 0:
            pert = True
            estab = (Rf(r + h, J, K2) - 2*Rf(r, J, K2) + Rf(r - h, J, K2))/h**2 < 0
    return pert, estab, sols


def fig_cargadas():
    M, a, E, Qe, Qm, g = 1.0, 0.4, 0.95, 0.2, 0.6, 0.001
    lim = 22.0
    xs = np.linspace(1e-3, lim, 700); zs = np.linspace(-lim, lim, 1400)
    X, Z = np.meshgrid(xs, zs)
    fig, axs = plt.subplots(1, 3, figsize=(11.5, 4.9), sharey=True)
    Hs = hamiltoniano_simbolico()
    rng = np.random.default_rng(2)
    for ax, q in zip(axs, (2.0, 0.0, -2.0)):
        reg, est, D = mapa_cargadas(a, E, q, Qe, Qm, g, X, Z, M)
        for sgn in (1, -1):
            ax.contourf(sgn*X, Z, (D < 0).astype(float), levels=[0.5, 1.5], colors=["0.75"])
            ax.contour(sgn*X, Z, D, levels=[0], colors="0.35", linewidths=0.6)
            ax.contourf(sgn*X, Z, (reg & ~est).astype(float), levels=[0.5, 1.5], colors=[NARANJA])
            ax.contourf(sgn*X, Z, est.astype(float), levels=[0.5, 1.5], colors=[CELESTE])
        ax.axhline(0, color="0.6", lw=0.5, ls=":")
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.set_xlabel(r"$r\sin\theta$")
        ax.set_title(rf"$q={q:g}$:  $qQ_e={q*Qe:g},\ qQ_m={q*Qm:g}$", fontsize=11)
        # (i) chequeo puntual independiente: dentro (naranja y celeste) y fuera (Δ > 0)
        n = 0
        for mascara, esperado in ((reg & ~est, (True, False)), (est, (True, True)), (~reg & (D > 0), (False, None))):
            idx = np.argwhere(mascara & (np.hypot(X, Z) < lim))
            if len(idx) == 0:
                continue
            for i, j in idx[rng.choice(len(idx), size=min(12, len(idx)), replace=False)]:
                rr, th = np.hypot(X[i, j], Z[i, j]), np.arctan2(X[i, j], Z[i, j])
                # descartar puntos pegados a un borde de la máscara (decisión ambigua en la grilla)
                vec = mascara[max(i-2, 0):i+3, max(j-2, 0):j+3]
                if not vec.all():
                    continue
                pert, estab, _ = chequeo_cargada_directo(a, E, q, Qe, Qm, g, rr, th, M)
                assert pert == esperado[0], ("región", q, rr, th)
                if esperado[1] is not None:
                    assert estab == esperado[1], ("estabilidad", q, rr, th)
                n += 1
        # (ii) una órbita esférica estable integrada con Hamilton: r constante y θ en su banda
        idx = np.argwhere(est & (X > 0.3))
        if len(idx):
            i, j = idx[len(idx)//2]
            rr, th = np.hypot(X[i, j], Z[i, j]), np.arctan2(X[i, j], Z[i, j])
            _, _, sols = chequeo_cargada_directo(a, E, q, Qe, Qm, g, rr, th, M)
            for J, K2 in sols:
                if K2 < 0:
                    continue
                if Theta(th, a, E, J, K2, q*Qm) < 0:
                    continue
                o = integrar_orbita(Hs, a, E, J, np.sqrt(K2), q, Qe, Qm, g, M, rr, th, 2000.0)
                thmin, thmax = theta_rango(a, E, J, K2, q*Qm)
                dr = np.max(abs(o["r"] - rr))/rr
                assert np.max(abs(o["H"] + 0.5)) < 1e-10 and dr < 1e-5, (q, dr)
                assert o["th"].min() > thmin - 1e-6 and o["th"].max() < thmax + 1e-6
                tt = np.linspace(thmin, thmax, 2)
                for sgn in (1, -1):
                    ax.plot(sgn*o["r"]*np.sin(o["th"]), o["r"]*np.cos(o["th"]), color="k", lw=0.5)
                print(f"  q = {q:g}: órbita esférica estable r = {rr:.3f}, J = {J:.4f}, K² = {K2:.4f},"
                      f" θ ∈ [{np.degrees(thmin):.2f}°, {np.degrees(thmax):.2f}°], max|Δr|/r = {dr:.1e},"
                      f" max|H+½| = {np.max(abs(o['H'] + 0.5)):.1e}")
                break
        print(f"  q = {q:g}: {n} puntos comprobados resolviendo R = R' = 0 directamente")
    axs[0].set_ylabel(r"$r\cos\theta$")
    fig.suptitle(rf"Órbitas esféricas de una partícula cargada con $E={E}$:  $M=1,\ a={a},\ Q_e={Qe},"
                 rf"\ Q_m={Qm},\ \gamma={g}$", y=1.0)
    fig.tight_layout()
    guardar(fig, "cap10_regiones_cargadas")


if __name__ == "__main__":
    pedidas = sys.argv[1:] or ["banda", "fotones", "cargadas"]
    for p in pedidas:
        {"banda": fig_banda, "fotones": fig_fotones, "cargadas": fig_cargadas}[p]()
