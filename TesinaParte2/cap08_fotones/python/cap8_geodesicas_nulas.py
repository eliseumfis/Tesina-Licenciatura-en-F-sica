#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 8 (después de la deflexión y de la órbita crítica): geodésicas nulas directas,
de lente y de anillo (clasificación de Gralla, Holz y Wald 2019, formato de la Fig. 9 de
Kumaran y Övgün 2022), número total de órbitas n(b) y la versión original para la
partícula ultrarrelativista cargada (sigma = qQ/E).

Ecuación de órbita (sección de deflexión, Q_m = 0, Q = Q_e, b = J/E, u = 1/r):
    (du/dphi)^2 = f(u) = (1 - sigma u)^2/b^2 - u^2 B(1/u)
               = -Q^2 u^4 + 2M u^3 + (sigma^2/b^2 - 1) u^2 + (gamma - 2 sigma/b^2) u + 1/b^2
(sigma = 0: fotón).  Observador estático en r_O < r_++ (u_O = 1/r_O).  Se lanza el rayo
hacia adentro desde r_O; si f tiene un cero u_D en (u_O, u_+) el rayo rebota y vuelve a r_O:
    phi_tot = 2 int_{u_O}^{u_D} du/sqrt(f);
si no, cae al horizonte:  phi_tot = int_{u_O}^{u_+} du/sqrt(f).
n = phi_tot/(2 pi): directa n < 3/4, lente 3/4 < n < 5/4, anillo n > 5/4.

Verifica:
  [1] SymPy: f(u) coincide con la ec. de órbita de la tesina (8.9) y con la factorización
      (1 - sigma u)^2 - b^2 u^2 B; ecuación de segundo orden u'' = -sigma(1 - sigma u)/b^2 - w'(u)/2.
  [2] Schwarzschild con observador lejano: fronteras b = 5.02, 5.19, 5.23, 6.17 de GHW 2019.
  [3] La deflexión cerrada de la tesina (8.61), con las raíces por la vía de Cardano (8.12-8.35),
      contra la cuadratura phi_tot(u_O = 0) - pi, para sigma = 0 (y sigma != 0).
  [4] phi_tot por cuadratura contra la integración directa de u'' (solve_ivp), desde r_O = 50.
  [5] b_c = r_ph/sqrt(B(r_ph)) (sigma = 0) y b_C(sigma) de la cuártica crítica contra la tabla
      tab:critica de la sección de órbita crítica.
  [6] Comportamiento logarítmico cerca de b_c: n ~ -ln|b - b_c|/(2 pi lambda), lambda = sqrt(f''(u_c)/2),
      igual a ambos lados de b_c (coeficiente comparado con el numérico).

Salida: graficos/cap8_anillos, cap8_n_de_b, cap8_anillos_cargados (pdf, png).
"""
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import ellipkinc
import matplotlib.pyplot as plt

from fotones_comun import B, horizontes, r_fotones, b_critico, estilo, guardar

M, Q = 1.0, 0.3            # cap. 8: Q = Q_e (Q_m = 0)
RO = 50.0                  # observador estático
G_CAP8 = 0.001
G_FIG = 0.01               # valor de gamma de las figuras (justificación en el .tex y en [7])
C_DIR, C_LEN, C_ANI = "black", "#e8a33a", "#c8202b"


# ----------------------------------------------------------------------------
# Núcleo
# ----------------------------------------------------------------------------
def coef(b, s=0.0, M=M, Q=Q, g=G_CAP8):
    """Coeficientes de f(u) (mayor grado primero)."""
    return np.array([-Q**2, 2*M, s**2/b**2 - 1, g - 2*s/b**2, 1/b**2])


def u_retorno(b, uO, s=0.0, M=M, Q=Q, g=G_CAP8):
    """Menor raíz real de f en (u_O, u_+) (punto de retorno exterior), o None."""
    up = 1/horizontes(M, Q, g)[1]
    rts = np.roots(coef(b, s, M, Q, g))
    rts = sorted(x.real for x in rts if abs(x.imag) < 1e-9*max(1, abs(x.real)) and uO < x.real < up)
    return rts[0] if rts else None


def phi_tot(b, uO, s=0.0, M=M, Q=Q, g=G_CAP8):
    """Ángulo total barrido desde r_O (hasta volver a r_O o hasta r_+). Devuelve (phi, rebota)."""
    c = coef(b, s, M, Q, g)
    if np.polyval(c, uO) < 0:
        raise ValueError("b mayor que el máximo permitido en r_O")
    uD = u_retorno(b, uO, s, M, Q, g)
    if uD is not None:
        qd, _ = np.polydiv(c, np.array([-1.0, uD]))           # f = (u_D - u) q(u)
        h = lambda t: 2/np.sqrt(np.polyval(qd, uD - t*t))     # u = u_D - t^2
        return 2*quad(h, 0, np.sqrt(uD - uO), limit=400, epsabs=1e-12, epsrel=1e-12)[0], True
    up = 1/horizontes(M, Q, g)[1]
    return quad(lambda u: 1/np.sqrt(np.polyval(c, u)), uO, up, limit=400, epsabs=1e-12, epsrel=1e-12)[0], False


def n_de_b(b, uO, s=0.0, **k):
    return phi_tot(b, uO, s, **k)[0]/(2*np.pi)


def rayo(b, uO, s=0.0, M=M, Q=Q, g=G_CAP8, npts=1500):
    """Integra u'' = -s(1 - s u)/b^2 - w'(u)/2 desde u_O hacia adentro. Devuelve (Phi, u, phi_final)."""
    up = 1/horizontes(M, Q, g)[1]
    c = coef(b, s, M, Q, g)
    du0 = np.sqrt(max(np.polyval(c, uO), 0.0))

    def rhs(p, y):
        u, v = y
        wp = 2*u - 6*M*u**2 + 4*Q**2*u**3 - g
        return [v, -s*(1 - s*u)/b**2 - wp/2]

    def ev_h(p, y):
        return y[0] - up*(1 - 1e-9)
    ev_h.terminal, ev_h.direction = True, 1

    def ev_o(p, y):
        return y[0] - uO
    ev_o.terminal, ev_o.direction = True, -1
    sol = solve_ivp(rhs, (0, 200.0), [uO, du0], method="DOP853", rtol=1e-12, atol=1e-14,
                    events=(ev_h, ev_o), dense_output=True)
    pf = sol.t[-1]
    P = np.linspace(0, pf, npts)
    U = sol.sol(P)[0]
    deriva = np.max(np.abs(sol.y[1]**2 - np.polyval(c, sol.y[0])))
    return P, U, pf, deriva


# ----------------------------------------------------------------------------
# Deflexión de la tesina (8.12-8.35 y 8.58-8.61), vía Cardano
# ----------------------------------------------------------------------------
def raices_tesina(b, s, M=M, Q=Q, g=G_CAP8):
    c3, c2, c1, c0 = g*b**2 - 2*s, s**2 - b**2, 2*M*b**2, -Q**2*b**2
    E = c2 - 3*c3**2/8
    T = c1 - c2*c3/2 + c3**3/8
    G = c0 - c1*c3/4 + c2*c3**2/16 - 3*c3**4/256
    e2 = E**2/48 + G/4                                    # (8.23)
    e3 = E**3/864 + T**2/64 - E*G/24                      # (8.24)
    Lam = 3/(2*e2)*e3*np.sqrt(3/e2)
    if abs(Lam) < 1:
        U = np.sqrt(e2/3)*2*np.cos(np.arccos(Lam)/3)
    else:
        raise ValueError("fuera de la rama de dispersión |Lambda| < 1")
    al = np.sqrt(U - E/6)
    be = 2*al**2 + E/2 + T/(4*al)
    xi = 2*al**2 + E/2 - T/(4*al)
    x = [al + np.sqrt(al**2 - be), al - np.sqrt(al**2 - be), -al + np.sqrt(al**2 - xi), -al - np.sqrt(al**2 - xi)]
    return [xx - c3/4 for xx in x], (e2, e3, Lam)


def deflexion_tesina(b, s=0.0, M=M, Q=Q, g=G_CAP8):
    (rD, rF, rf, r4), _ = raices_tesina(b, s, M, Q, g)
    k2 = (rF - rf)*(rD - r4)/((rF - r4)*(rD - rf))
    psi = np.arcsin(np.sqrt((rF - r4)/(rD - r4)))
    return 4*b/np.sqrt((rD - rf)*(rF - r4))*ellipkinc(psi, k2) - np.pi


def b_C(s, M=M, Q=Q, g=G_CAP8):
    """Umbral de captura de la cuártica crítica (sección de órbita crítica)."""
    rh = horizontes(M, Q, g)[1]
    rts = np.roots([-g, 2 - s*g, -6*M, 4*Q**2 + 2*s*M, -2*s*Q**2]) if g else np.roots([2.0, -6*M, 4*Q**2 + 2*s*M, -2*s*Q**2])
    rr = [x.real for x in rts if abs(x.imag) < 1e-10 and rh < x.real < 30 and x.real > s]
    bfr = lambda r: (r - s)/np.sqrt(B(r, M, Q, g))
    rc = min(rr, key=bfr)
    return rc, bfr(rc)


def fronteras(uO, s=0.0, M=M, Q=Q, g=G_CAP8, bmax=12.0):
    """b donde n = 3/4 y 5/4, a ambos lados de b_c."""
    _, bc = b_C(s, M, Q, g)
    n = lambda b: n_de_b(b, uO, s, M=M, Q=Q, g=g)
    bmin = 1e-3 if s == 0 else max(1e-3, 1.01*abs(s))
    out = []
    for lev in (0.75, 1.25):
        out.append(brentq(lambda b: n(b) - lev, bmin + 0.5, bc - 1e-10, xtol=1e-12))
        out.append(brentq(lambda b: n(b) - lev, bc + 1e-10, bmax, xtol=1e-12))
    return sorted(out), bc


# ----------------------------------------------------------------------------
# Verificaciones
# ----------------------------------------------------------------------------
def verificaciones():
    print("[1] SymPy")
    u, b, s, Ms, Qs, g, J, E, q = sp.symbols("u b sigma M Q gamma J E q", real=True)
    w = u**2 - 2*Ms*u**3 + Qs**2*u**4 - g*u
    f = (1 - s*u)**2/b**2 - w
    tes89 = -Qs**2*u**4 + 2*Ms*u**3 + (q**2*Qs**2/J**2 - 1)*u**2 + (g - 2*E*q*Qs/J**2)*u + 1/b**2
    print("    f - (8.9) con J = bE, q = sigma E/Q :",
          sp.simplify(f - tes89.subs(J, b*E).subs(q, s*E/Qs)))
    print("    f - [(1-su)^2 - b^2 u^2 B]/b^2      :",
          sp.simplify(f - ((1 - s*u)**2 - b**2*u**2*(1 - 2*Ms*u + Qs**2*u**2 - g/u))/b**2))
    print("    d/dphi(u'^2 = f) => u'' = f'(u)/2 = -s(1-su)/b^2 - w'/2 :",
          sp.simplify(sp.diff(f, u)/2 - (-s*(1 - s*u)/b**2 - sp.diff(w, u)/2)))

    print("\n[2] Schwarzschild, observador lejano (u_O = 0): fronteras de GHW 2019 (5.02, 5.19, 5.23, 6.17)")
    fr, bc = fronteras(0.0, 0.0, M, 0.0, 0.0)
    print(f"    b_c = {bc:.6f} (3 sqrt 3 = {3*np.sqrt(3):.6f});  n = 3/4, 5/4 en b = {['%.4f' % x for x in fr]}")

    print("\n[3] Deflexión de la tesina (8.61, raíces de Cardano) contra la cuadratura (u_O = 0)")
    for gg in (0.0, G_CAP8):
        for ss in (0.0, 0.06, -0.06):
            for bb in (5.6, 8.0, 20.0, 100.0):
                if gg == 0 and ss != 0:
                    continue
                try:
                    d1 = deflexion_tesina(bb, ss, g=gg)
                except ValueError:
                    continue
                d2 = phi_tot(bb, 0.0, ss, g=gg)[0] - np.pi
                print(f"    gamma={gg:<6} sigma={ss:+.2f} b={bb:6.1f}: (8.61) = {d1:.12f}   cuadratura = {d2:.12f}   dif = {abs(d1 - d2):.1e}")
    # (8.28)-(8.29) en función de b y sigma
    bb_, ss_, Mm, Qq, gg_ = sp.symbols("b sigma M Q gamma", positive=True)
    c3, c2, c1, c0 = gg_*bb_**2 - 2*ss_, ss_**2 - bb_**2, 2*Mm*bb_**2, -Qq**2*bb_**2
    Es = c2 - 3*c3**2/8
    Ts = c1 - c2*c3/2 + c3**3/8
    Gs = c0 - c1*c3/4 + c2*c3**2/16 - 3*c3**4/256
    tes828 = bb_**4/48 - Mm*gg_*bb_**4/8 - Qq**2*bb_**2/4 + Mm*ss_*bb_**2/4 - ss_**2*bb_**2/24 + ss_**4/48
    tes829 = (-bb_**6/864 + Mm*gg_*bb_**6/96 - Qq**2*gg_**2*bb_**6/64 + Mm**2*bb_**4/16 - Qq**2*bb_**4/24
              - Mm*ss_*bb_**4/48 + Qq**2*gg_*ss_*bb_**4/16 + ss_**2*bb_**4/288 - Mm*gg_*ss_**2*bb_**4/96
              + Mm*ss_**3*bb_**2/48 - Qq**2*ss_**2*bb_**2/48 - ss_**4*bb_**2/288 + ss_**6/864)
    print("    (8.28): eta2 - [E^2/48 + G/4] =", sp.expand(tes828 - (Es**2/48 + Gs/4)))
    print("    (8.29): eta3 - [E^3/864 + T^2/64 - EG/24] =", sp.expand(tes829 - (Es**3/864 + Ts**2/64 - Es*Gs/24)))
    # raíces de Cardano contra numpy
    rts, (e2, e3, Lam) = raices_tesina(8.0, 0.0)
    rnp = sorted(np.roots([1, G_CAP8*64, -64, 2*64, -Q**2*64]).real, reverse=True)
    print(f"    raíces (b = 8): Cardano {['%.10f' % x for x in rts]}\n                    numpy   {['%.10f' % x for x in rnp]}  (Lambda = {Lam:.4f})")

    print("\n[4] phi_tot: cuadratura contra integración de u'' desde r_O = 50 (gamma = 0.01)")
    for bb in (2.0, 4.5, 5.30, 5.36, 5.40, 6.0, 9.0):
        p1, reb = phi_tot(bb, 1/RO, 0.0, g=G_FIG)
        _, _, p2, der = rayo(bb, 1/RO, 0.0, g=G_FIG)
        print(f"    b={bb:5.2f} ({'rebota' if reb else 'cae   '}): cuadratura = {p1:.10f}   EDO = {p2:.10f}   dif = {abs(p1 - p2):.1e}   deriva |u'^2 - f| = {der:.1e}")

    print("\n[5] b_c y b_C(sigma)")
    for gg in (0.0, G_CAP8, G_FIG):
        rp = r_fotones(M, Q, gg)
        print(f"    gamma={gg}: r_ph = {rp:.6f}, b_c = r_ph/sqrt(B) = {b_critico(M, Q, gg):.6f}, cuártica crítica (sigma=0): {b_C(0.0, g=gg)[1]:.6f}")
    for qq, ref in ((-0.2, 5.244150), (0.0, 5.139724), (0.2, 5.034580)):
        rc, bc = b_C(qq*Q)
        print(f"    q={qq:+.1f} (sigma={qq*Q:+.2f}): r_c = {rc:.6f}, b_C = {bc:.6f}   tabla tab:critica: {ref:.6f}")

    print("\n[6] Divergencia logarítmica de n cerca de b_c (gamma = 0.01, r_O = 50)")
    _, bc = b_C(0.0, g=G_FIG)
    uc = 1/r_fotones(M, Q, G_FIG)
    # f(u) ~ (1/b^2 - 1/b_c^2) + (1/2) f''(u_c)(u - u_c)^2  =>  phi ~ -(2 o 1) ln|b - b_c| / sqrt(-f''/2)
    fpp = np.polyval(np.polyder(coef(bc, 0.0, g=G_FIG), 2), uc)
    lam = np.sqrt(fpp/2)
    for lado, sig, fac in (("b > b_c (rebota)", +1, 1), ("b < b_c (cae)   ", -1, 1)):
        e1, e2_ = 1e-6, 1e-8
        d = (n_de_b(bc + sig*e2_, 1/RO, g=G_FIG) - n_de_b(bc + sig*e1, 1/RO, g=G_FIG))/np.log(e1/e2_)
        print(f"    {lado}: dn/d(-ln|b-b_c|) numérico = {d:.6f}   predicho 1/(2 pi lambda) = {fac/(2*np.pi*lam):.6f}")
    print(f"    lambda^2 = 6M u_c - 6Q^2 u_c^2 - 1 = {6*M*uc - 6*Q**2*uc**2 - 1:.6f}   (lambda^2 numérico = {lam**2:.6f})")
    for ss in (-0.3, 0.3):
        rc, bcs = b_C(ss)
        ucs = 1/rc
        lam2 = ss**2/bcs**2 + 6*M*ucs - 6*Q**2*ucs**2 - 1
        e1, e2_ = 1e-6, 1e-8
        d = (n_de_b(bcs + e2_, 1/RO, ss) - n_de_b(bcs + e1, 1/RO, ss))/np.log(e1/e2_)
        print(f"    sigma={ss:+.1f} (gamma=0.001): lambda^2 = sigma^2/b_C^2 + 6Mu_c - 6Q^2u_c^2 - 1 = {lam2:.6f};"
              f"  pendiente numérica {d:.6f}  vs 1/(2 pi lambda) = {1/(2*np.pi*np.sqrt(lam2)):.6f}")
    print("    (lambda = sqrt(f''(u_c)/2): cerca del máximo de w, f ~ eps + lambda^2 (u-u_c)^2 con eps ~ b - b_c,")
    print("     y tanto el rebote (ida y vuelta hasta u_D) como la caída (cruce completo) dan phi ~ -ln|b-b_c|/lambda)")


# ----------------------------------------------------------------------------
# [7] Elección de gamma y tabla de fronteras
# ----------------------------------------------------------------------------
def tabla_fronteras():
    print("\n[7] Fronteras de la clasificación (Q = 0.3, observador en r_O = 50 y lejano)")
    res = {}
    for gg in (0.0, G_CAP8, G_FIG):
        rpp = horizontes(M, Q, gg)[2]
        for ro in (RO, np.inf):
            uO = 0.0 if ro == np.inf else 1/ro
            fr, bc = fronteras(uO, 0.0, g=gg)
            BO = 1.0 if ro == np.inf else B(ro, M, Q, gg)
            alfa = ["%.3f°" % np.degrees(np.arcsin(x*np.sqrt(BO)/ro)) for x in fr] if ro != np.inf else ""
            print(f"    gamma={gg:<6} r_++={rpp:8.2f} r_O={ro}: b_c={bc:.5f}  fronteras {['%.4f' % x for x in fr]}  {alfa}")
            res[(gg, ro)] = (fr, bc)
    d1 = res[(G_CAP8, RO)][1] - res[(0.0, RO)][1]
    d2 = res[(G_FIG, RO)][1] - res[(0.0, RO)][1]
    print(f"    Delta b_c: gamma=0.001 -> {d1:.4f} ({100*d1/res[(0.0, RO)][1]:.2f} %),  gamma=0.01 -> {d2:.4f} ({100*d2/res[(0.0, RO)][1]:.2f} %)")
    print("    ancho del anillo de fotones (n > 5/4): " + ", ".join(
        f"gamma={gg}: {res[(gg, RO)][0][2] - res[(gg, RO)][0][1]:.4f}" for gg in (0.0, G_CAP8, G_FIG)))
    print("    Cargadas (gamma = 0.001, r_O = 50):")
    for ss in (-0.3, 0.0, 0.3):
        fr, bc = fronteras(1/RO, ss)
        print(f"    sigma={ss:+.1f}: b_C={bc:.5f}  fronteras {['%.4f' % x for x in fr]}  ancho anillo {fr[2] - fr[1]:.4f}")
    return res


# ----------------------------------------------------------------------------
# Figuras
# ----------------------------------------------------------------------------
def muestras_b(fr, bc, bmax=10.0):
    base = np.arange(0.25, bmax + 1e-9, 0.25)
    lente = np.concatenate([np.linspace(fr[0], fr[1], 9)[1:-1], np.linspace(fr[2], fr[3], 14)[1:-1]])
    anillo = np.linspace(fr[1], fr[2], 7)[1:-1]
    bs = np.unique(np.concatenate([base, lente, anillo]))
    return bs[np.abs(bs - bc) > 1e-4]


def color_n(n):
    return C_DIR if n < 0.75 else (C_LEN if n < 1.25 else C_ANI)


def dibuja_rayos(ax, g, s=0.0, titulo="", L=10.0):
    uO = 1/RO
    rp = horizontes(M, Q, g)[1]
    fr, bc = fronteras(uO, s, g=g)
    bs = muestras_b(fr, bc)
    orden = sorted(bs, key=lambda b: {C_DIR: 0, C_LEN: 1, C_ANI: 2}[color_n(n_de_b(b, uO, s, g=g))])
    for b in orden:
        P, U, pf, _ = rayo(b, uO, s, g=g)
        n = pf/(2*np.pi)
        phi0 = np.pi - np.arcsin(b/RO)                     # entra por la izquierda a altura ~ b
        ang = phi0 - P
        x, y = np.cos(ang)/U, np.sin(ang)/U
        col = color_n(n)
        ax.plot(x, y, color=col, lw=0.55 if col == C_DIR else 0.8, zorder={C_DIR: 1, C_LEN: 2, C_ANI: 3}[col])
    t = np.linspace(0, 2*np.pi, 400)
    rph = r_fotones(M, Q, g) if s == 0 else b_C(s, g=g)[0]
    ax.plot(rph*np.cos(t), rph*np.sin(t), "--", color="#2a9d4b", lw=1.1, zorder=4)
    ax.plot(bc*np.cos(t), bc*np.sin(t), ":", color="0.35", lw=1.0, zorder=4)
    ax.add_patch(plt.Circle((0, 0), rp, color="black", zorder=5))
    ax.set_xlim(-L, L)
    ax.set_ylim(-L, L)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x/M$")
    ax.set_ylabel(r"$y/M$")
    ax.set_title(titulo, fontsize=12.5)
    return fr, bc


def figura_anillos():
    estilo()
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 6.2))
    for ax, g, tit in ((axs[0], 0.0, r"(a) $\gamma=0$"), (axs[1], G_FIG, r"(b) $\gamma=0.01$")):
        fr, bc = dibuja_rayos(ax, g, 0.0, tit)
        ax.text(-9.6, -9.3, fr"$b_c={bc:.3f}\,M$" + "\n" + fr"$r_{{\rm ph}}={r_fotones(M, Q, g):.3f}\,M$",
                fontsize=10.5, va="bottom")
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=C_DIR, lw=1.2), Line2D([], [], color=C_LEN, lw=1.5), Line2D([], [], color=C_ANI, lw=1.5),
         Line2D([], [], color="#2a9d4b", ls="--"), Line2D([], [], color="0.35", ls=":")]
    fig.legend(h, [r"directa, $n<3/4$", r"lente, $3/4<n<5/4$", r"anillo, $n>5/4$", "esfera de fotones",
                   r"círculo $r=b_c$"], loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    guardar(fig, "cap8_anillos")


def curva_n(uO, s=0.0, g=G_CAP8, b0=0.05, b1=9.0, N=700):
    _, bc = b_C(s, g=g)
    lado1 = bc - np.geomspace(bc - b0, 1e-7, N//2)
    lado2 = bc + np.geomspace(1e-7, b1 - bc, N//2)
    bs = np.concatenate([lado1, lado2])
    return bs, np.array([n_de_b(b, uO, s, g=g) for b in bs]), bc


def figura_n_de_b():
    estilo()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.0, 4.8), gridspec_kw={"width_ratios": [1.25, 1]})
    curvas = {}
    for g, col, ls, et in ((0.0, "black", "-", r"$\gamma=0$"), (G_FIG, "#1f4fbf", "-", r"$\gamma=0.01$")):
        bs, ns, bc = curva_n(1/RO, 0.0, g)
        curvas[g] = (bs, ns, bc)
        for a in (a1, a2):
            a.plot(bs, ns, color=col, lw=1.6, ls=ls, label=et + r", $r_O=50M$")
            a.axvline(bc, color=col, lw=0.7, ls=":")
    bs, ns, bc = curva_n(0.0, 0.0, 0.0, b1=9.0)
    a1.plot(bs, ns, color="0.55", lw=1.1, ls="--", label=r"$\gamma=0$, observador lejano")
    for a in (a1, a2):
        a.axhline(0.75, color="0.6", lw=0.7)
        a.axhline(1.25, color="0.6", lw=0.7)
        a.axhspan(0.75, 1.25, color=C_LEN, alpha=0.12, lw=0)
        a.axhspan(1.25, 5, color=C_ANI, alpha=0.08, lw=0)
    a1.set_xlim(0, 9)
    a1.set_ylim(0, 2.2)
    a1.set_xlabel(r"$b/M$")
    a1.set_ylabel(r"$n=\varphi_{\rm tot}/2\pi$")
    a1.text(0.3, 0.55, "directa", fontsize=11)
    a1.text(0.3, 0.95, "lente", fontsize=11)
    a1.text(0.3, 1.45, "anillo", fontsize=11)
    a1.legend(loc="upper right", frameon=False)
    a2.set_xlim(4.85, 5.75)
    a2.set_ylim(0.5, 2.6)
    a2.set_xlabel(r"$b/M$")
    for g, col in ((0.0, "black"), (G_FIG, "#1f4fbf")):
        a2.text(curvas[g][2] + 0.01, 2.45, fr"$b_c={curvas[g][2]:.3f}$", color=col, fontsize=10, rotation=90, va="top")
    a2.set_title("detalle cerca de $b_c$", fontsize=12)
    fig.tight_layout()
    guardar(fig, "cap8_n_de_b")


def figura_cargadas():
    estilo()
    fig = plt.figure(figsize=(13.5, 4.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15])
    for k, (s, tit) in enumerate(((-0.3, r"(a) $\sigma=-0.3$ (atractiva)"), (0.3, r"(b) $\sigma=+0.3$ (repulsiva)"))):
        ax = fig.add_subplot(gs[k])
        fr, bc = dibuja_rayos(ax, G_CAP8, s, tit, L=9.0)
        ax.text(-8.6, -8.5, fr"$b_C={bc:.3f}\,M$", fontsize=10.5)
    ax = fig.add_subplot(gs[2])
    for s, col in ((-0.3, "#1f4fbf"), (0.0, "black"), (0.3, "#c8202b")):
        bs, ns, bc = curva_n(1/RO, s, G_CAP8, b0=4.3, b1=6.4, N=500)
        ax.plot(bs, ns, color=col, lw=1.5, label=fr"$\sigma={s:+.1f}$" if s else r"$\sigma=0$")
        ax.axvline(bc, color=col, lw=0.7, ls=":")
    ax.axhline(0.75, color="0.6", lw=0.7)
    ax.axhline(1.25, color="0.6", lw=0.7)
    ax.axhspan(0.75, 1.25, color=C_LEN, alpha=0.12, lw=0)
    ax.axhspan(1.25, 5, color=C_ANI, alpha=0.08, lw=0)
    ax.set_xlim(4.3, 6.4)
    ax.set_ylim(0.4, 2.4)
    ax.set_xlabel(r"$b/M$")
    ax.set_ylabel(r"$n=\varphi_{\rm tot}/2\pi$")
    ax.legend(loc="upper right", frameon=False)
    ax.set_title(r"(c) $n(b)$, $r_O=50M$", fontsize=12.5)
    fig.tight_layout()
    guardar(fig, "cap8_anillos_cargados")


if __name__ == "__main__":
    verificaciones()
    tabla_fronteras()
    figura_anillos()
    figura_n_de_b()
    figura_cargadas()
