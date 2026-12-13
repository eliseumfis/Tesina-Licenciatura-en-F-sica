#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 8 — órbita circular crítica (radio de captura) y retardo de Shapiro
para una partícula ultrarrelativista cargada (E >> m, sigma = qQ/E fijo, Q_m = 0).

Parámetros del capítulo 8: M = 1, Q = 0.3, gamma = 0.001, E = 1.

Verifica (y luego grafica):
  1. b^2 (du/dphi)^2 = (1 - sigma u)^2 - b^2 u^2 B(u)          (factorización de 8.9)
  2. condición crítica: -2 sigma Q^2 u^4 + (4Q^2 + 2 sigma M) u^3 - 6 M u^2
                        + (2 - sigma gamma) u - gamma = 0       (no depende de b)
     y sus límites (Kiselev, RN, Schwarzschild), b_C de la Fig. 8.4 y
     db_C/dsigma = -1/sqrt(B(r_c)).
  3. dt/dr = r^3 (r - sigma) / (Delta(r) sqrt(P4(r)))  y el retardo exacto con
     Lauricella (ec. 6.49 con m = 0) contra cuadratura directa.
  4. la fórmula de campo débil (primer orden) y su convergencia cuadrática.

Salida: TesinaParte2/cap08_observables/graficos/cap8_orbita_critica.{pdf,png} y gráficos/cap8_shapiro.{pdf,png}
"""
import os
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import quad
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(AQUI, "..", "..", ".."))      # raíz del repositorio
OUT = os.path.join(os.path.dirname(AQUI), "graficos")               # TesinaParte2/cap08_observables/graficos
FONTS = os.path.join(RAIZ, "python", "fonts")

M, Q, GAM = 1.0, 0.3, 0.001          # parámetros del capítulo 8 (Q = Q_e, Q_m = 0)
QS = [-0.2, 0.0, 0.2]                # cargas de la Fig. 8.4 / 8.5 (E = 1, sigma = q Q)
COL = {-0.2: "#1f4fbf", 0.0: "black", 0.2: "#c8202b"}


# ----------------------------------------------------------------------------
# 1–2. Verificación simbólica
# ----------------------------------------------------------------------------
def verificacion_simbolica():
    u, r, r0, R, Ms, Qs, g, s, b = sp.symbols("u r r0 R M Q gamma sigma b", positive=True)
    F = 1/b**2 + (g - 2*s/b**2)*u - (1 - s**2/b**2)*u**2 + 2*Ms*u**3 - Qs**2*u**4   # ec. 8.9
    Bu = 1 - 2*Ms*u + Qs**2*u**2 - g/u
    print("[1] b^2 F - [(1-su)^2 - b^2 u^2 B] =",
          sp.simplify(sp.expand(b**2*F - ((1 - s*u)**2 - b**2*u**2*Bu))))
    w = sp.expand(u**2*Bu)
    cond = sp.expand(2*s*w + (1 - s*u)*sp.diff(w, u))
    print("[2] condición crítica:", sp.collect(cond, u))
    num = sp.together(sp.diff((1 - s*u)**2/w, u)).as_numer_denom()[0]
    print("    d/du[(1-su)^2/w] ∝ -(1-su)*cond:", sp.simplify(num/(-(1 - s*u)*cond)) == 1)
    print("    sigma=0:", sp.factor(cond.subs(s, 0)))
    print("    sigma=gamma=0:", sp.solve(cond.subs({s: 0, g: 0}), u))
    print("    sigma=gamma=Q=0:", sp.solve(cond.subs({s: 0, g: 0, Qs: 0}), u))
    # forma en r
    condr = sp.expand(cond.subs(u, 1/r)*r**4)
    print("    en r:", sp.collect(condr, r))

    # 3. dt/dr con m = 0
    Ec, qQ, J = sp.symbols("E qQ J", positive=True)
    Delta = -g*r**3 + r**2 - 2*Ms*r + Qs**2
    P4t = (Ec*r**2 - qQ*r)**2 - Delta*J**2            # P5 de 6.40 con m = 0
    tdot = (Ec - qQ/r)/(Delta/r**2)
    rdot2 = (Ec - qQ/r)**2 - (Delta/r**2)*J**2/r**2
    print("[3] r^4 rdot^2 - P4 =", sp.simplify(r**4*rdot2 - P4t))
    print("    (dt/dr)^2 - [r^3(Er-qQ)/(Delta sqrt P4)]^2 =",
          sp.simplify(tdot**2/rdot2 - (r**3*(Ec*r - qQ))**2/(Delta**2*P4t)))

    # 4. primer orden
    eps = sp.symbols("epsilon")
    Bx = lambda x: 1 - 2*Ms/x + Qs**2/x**2 - g*x
    f = lambda x: (1 - s/x)**2/Bx(x)
    dtdr = (1 - s/r)/(Bx(r)**sp.Rational(3, 2)*sp.sqrt(f(r) - r0**2*f(r0)/r**2))
    sub = {Ms: eps*Ms, Qs: sp.sqrt(eps)*Qs, g: eps*g, s: eps*s}
    ser = sp.series(dtdr.subs(sub), eps, 0, 2).removeO()
    prop = r/sp.sqrt(r**2 - r0**2)*((3*Ms - s)/r - sp.Rational(3, 2)*Qs**2/r**2
                                     + sp.Rational(3, 2)*g*r - (Ms - s)/(r + r0)
                                     - g/2*(r**2 + r*r0 + r0**2)/(r + r0))
    print("[4] orden 0 ok:", sp.simplify(ser.coeff(eps, 0) - r/sp.sqrt(r**2 - r0**2)) == 0,
          "| orden 1 ok:", sp.simplify(ser.coeff(eps, 1) - prop) == 0)


# ----------------------------------------------------------------------------
# Funciones numéricas
# ----------------------------------------------------------------------------
def B(r, M=M, Q=Q, g=GAM):
    return 1 - 2*M/r + Q**2/r**2 - g*r


def orbita_critica(s, M=M, Q=Q, g=GAM):
    """Raíz física de la cuártica crítica en r y el b_C correspondiente."""
    co = [-g, 2 - s*g, -6*M, 4*Q**2 + 2*s*M, -2*s*Q**2]       # en r
    while abs(co[0]) == 0:
        co = co[1:]
    cand = []
    for z in np.roots(co):
        if abs(z.imag) < 1e-10 and z.real > 0:
            rr = z.real
            if B(rr, M, Q, g) > 0 and rr > s:
                cand.append((rr, (rr - s)/np.sqrt(B(rr, M, Q, g))))
    # la órbita crítica de captura es el mínimo de b(r) fuera de r_+ (la de menor r)
    return min(cand)


def horizontes(M=M, Q=Q, g=GAM):
    return np.sort(np.roots([-g, 1, -2*M, Q**2]).real)


def retardo_cuadratura(s, r0, R, M=M, Q=Q, g=GAM):
    """Delta t_S = t(R) - t(r0) - sqrt(R^2 - r0^2), cuadratura con r = r0 + t^2."""
    f = lambda x: (1 - s/x)**2/B(x, M, Q, g)
    f0 = f(r0)

    def integ(t):
        x = r0 + t*t
        arg = f(x) - r0**2*f0/x**2
        return 2*t*((1 - s/x)/(B(x, M, Q, g)**1.5*np.sqrt(arg))) - 2*x/np.sqrt(2*r0 + t*t)
    T = np.sqrt(R - r0)
    val, _ = quad(integ, 0, T, limit=400, epsabs=1e-12, epsrel=1e-12)
    return val


def retardo_primer_orden(s, r0, R, M=M, Q=Q, g=GAM):
    S = np.sqrt((R - r0)/(R + r0))
    return (2*M*np.arccosh(R/r0) + (M - s)*S - 1.5*Q**2/r0*np.arccos(r0/R)
            + g/2*(R*np.sqrt(R**2 - r0**2) + r0**2*S))


def FD(a, bs, c, xs):
    pref = mp.gamma(c)/(mp.gamma(a)*mp.gamma(c - a))
    f = lambda t: t**(a - 1)*(1 - t)**(c - a - 1)*mp.fprod([(1 - x*t)**(-bb) for bb, x in zip(bs, xs)])
    return pref*mp.quad(f, [0, mp.mpf(1)/100, mp.mpf(1)/2, 1])


def retardo_lauricella(s, r0, R, M=M, Q=Q, g=GAM, E=1):
    """Ec. 6.49 con m = 0: P5 -> P4 (coef. principal E^2), F_D^(4) -> F_D^(3), F_D^(5) -> F_D^(4)."""
    mp.mp.dps = 30
    M, Q, g, s, r0, R, E = map(mp.mpf, (M, Q, g, s, r0, R, E))
    qQ = s*E
    Bm = lambda x: 1 - 2*M/x + Q**2/x**2 - g*x
    J = (E*r0 - qQ)*r0/(r0*mp.sqrt(Bm(r0)))             # P4(r0) = 0  (J = E b)
    P4 = [E**2, g*J**2 - 2*E*qQ, qQ**2 - J**2, 2*M*J**2, -Q**2*J**2]
    raices = sorted([mp.re(z) for z in mp.polyroots(P4, maxsteps=200, extraprec=80)], reverse=True)
    e1, otras = raices[0], raices[1:]
    rm, rp, rpp = sorted([mp.re(z) for z in mp.polyroots([-g, 1, -2*M, Q**2], extraprec=60)])
    S1 = rm + rp + rpp
    Dp = lambda x: (x - rp)*(rpp - x) + (x - rm)*(rpp - x) - (x - rm)*(x - rp)
    C = mp.sqrt((R - e1)/(E**2*mp.fprod([e1 - ej for ej in otras])))
    xs = [(R - e1)/(ej - e1) for ej in otras]
    h = mp.mpf(1)/2
    T = 2*C*(-(1/g)*(E*(e1 + S1) - qQ)*FD(h, [h]*3, 3*h, xs)
             - E/(3*g)*(R - e1)*FD(3*h, [h]*3, 5*h, xs))
    for ri in (rm, rp, rpp):
        Res = ri**3*(E*ri - qQ)/(g*Dp(ri))
        T += Res*2*C/(e1 - ri)*FD(h, [1] + [h]*3, 3*h, [(R - e1)/(ri - e1)] + xs)
    return float(T - mp.sqrt(R**2 - r0**2)), float(e1 - r0)


def verificacion_numerica():
    print("\n[5] Órbita crítica, M=1, Q=0.3, gamma=0.001, E=1 (Fig. 8.4: 5.244, 5.140, 5.035)")
    for q in [-0.2, -0.1, 0.0, 0.1, 0.2]:
        s = q*Q
        rc, bc = orbita_critica(s)
        print(f"    q={q:+.1f} sigma={s:+.3f}  r_c={rc:.6f}  b_C={bc:.6f}")
    rc0, bc0 = orbita_critica(0.0)
    pend = (orbita_critica(1e-6)[1] - orbita_critica(-1e-6)[1])/2e-6
    print(f"    db_C/dsigma = {pend:.6f}  vs  -1/sqrt(B(r_c)) = {-1/np.sqrt(B(rc0)):.6f}")
    print("    Schwarzschild:", orbita_critica(0, 1, 0, 0), " (3, 3 sqrt 3 =", 3*np.sqrt(3), ")")
    print("    RN Q=0.3:", orbita_critica(0, 1, 0.3, 0)[0], " vs", (3 + np.sqrt(9 - 8*0.09))/2)

    print("\n[6] Retardo: Lauricella (6.49, m=0) vs cuadratura")
    for s, r0, R in [(0, 6, 100), (0.06, 6, 100), (-0.06, 10, 100), (0.03, 20, 300), (0, 40, 600)]:
        dL, err_e1 = retardo_lauricella(s, r0, R)
        dq = retardo_cuadratura(s, r0, R)
        print(f"    sigma={s:+.2f} r0={r0:3d} R={R:3d}: Lauricella={dL:.10f}  cuadratura={dq:.10f}"
              f"  dif={dL - dq:.1e}  (e1 - r0 = {err_e1:.0e})")

    print("\n[7] Primer orden: convergencia (r0=10, R=200, parámetros*lam, Q*sqrt(lam))")
    base = dict(M=0.05, Q=0.08, g=2e-5, s=0.03)
    prev = None
    for lam in [1, 0.5, 0.25, 0.125]:
        Mx, Qx, gx, sx = base["M"]*lam, base["Q"]*np.sqrt(lam), base["g"]*lam, base["s"]*lam
        d = retardo_cuadratura(sx, 10, 200, Mx, Qx, gx) - retardo_primer_orden(sx, 10, 200, Mx, Qx, gx)
        print(f"    lam={lam:<6} exacto - 1er orden = {d:.3e}" + (f"  (cociente {prev/d:.2f})" if prev else ""))
        prev = d

    print("\n[8] Tabla del capítulo (R = 100): exacto (1er orden)")
    for r0 in [6, 10, 20, 40, 80]:
        fila = []
        for q in QS:
            s = q*Q
            fila.append(f"q={q:+.1f}: {retardo_cuadratura(s, r0, 100):8.4f} ({retardo_primer_orden(s, r0, 100):8.4f})")
        print(f"    r0={r0:3d}: " + " | ".join(fila) + f" | gamma=0: {retardo_cuadratura(0, r0, 100, g=0):.4f}")
    print("    sqrt(4M/gamma) =", np.sqrt(4*M/GAM), " r_++ =", horizontes()[2])


# ----------------------------------------------------------------------------
# Figuras
# ----------------------------------------------------------------------------
def estilo():
    for fn in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
        p = os.path.join(FONTS, fn)
        if os.path.exists(p):
            font_manager.fontManager.addfont(p)
    mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12, "axes.labelsize": 13,
                         "legend.fontsize": 10.5, "legend.frameon": False,
                         "xtick.direction": "in", "ytick.direction": "in"})


def guarda(fig, nombre):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{nombre}.{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)


def figura_critica():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
    r = np.linspace(2.2, 9, 600)
    for q in QS:
        s = q*Q
        a1.plot(r, (r - s)/np.sqrt(B(r)), color=COL[q], lw=1.6, label=fr"$q={q:+.1f}$" if q else r"$q=0$")
        rc, bc = orbita_critica(s)
        a1.plot(rc, bc, "o", color=COL[q], ms=5)
    a1.axvline(horizontes()[1], color="gray", ls=":", lw=1)
    a1.text(horizontes()[1] + 0.05, 9.3, r"$r_+$", color="gray")
    a1.set_xlim(1.8, 9); a1.set_ylim(4.6, 10)
    a1.set_xlabel(r"$r/M$"); a1.set_ylabel(r"$\mathfrak{b}(r)=(r-\sigma)/\sqrt{B(r)}$")
    a1.legend(loc="upper left", bbox_to_anchor=(0.08, 1.0))

    ss = np.linspace(-0.3, 0.3, 121)
    bcs = np.array([orbita_critica(s)[1] for s in ss])
    rc0, bc0 = orbita_critica(0.0)
    a2.plot(ss, bcs, color="black", lw=1.6, label=r"$b_C(\sigma)$ exacto (ecuación crítica)")
    a2.plot(ss, bc0 - ss/np.sqrt(B(rc0)), color="gray", ls="--", lw=1.2,
            label=r"$b_C(0)-\sigma/\sqrt{B(r_c)}$")
    for q in QS:
        s = q*Q
        a2.plot(s, orbita_critica(s)[1], "o", color=COL[q], ms=5)
    a2.set_xlabel(r"$\sigma=qQ/E$"); a2.set_ylabel(r"$b_C/M$")
    a2.legend(loc="upper right")
    fig.tight_layout()
    guarda(fig, "cap8_orbita_critica")


def figura_shapiro():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
    r0s = np.linspace(5.5, 90, 70)
    for q in QS:
        s = q*Q
        a1.plot(r0s, [retardo_cuadratura(s, x, 100) for x in r0s], color=COL[q], lw=1.6,
                label=fr"$q={q:+.1f}$" if q else r"$q=0$")
    a1.plot(r0s, [retardo_primer_orden(0, x, 100) for x in r0s], color="black", ls="--", lw=1.1,
            label=r"$q=0$, primer orden")
    a1.plot(r0s, [retardo_cuadratura(0, x, 100, g=0) for x in r0s], color="gray", ls=":", lw=1.4,
            label=r"$q=0$, $\gamma=0$")
    a1.set_xlabel(r"$r_0/M$"); a1.set_ylabel(r"$\Delta t_S/M$  ($R=100M$)")
    a1.legend(loc="upper right")

    r0s = np.linspace(5.5, 90, 70)
    d0 = np.array([retardo_cuadratura(0, x, 100) for x in r0s])
    for q in (-0.2, 0.2):
        s = q*Q
        dq = np.array([retardo_cuadratura(s, x, 100) for x in r0s])
        a2.plot(r0s, dq - d0, color=COL[q], lw=1.6, label=fr"$q={q:+.1f}$, exacto")
        a2.plot(r0s, -s*np.sqrt((100 - r0s)/(100 + r0s)), color=COL[q], ls="--", lw=1.1,
                label=r"$-\sigma\sqrt{(R-r_0)/(R+r_0)}$")
    a2.axhline(0, color="gray", lw=0.6)
    a2.set_xlabel(r"$r_0/M$"); a2.set_ylabel(r"$\Delta t_S(q)-\Delta t_S(0)$  $[M]$")
    a2.legend(loc="upper right")
    fig.tight_layout()
    guarda(fig, "cap8_shapiro")


if __name__ == "__main__":
    verificacion_simbolica()
    verificacion_numerica()
    estilo()
    figura_critica()
    figura_shapiro()
    print("\nFiguras guardadas en", OUT)
