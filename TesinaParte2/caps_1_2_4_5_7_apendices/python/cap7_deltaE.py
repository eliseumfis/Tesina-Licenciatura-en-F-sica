#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 7 — ¿Se puede destruir el horizonte del agujero negro diónico con quintaesencia
arrojando una partícula cargada? (experimento mental de Wald / Hubeny; formato de la
Fig. 2 de Tang y Zhang 2023, Chin. Phys. B 32, 120402).

Todo es EXACTO (sin la expansión perturbativa de horizontes de Tang y Zhang):
  Delta(r) = -gamma r^3 + r^2 - 2 M r + Q^2,   Q^2 = Qe^2 + Qm^2.
  Extremalidad (r- = r+): Delta = Delta' = 0  =>  M_ext = r_d - (3/2) gamma r_d^2,
                                                Q^2   = r_d^2 (1 - 2 gamma r_d).
  Absorción (la partícula cruza r+ hacia el futuro): E >= E_min = q Qe / r+.
  Destrucción (tras absorber, M -> M+E, Qe -> Qe+q, Qm fijo): M + E < M_ext(Q_nuevo)
     => E < E_max = M_ext(Q_nuevo) - M.
  Delta E = E_max - E_min > 0  <=>  existe una partícula que destruye el horizonte.

Verifica:
  [1] Curva extremal y límite gamma -> 0 (M = Q). M_ext ≈ Q - gamma Q^2/2.
  [2] dM_ext/dQe = Qe/r_d = E_min(extremal): a primer orden en q NO se puede (Wald 1974),
      también con Qm y gamma.
  [3] Expansión a segundo orden, con delta = M - M_ext(Q):
        Delta E ≈ (q Qe/r_d^2) sqrt(2 delta r_d/(1-3 gamma r_d))
                  + (q^2/2) [1/r_d - Qe^2/(r_d^3 (1-3 gamma r_d))] - delta
      contra el cálculo exacto.
  [4] La parametrización de Tang y Zhang (Q = M - delta) deja al agujero negro a
      delta + gamma Q^2/2 de la extremalidad: su umbral q_min crece con M por eso.
  [5] Alcanzabilidad: una partícula soltada en reposo (K = 0) en r0 > r+ con E en la
      ventana llega a r+ (V+ < E en todo (r+, r0)).

Salida: TesinaParte2/caps_1_2_4_5_7_apendices/graficos/cap7_deltaE_superficie.{pdf,png}
        TesinaParte2/caps_1_2_4_5_7_apendices/graficos/cap7_deltaE_umbral.{pdf,png}
"""
import os
import numpy as np
import sympy as sp
import mpmath as mp
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(AQUI, "..", "..", ".."))
OUT = os.path.join(os.path.dirname(AQUI), "graficos")
FONTS = os.path.join(RAIZ, "python", "fonts")

mp.mp.dps = 40
GAM = mp.mpf("0.0005")          # c de Tang y Zhang (w_q = -2/3)
DEL = mp.mpf("0.0001")          # delta de Tang y Zhang
FE, FM = mp.mpf("0.6"), mp.mpf("0.8")   # Qe:Qm = 0.48:0.64 (razón de los parámetros por defecto)


# ----------------------------------------------------------------------------
# Funciones exactas
# ----------------------------------------------------------------------------
def r_d(Q2, g=GAM):
    """Raíz doble (rama r- = r+): menor raíz positiva de r^2 (1 - 2 g r) = Q^2."""
    rd = mp.findroot(lambda x: x**2*(1 - 2*g*x) - Q2, mp.sqrt(Q2))
    assert 0 < rd < 1/(3*g)
    return rd


def M_ext(Q2, g=GAM):
    rd = r_d(Q2, g)
    return rd - mp.mpf(3)/2*g*rd**2


def horizontes(M, Q2, g=GAM):
    rr = mp.polyroots([-g, 1, -2*M, Q2], maxsteps=400, extraprec=400)
    return sorted([mp.re(x) for x in rr if abs(mp.im(x)) < mp.mpf(10)**(-25)])


def deltaE(M, Qe, Qm, q, g=GAM):
    Q2 = Qe**2 + Qm**2
    hs = horizontes(M, Q2, g)
    assert len(hs) == 3, "no es agujero negro"
    rp = hs[1]
    Emin = q*Qe/rp
    Emax = M_ext((Qe + q)**2 + Qm**2, g) - M
    return Emax - Emin, Emin, Emax, rp


def bh_tang(M, g=GAM, d=DEL):
    """Parametrización de Tang y Zhang: Q = M - delta, Qm = 0."""
    return M - d, mp.mpf(0)


def bh_extremal(M, fe, fm, g=GAM, d=DEL):
    """Casi extremo de verdad: M - M_ext(Q) = delta, con Qe = fe Q, Qm = fm Q."""
    Q = mp.findroot(lambda Q: M - M_ext(Q**2, g) - d, M)
    return fe*Q, fm*Q


def dE_segundo_orden(M, Qe, Qm, q, g=GAM):
    Q2 = Qe**2 + Qm**2
    rd = r_d(Q2, g)
    d = M - M_ext(Q2, g)
    k = 1 - 3*g*rd
    return (q*Qe/rd**2)*mp.sqrt(2*d*rd/k) + q**2/2*(1/rd - Qe**2/(rd**3*k)) - d


def dE_formula_tang(M, q, c=GAM, d=DEL):
    """Ec. (15) de Tang y Zhang (con sus horizontes perturbativos)."""
    s = mp.sqrt(M**2 - (M - d)**2)
    Rne = M + s + c/2*(M + s)**3/s
    return q - d - q*(M - d)/Rne


# ----------------------------------------------------------------------------
# Verificaciones
# ----------------------------------------------------------------------------
def verificaciones():
    r, M, Q2, g, Qe = sp.symbols("r M Q2 gamma Q_e", positive=True)
    D = -g*r**3 + r**2 - 2*M*r + Q2
    s = sp.solve([D, sp.diff(D, r)], [M, Q2], dict=True)[0]
    print("[1] extremal: M_ext =", s[M], ",  Q^2 =", sp.factor(s[Q2]))
    print("    gamma -> 0:", s[M].subs(g, 0), ",", s[Q2].subs(g, 0), " => M_ext = Q")
    Qs = sp.Symbol("Q", positive=True)
    rd_ser = sp.series(sp.solve(sp.Eq(r**2*(1 - 2*g*r), Qs**2), r)[0], g, 0, 2).removeO() \
        if False else None
    for Qv in (0.5, 1.0, 2.0):
        print(f"    Q={Qv}: M_ext = {mp.nstr(M_ext(mp.mpf(Qv)**2), 12)},"
              f"  Q - gamma Q^2/2 = {mp.nstr(Qv - GAM*Qv**2/2, 12)}")
    dM = sp.simplify(sp.diff(s[M], r)/sp.diff(s[Q2], r)*2*Qe)
    print("[2] dM_ext/dQe =", dM, " = q Qe/r_+ / q en el caso extremo  =>  Delta E = O(q^2)")

    print("[3] segundo orden contra exacto (gamma = 5e-4, delta = 1e-4):")
    for (Mv, q) in ((1, 0.01), (1, 0.003), (0.3, 0.01), (2, 0.01)):
        Mv = mp.mpf(Mv); q = mp.mpf(q)
        for nombre, (Qe_, Qm_) in (("RN-Q ", bh_extremal(Mv, 1, 0)), ("dión ", bh_extremal(Mv, FE, FM))):
            ex = deltaE(Mv, Qe_, Qm_, q)[0]
            ap = dE_segundo_orden(Mv, Qe_, Qm_, q)
            print(f"    {nombre} M={mp.nstr(Mv, 3)}, q={mp.nstr(q, 3)}: exacto = {mp.nstr(ex, 10)},"
                  f" 2.º orden = {mp.nstr(ap, 10)},  dif = {mp.nstr(ex - ap, 3)}")

    print("[4] distancia real a la extremalidad en la parametrización Q = M - delta:")
    for Mv in (0.5, 1.0, 2.0):
        Mv = mp.mpf(Mv)
        Q = Mv - DEL
        print(f"    M={mp.nstr(Mv, 3)}: M - M_ext = {mp.nstr(Mv - M_ext(Q**2), 8)}"
              f"  (delta + gamma Q^2/2 = {mp.nstr(DEL + GAM*Q**2/2, 8)})")
        q = mp.mpf("0.01")
        ex = deltaE(Mv, Q, 0, q)[0]
        print(f"        Delta E(q=0.01): exacto = {mp.nstr(ex, 8)},  ec. (15) de Tang y Zhang = "
              f"{mp.nstr(dE_formula_tang(Mv, q), 8)}")


def q_umbral(fun_bh, M, g=GAM):
    """Menor q > 0 con Delta E = 0 (si existe en (0, 0.1))."""
    Qe, Qm = fun_bh(M)
    f = lambda q: deltaE(M, Qe, Qm, q, g)[0]
    qs = [mp.mpf(x) for x in np.linspace(1e-5, 0.1, 400)]
    v = [f(x) for x in qs]
    for i in range(len(qs) - 1):
        if v[i] < 0 <= v[i + 1]:
            return mp.findroot(f, (qs[i], qs[i + 1]), solver="anderson")
    return None


def alcanzabilidad():
    """[5] Partícula soltada en reposo en r0 > r+ con E en la ventana: ¿llega a r+?"""
    M = mp.mpf(1)
    Qe, Qm = bh_extremal(M, FE, FM)
    q = mp.mpf("0.01")
    dE, Emin, Emax, rp = deltaE(M, Qe, Qm, q)
    E = (Emin + Emax)/2
    Q2 = Qe**2 + Qm**2
    B = lambda r: 1 - 2*M/r + Q2/r**2 - GAM*r
    m = mp.mpf("0.006")                       # masa en reposo de la partícula (q/m = 5/3)
    V = lambda r: q*Qe/r + m*mp.sqrt(B(r))
    # r0 = primer corte de V+ = E por encima de r+ (punto de reposo inicial)
    rs = [rp*(1 + mp.mpf(10)**(-8)) + (mp.mpf("0.2"))*mp.mpf(i)/20000 for i in range(20000)]
    k = next(i for i, r in enumerate(rs) if V(r) >= E)
    r0 = mp.findroot(lambda r: V(r) - E, (rs[k - 1], rs[k]), solver="anderson")
    dV0 = mp.diff(V, r0)
    ok = all(V(r) < E for r in rs[:k - 1]) and dV0 > 0
    print(f"\n[5] dión casi extremo M=1 (Qe={mp.nstr(Qe, 8)}, Qm={mp.nstr(Qm, 8)}), q=0.01:")
    print(f"    r+ = {mp.nstr(rp, 10)},  E_min = {mp.nstr(Emin, 10)},  E_max = {mp.nstr(Emax, 10)},"
          f"  E = {mp.nstr(E, 10)}")
    print(f"    m = {mp.nstr(m, 6)} (q/m = {mp.nstr(q/m, 4)}): reposo inicial en r0 = {mp.nstr(r0, 10)}"
          f" (r0 - r+ = {mp.nstr(r0 - rp, 4)}), dV+/dr(r0) = {mp.nstr(dV0, 4)} > 0;"
          f"  V+ < E en todo (r+, r0) y cae: {ok}")
    # integración independiente de la caída radial (tau propio): d2r/dtau2 = -(1/2) d(rdot^2)... vía V
    import numpy as _np
    from scipy.integrate import solve_ivp as _ivp
    Ef, qf, Qef, mf = float(E), float(q), float(Qe), float(m)
    Bf = lambda r: 1 - 2*float(M)/r + float(Q2)/r**2 - float(GAM)*r
    rdot2 = lambda r: ((Ef - qf*Qef/r)**2 - mf**2*Bf(r))/mf**2
    h = 1e-9
    acc = lambda t, y: [y[1], 0.5*(rdot2(y[0] + h) - rdot2(y[0] - h))/(2*h)]
    ev = lambda t, y: y[0] - float(rp)*(1 + 1e-6); ev.terminal = True
    so = _ivp(acc, (0, 50), [float(r0), 0.0], rtol=1e-11, atol=1e-14, events=ev, max_step=0.01)
    print(f"    integración de la caída: llega a r+ en tau = {so.t[-1]:.4f} (evento alcanzado: {len(so.t_events[0]) > 0})")
    # tras absorber
    Mn, Q2n = M + E, (Qe + q)**2 + Qm**2
    print(f"    tras absorber: horizontes reales = {[mp.nstr(x, 8) for x in horizontes(Mn, Q2n)]}"
          f"  (solo queda r++: horizonte de eventos destruido)")
    return dict(M=M, Qe=Qe, Qm=Qm, q=q, E=E, Emin=Emin, Emax=Emax, rp=rp, r0=r0, m=m, V=V, B=B)


# ----------------------------------------------------------------------------
# Figuras
# ----------------------------------------------------------------------------
def estilo():
    for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
        p = os.path.join(FONTS, f)
        if os.path.exists(p):
            font_manager.fontManager.addfont(p)
    mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 11, "axes.labelsize": 12,
                         "xtick.direction": "in", "ytick.direction": "in"})


def superficie(ax, fun_bh, titulo):
    Ms = np.linspace(0.05, 2.0, 40)
    qs = np.linspace(0.0, 0.01, 40)
    Z = np.zeros((len(qs), len(Ms)))
    for j, Mv in enumerate(Ms):
        Mv = mp.mpf(Mv)
        Qe, Qm = fun_bh(Mv)
        for i, qv in enumerate(qs):
            Z[i, j] = float(deltaE(Mv, Qe, Qm, mp.mpf(qv))[0])
    MM, QQ = np.meshgrid(Ms, qs)
    ax.plot_surface(MM, QQ, Z, cmap="Oranges", vmin=Z.min() - 0.5*(Z.max() - Z.min()), vmax=Z.max(),
                    linewidth=0, antialiased=True, alpha=0.95)
    ax.plot_surface(MM, QQ, 0*Z, color="#7fa7d9", alpha=0.45, linewidth=0)
    ax.set_xlabel("$M$", labelpad=2); ax.set_ylabel("$q$", labelpad=6); ax.set_zlabel(r"$\Delta E$", labelpad=10)
    ax.tick_params(labelsize=8)
    ax.zaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, p: f"{v*1e4:.0f}"))
    ax.text2D(0.02, 0.93, r"$\times 10^{-4}$", transform=ax.transAxes, fontsize=9)
    ax.view_init(elev=24, azim=-128)
    ax.xaxis.pane.fill = ax.yaxis.pane.fill = ax.zaxis.pane.fill = False
    ax.grid(False)
    ax.set_title(titulo, fontsize=11.5)
    return Z


def figura_superficie():
    estilo()
    fig = plt.figure(figsize=(11.5, 5.0))
    a = fig.add_subplot(1, 2, 1, projection="3d")
    superficie(a, bh_tang, r"(a) RN-Q, $Q=M-\delta$ (como Tang y Zhang)")
    b = fig.add_subplot(1, 2, 2, projection="3d")
    superficie(b, lambda M: bh_extremal(M, FE, FM),
               r"(b) diónico, $M-M_{\rm ext}(Q)=\delta$, $Q_e\!:\!Q_m=3\!:\!4$")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"cap7_deltaE_superficie.{ext}"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def figura_umbral(al):
    estilo()
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    Ms = np.linspace(0.05, 2.0, 40)
    casos = [("RN-Q, $Q=M-\\delta$ (exacto)", bh_tang, "#c8202b", "-"),
             ("RN-Q, $M-M_{\\rm ext}=\\delta$", lambda M: bh_extremal(M, 1, 0), "k", "-"),
             ("diónico, $M-M_{\\rm ext}=\\delta$", lambda M: bh_extremal(M, FE, FM), "#1f4fbf", "-")]
    for lab, fb, col, ls in casos:
        qm = [q_umbral(fb, mp.mpf(Mv)) for Mv in Ms]
        a.plot(Ms, [float(x) if x is not None else np.nan for x in qm], ls, color=col, lw=1.8, label=lab)
    # ec. (16) de Tang y Zhang
    qt = []
    for Mv in Ms:
        Mv = mp.mpf(Mv)
        s = mp.sqrt(Mv**2 - (Mv - DEL)**2)
        Rne = Mv + s + GAM/2*(Mv + s)**3/s
        qt.append(float(DEL/(1 - (Mv - DEL)/Rne)))
    a.plot(Ms, qt, ":", color="#c8202b", lw=1.4, label="ec. (16) de Tang y Zhang")
    a.set_xlabel("$M$"); a.set_ylabel(r"$q_{\min}$  (con $\Delta E>0$ para $q>q_{\min}$)")
    a.set_yscale("log")
    a.legend(frameon=False, fontsize=9.5, loc="upper left")
    # (b) alcanzabilidad
    rp, r0, E = al["rp"], al["r0"], al["E"]
    x = np.linspace(1e-9, 2.2, 900)                     # (r - r+)/(r0 - r+)
    rs = [rp + (r0 - rp)*mp.mpf(v) for v in x]
    V = np.array([float(al["V"](r)) for r in rs])
    sc = 1e3
    rs = x
    b.plot(rs, (V - float(al["Emin"]))*sc**2, color="#1f4fbf", lw=1.8, label=r"$V_+(r)$, $K=0$")
    b.axhline((float(E) - float(al["Emin"]))*sc**2, color="#c8202b", lw=1.2, label=r"$E=(E_{\min}+E_{\max})/2$")
    b.axhline((float(al["Emax"]) - float(al["Emin"]))*sc**2, color="0.4", ls="--", lw=1.0, label=r"$E_{\max}$")
    b.axhline(0, color="0.4", ls=":", lw=1.0, label=r"$E_{\min}=qQ_e/r_+$")
    b.plot([1.0], [(float(E) - float(al["Emin"]))*sc**2], "o", color="#c8202b", ms=5)
    b.annotate("", xy=(0.15, (float(E) - float(al["Emin"]))*sc**2*0.9),
               xytext=(0.9, (float(E) - float(al["Emin"]))*sc**2*0.9),
               arrowprops=dict(arrowstyle="->", color="#c8202b", lw=1.0))
    b.text(1.03, (float(E) - float(al["Emin"]))*sc**2*0.75, r"$r_0$", fontsize=11)
    b.set_xlim(0, 2.2)
    b.set_xlabel(r"$(r-r_+)/(r_0-r_+)$"); b.set_ylabel(r"$(V_+-E_{\min})\times 10^{6}$")
    b.legend(frameon=False, fontsize=9.5, loc="center right")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"cap7_deltaE_umbral.{ext}"), dpi=220, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    verificaciones()
    al = alcanzabilidad()
    figura_superficie()
    figura_umbral(al)
    print("\nFiguras: TesinaParte2/caps_1_2_4_5_7_apendices/graficos/cap7_deltaE_{superficie,umbral}.{pdf,png}")
