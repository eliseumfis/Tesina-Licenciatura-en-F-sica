#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 8, sección nueva: órbitas circulares estables FUERA del plano ecuatorial
(Q_m != 0) para una partícula cargada en el agujero negro diónico con quintaesencia.

Idea: en el marco con z || J (vector de Poincaré), una órbita circular es r = r0,
theta = theta_c, con cos(theta_c) = -q Q_m / J, sin(theta_c) = K / J,
J = sqrt(K^2 + q^2 Q_m^2). El radio sale del potencial radial con K
(V+ = q Q_e / r + sqrt(B (m^2 + K^2/r^2)), ec. 3.22/7.37), y la desviación respecto
del plano perpendicular a J es  tan(delta) = q Q_m / K.

Verifica:
  [1] V+'(r) = 0  <=>  (2B - rB') y^2 + (2 q Q_e sqrt(B)/r) y - 2 m^2 B = 0,
      con y = sqrt(m^2 + K^2/r^2)   (exacta, sin elevar al cuadrado), y su raíz
      positiva única.  E = q Q_e/r + sqrt(B) y,  K^2 = r^2 (y^2 - m^2).
  [2] Límite Q_e = gamma = 0: ec. 17 de Li, Del Grosso y Kaplan (2026).
  [3] Familia de órbitas para q = -5, -2, 0, +2 (M = 1, Q_e = 0.18, Q_m = 0.24,
      gamma = 0.001, m = 1): ventana estable, ISCO y OSCO como ceros de dK/dr,
      desviación máxima en la ISCO.
  [4] Integración independiente de las ecuaciones de Hamilton con la fuerza de
      Lorentz del dión (A = -Q_e/r dt - Q_m cos(theta) dphi): la órbita circular
      se mantiene; perturbada, oscila (estable) o se escapa (inestable).
  [5] Aproximación de cargas pequeñas en la ISCO: tan(delta) ~ q Q_m /(2 sqrt(3) M m).

Salida: TesinaParte2/cap08_observables/graficos/cap8_fuera_ecuador.{pdf,png}
"""
import os
import numpy as np
import sympy as sp
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(AQUI, "..", "..", ".."))      # raíz del repositorio
OUT = os.path.join(os.path.dirname(AQUI), "graficos")               # TesinaParte2/cap08_observables/graficos
FONTS = os.path.join(RAIZ, "python", "fonts")

M, QE, QM, GAM, MM = 1.0, 0.18, 0.24, 0.001, 1.0     # Q = sqrt(QE^2+QM^2) = 0.3 (cap. 8)
QS = [-5.0, -2.0, 0.0, 2.0]
COL = {-5.0: "#1f4fbf", -2.0: "#6a9be0", 0.0: "black", 2.0: "#c8202b"}


# ----------------------------------------------------------------------------
# Funciones de la geometría
# ----------------------------------------------------------------------------
def B(r, M=M, Qe=QE, Qm=QM, g=GAM):
    return 1 - 2*M/r + (Qe**2 + Qm**2)/r**2 - g*r


def Bp(r, M=M, Qe=QE, Qm=QM, g=GAM):
    return 2*M/r**2 - 2*(Qe**2 + Qm**2)/r**3 - g


def Nfun(r, **k):
    """N = 2B - rB'; se anula en la esfera de fotones (órbita circular de m = 0, q = 0)."""
    return 2*B(r, **k) - r*Bp(r, **k)


def yfun(r, q, m=MM, **k):
    """Raíz positiva de N y^2 + (2 q Qe sqrt(B)/r) y - 2 m^2 B = 0."""
    Qe = k.get("Qe", QE)
    Bv, Nv = B(r, **k), Nfun(r, **k)
    return np.sqrt(Bv)*(np.sqrt(q**2*Qe**2/r**2 + 2*m**2*Nv) - q*Qe/r)/Nv


def familia(r, q, m=MM, **k):
    """(E, K^2, tan delta) de la órbita circular de radio r."""
    Qe, Qm = k.get("Qe", QE), k.get("Qm", QM)
    y = yfun(r, q, m, **k)
    K2 = r**2*(y**2 - m**2)
    E = q*Qe/r + np.sqrt(B(r, **k))*y
    with np.errstate(divide="ignore", invalid="ignore"):
        td = q*Qm/np.sqrt(K2)
    return E, K2, td


def Vplus(r, K, q, m=MM, **k):
    Qe = k.get("Qe", QE)
    return q*Qe/r + np.sqrt(B(r, **k)*(m**2 + K**2/r**2))


def d2V(r, K, q, h=1e-4, **k):
    return (Vplus(r + h, K, q, **k) - 2*Vplus(r, K, q, **k) + Vplus(r - h, K, q, **k))/h**2


def r_fotones(**k):
    return brentq(lambda r: Nfun(r, **k), 2.0, 4.0)


def r_estatico(q, m=MM, **k):
    """Radio exterior donde K^2 -> 0 (equilibrio sobre el eje)."""
    f = lambda r: familia(r, q, m, **k)[1]
    rs = np.linspace(8, 300, 6000)
    v = f(rs)
    i = np.where(np.diff(np.sign(v)) < 0)[0]
    return brentq(f, rs[i[0]], rs[i[0] + 1]) if len(i) else None


def isco_osco(q, m=MM, **k):
    """Ceros de dK^2/dr en el rango [r_fotones, r_estatico]: ISCO (mínimo de K) y OSCO (máximo)."""
    rf = r_fotones(**k)
    rst = r_estatico(q, m, **k)
    dK2 = lambda r: (familia(r + 1e-6, q, m, **k)[1] - familia(r - 1e-6, q, m, **k)[1])/2e-6
    rs = np.linspace(rf + 1e-3, rst - 1e-3, 8000)
    v = np.array([dK2(r) for r in rs])
    ceros = [brentq(dK2, rs[i], rs[i + 1]) for i in range(len(rs) - 1) if v[i]*v[i + 1] < 0]
    return rf, rst, ceros


# ----------------------------------------------------------------------------
# [1]-[2] Verificación simbólica
# ----------------------------------------------------------------------------
def verificacion_simbolica():
    r, Ms, Qe, Qm, g, m, q, y = sp.symbols("r M Q_e Q_m gamma m q y", positive=True)
    Bs = 1 - 2*Ms/r + (Qe**2 + Qm**2)/r**2 - g*r
    Ns = 2*Bs - r*sp.diff(Bs, r)
    # V+' con K^2 = r^2 (y^2 - m^2): d/dr sqrt(B (m^2 + K^2/r^2)) a K fijo
    K2 = sp.Symbol("K2", positive=True)
    Vp = sp.diff(q*Qe/r + sp.sqrt(Bs*(m**2 + K2/r**2)), r)
    Vp_y = sp.simplify(Vp.subs(K2, r**2*(y**2 - m**2)))
    cuad = Ns*y**2 + 2*q*Qe*sp.sqrt(Bs)/r*y - 2*m**2*Bs
    # V+' = -cuad/(2 r sqrt(B) y)  (factor no nulo)
    print("[1] V+' + cuad/(2 r sqrt(B) y) =", sp.simplify(Vp_y + cuad/(2*r*sp.sqrt(Bs)*y)))
    print("    producto de raíces = -2 m^2 B/N < 0 fuera de la esfera de fotones: una sola raíz y > 0")
    # [2] límite Qe = gamma = 0:  K^2 = m^2 r^2 (Mr - P^2)/(r^2 - 3Mr + 2P^2)   (Li et al. ec. 17)
    P = sp.Symbol("P", positive=True)
    y0 = sp.sqrt(2*m**2*Bs/Ns)            # raíz con qQe = 0
    K2_0 = sp.simplify((r**2*(y0**2 - m**2)).subs({Qe: 0, g: 0, Qm: P}))
    Li = m**2*r**2*(Ms*r - P**2)/(r**2 - 3*Ms*r + 2*P**2)
    print("[2] K^2(Qe=gamma=0) - Li et al. =", sp.simplify(K2_0 - Li))
    print("    => tan(theta_Li) = K/(qP) = cot(delta): la ec. 17 de Li et al. es tan(delta) = qQm/K")
    # con gamma y qQe = 0 (forma general sin carga eléctrica)
    print("    K^2(qQe=0) =", sp.factor(sp.simplify(r**2*(y0**2 - m**2))))


# ----------------------------------------------------------------------------
# [3] Familia numérica
# ----------------------------------------------------------------------------
def tabla_familias():
    print("\n[3] Familias de órbitas circulares (M=1, Qe=0.18, Qm=0.24, gamma=0.001, m=1)")
    res = {}
    for q in QS:
        rf, rst, ceros = isco_osco(q)
        # estabilidad directa con V+''
        rs = np.linspace(rf + 0.05, rst - 0.05, 3000)
        E, K2, td = familia(rs, q)
        est = np.array([d2V(r, np.sqrt(k2), q) > 0 for r, k2 in zip(rs, K2)])
        if est.any():
            ri, ro = rs[est].min(), rs[est].max()
        else:
            ri = ro = None
        res[q] = dict(rf=rf, rst=rst, ceros=ceros, ri=ri, ro=ro)
        print(f"  q={q:+.0f}: r_fot={rf:.4f}  r_eje(K=0)={rst:.3f}  ceros dK/dr={['%.4f' % c for c in ceros]}"
              f"  estable(V''>0) en [{ri if ri is None else round(ri, 3)}, {ro if ro is None else round(ro, 3)}]")
        if len(ceros) == 2:
            for nombre, rc in zip(("ISCO", "OSCO"), ceros):
                Ec, K2c, tdc = familia(rc, q)
                print(f"      {nombre}: r={rc:.4f}  E={Ec:.6f}  K={np.sqrt(K2c):.5f}"
                      f"  delta={np.degrees(np.arctan(tdc)):+.3f} deg")
    return res


# ----------------------------------------------------------------------------
# [4] Integración independiente (Hamilton con Lorentz del dión)
# ----------------------------------------------------------------------------
def hamilton(q, E, J, m=MM, **k):
    Qe, Qm = k.get("Qe", QE), k.get("Qm", QM)
    r, th, pr, pth = sp.symbols("r th pr pth")
    Bs = 1 - 2*M/r + (Qe**2 + Qm**2)/r**2 - GAM*r
    H = sp.Rational(1, 2)*(-(-E + q*Qe/r)**2/Bs + Bs*pr**2 + pth**2/r**2
                          + (J + q*Qm*sp.cos(th))**2/(r**2*sp.sin(th)**2))
    f = sp.lambdify((r, th, pr, pth), [Bs*pr, pth/r**2, -sp.diff(H, r), -sp.diff(H, th)], "numpy")
    Hf = sp.lambdify((r, th, pr, pth), H, "numpy")
    return f, Hf


def integra(q, r0, dE=0.0, lam=60.0, m=MM):
    E, K2, td = familia(r0, q)
    K = np.sqrt(K2)
    J = np.sqrt(K2 + q**2*QM**2)                     # marco z || J  =>  J_z = J
    thc = np.arccos(-q*QM/J)
    f, Hf = hamilton(q, E + dE, J)
    # p_r inicial que respeta la capa de masa H = -m^2/2 con la energía perturbada
    h0 = Hf(r0, thc, 0.0, 0.0)
    pr0 = np.sqrt(max(0.0, 2*(-m**2/2 - h0)/B(r0)))
    sol = solve_ivp(lambda s, z: f(*z), (0, lam), [r0, thc, pr0, 0.0], method="DOP853",
                    rtol=1e-11, atol=1e-12, dense_output=True)
    return sol, thc, Hf


def verificacion_dinamica(res):
    print("\n[4] Integración de Hamilton (A = -Qe/r dt - Qm cos(th) dphi), tiempo propio tau")
    for q in (-5.0, 2.0):
        ri, ro = res[q]["ceros"]
        rc = 0.5*(ri + ro)
        sol, thc, Hf = integra(q, rc, 0.0, lam=2000.0)
        r, th = sol.y[0], sol.y[1]
        print(f"  q={q:+.0f}, r0={rc:.3f} (estable), sin perturbar: max|dr|={np.abs(r - rc).max():.2e}"
              f"  max|dtheta|={np.abs(th - thc).max():.2e}  |H+1/2|={abs(Hf(*sol.y[:, -1]) + 0.5):.1e}")
        sol, thc, Hf = integra(q, rc, 1e-5, lam=2000.0)
        print(f"     perturbada dE=1e-5: r en [{sol.y[0].min():.3f}, {sol.y[0].max():.3f}],"
              f" theta-theta_c en [{(sol.y[1]-thc).min():+.2e}, {(sol.y[1]-thc).max():+.2e}]")
        ru = ri - 0.6                                                        # rama inestable
        sol, thc, Hf = integra(q, ru, 1e-6, lam=3000.0)
        print(f"  q={q:+.0f}, r0={ru:.3f} (inestable), dE=1e-6: r final={sol.y[0, -1]:.3f}"
              f" (sale de la órbita: {abs(sol.y[0, -1] - ru) > 0.5})")


# ----------------------------------------------------------------------------
# [5] Aproximación en la ISCO para cargas pequeñas
# ----------------------------------------------------------------------------
def aproximacion_isco():
    print("\n[5] Cargas pequeñas (Qe = gamma = 0, Qm/M -> 0): tan(delta_ISCO) -> q Qm/(2 sqrt3 M m)")
    for qqm in (1e-3, 1e-2, 1e-1):
        Qm = 1e-3
        q = qqm/Qm
        k = dict(Qe=0.0, Qm=Qm, g=0.0)
        rr = np.linspace(5.5, 7.0, 20001)
        K2 = np.array([familia(x, q, **k)[1] for x in rr])
        i = np.argmin(K2)
        td = q*Qm/np.sqrt(K2[i])
        print(f"  qQm={qqm:g}: r_ISCO={rr[i]:.4f}, tan(delta)={td:.6e}, aprox={qqm/(2*np.sqrt(3)):.6e}")


# ----------------------------------------------------------------------------
# Figura
# ----------------------------------------------------------------------------
def estilo():
    for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
        p = os.path.join(FONTS, f)
        if os.path.exists(p):
            font_manager.fontManager.addfont(p)
    mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12, "axes.labelsize": 13,
                         "legend.fontsize": 10.5, "xtick.direction": "in", "ytick.direction": "in"})


def figura(res):
    estilo()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.8), gridspec_kw={"width_ratios": [1.15, 1]})
    rp = brentq(lambda r: B(r), 1.0, 3.0)
    # (a) corte (rho, z) en el marco z || J
    a1.add_patch(plt.Circle((0, 0), rp, color="0.15", zorder=3))
    for rr_, ls in ((res[0.0]["ceros"][0], "--"), (res[0.0]["ceros"][1], ":")):
        t = np.linspace(-np.pi/2, np.pi/2, 300)
        a1.plot(rr_*np.cos(t), rr_*np.sin(t), ls, color="0.55", lw=0.9)
    for q in QS:
        d = res[q]
        if len(d["ceros"]) < 2:
            continue
        ri, ro = d["ceros"]
        rs = np.linspace(ri, ro, 400)
        _, K2, td = familia(rs, q)
        delta = np.arctan(td)
        z = -rs*np.sin(delta)          # cos(theta_c) = -sin(delta)
        rho = rs*np.cos(delta)
        a1.plot(rho, z, color=COL[q], lw=2.2, label=fr"$q={q:+.0f}$" if q else r"$q=0$")
        # rayos del cono hasta la ISCO
        a1.plot([0, rho[0]], [0, z[0]], color=COL[q], lw=0.6, alpha=0.6)
        a1.plot(rho[0], z[0], "o", color=COL[q], ms=4)
    a1.axhline(0, color="0.7", lw=0.6, zorder=0)
    a1.set_xlim(0, 36)
    a1.set_ylim(-9, 13)
    a1.set_aspect("equal")
    a1.set_xlabel(r"$\rho/M=r\sin\theta_c/M$")
    a1.set_ylabel(r"$z/M=r\cos\theta_c/M$")
    a1.legend(loc="upper right", frameon=False, ncol=2)
    a1.text(6.1, -8.4, "ISCO ($q=0$)", color="0.45", fontsize=9.5)
    a1.text(25.0, -8.4, "OSCO ($q=0$)", color="0.45", fontsize=9.5)
    # (b) delta(r): estable continuo, inestable discontinuo
    for q in QS:
        d = res[q]
        rs = np.linspace(d["rf"] + 0.02, min(d["rst"] - 0.02, 60), 2500)
        _, K2, td = familia(rs, q)
        dd = np.degrees(np.arctan(td))
        if len(d["ceros"]) == 2:
            ri, ro = d["ceros"]
            s = (rs >= ri) & (rs <= ro)
            a2.plot(rs[s], dd[s], color=COL[q], lw=2.2)
            a2.plot(rs[rs < ri], dd[rs < ri], "--", color=COL[q], lw=1.0)
            a2.plot(rs[rs > ro], dd[rs > ro], "--", color=COL[q], lw=1.0)
            a2.plot([ri], [np.degrees(np.arctan(familia(ri, q)[2]))], "o", color=COL[q], ms=4)
        else:
            a2.plot(rs, dd, "--", color=COL[q], lw=1.0)
    a2.axhline(0, color="0.7", lw=0.6, zorder=0)
    a2.set_xlim(2.5, 60)
    a2.set_ylim(-60, 60)
    a2.set_xlabel(r"$r_0/M$")
    a2.set_ylabel(r"$\delta=\theta_c-\pi/2$  (grados)")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"cap8_fuera_ecuador.{ext}"), dpi=220, bbox_inches="tight")
    print("\nFigura: TesinaParte2/cap08_observables/graficos/cap8_fuera_ecuador.{pdf,png}")


if __name__ == "__main__":
    verificacion_simbolica()
    res = tabla_familias()
    verificacion_dinamica(res)
    aproximacion_isco()
    figura(res)
