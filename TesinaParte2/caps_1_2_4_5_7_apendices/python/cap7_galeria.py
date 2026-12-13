#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 7 — galería tridimensional de órbitas (formato de González et al., Figs. 5–8):
vista 3D y proyección al plano (x, z), en las coordenadas originales (r, theta, phi).

Ecuaciones exactas en tiempo de Mino (d lambda = d tau / r^2), ec. 7.2 y cap. 5:
    (dr/dl)^2   = P5(r) = r^4 (E - qQe/r)^2 - m^2 r^4 B - K^2 r^2 B
    (dth/dl)^2  = Theta(th) = K^2 - (J + q Qm cos th)^2 / sin^2 th
    dphi/dl     = (J + q Qm cos th) / sin^2 th
Se integran en segundo orden (r'' = P5'/2, th'' = Theta'/2) para pasar por los puntos
de retorno sin cambiar de signo a mano; los vínculos r'^2 = P5 y th'^2 = Theta se
controlan en toda la trayectoria.

Chequeos independientes:
  [1] P5 coincide con los coeficientes de la ec. 7.6–7.7 de la tesis.
  [2] Valores de la tesis (M=1, Q=0.8, gamma=0.05, m=1, q=0.5, K=4, J=3):
      r_U ≈ 3.0012, E_U ≈ 0.9207, rebote E=0.8 entre r ≈ 0.397 y 2.185,
      dispersión E=0.8 con mínimo r ≈ 5.678.
  [3] Cono de Poincaré: el versor radial cumple n·j = cos(theta_c) = -qQm/Jcal con
      un eje fijo j (ajuste por mínimos cuadrados), Jcal = sqrt(K^2 + q^2 Qm^2).
  [4] Vínculos conservados a lo largo de toda la integración.

Salida (TesinaParte2/caps_1_2_4_5_7_apendices/graficos/):
  cap7_galeria_ligadas.{pdf,png}   órbita planetaria (parámetros del cap. 8) y órbita
                                   ligada de segunda especie (rebote a través de r+ y r-)
  cap7_galeria_criticas.{pdf,png}  órbitas críticas de primera (COFK) y segunda (COSK) especie
"""
import os
import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import solve_ivp
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(AQUI, "..", "..", ".."))
OUT = os.path.join(os.path.dirname(AQUI), "graficos")
FONTS = os.path.join(RAIZ, "python", "fonts")


# ----------------------------------------------------------------------------
# Modelo
# ----------------------------------------------------------------------------
class Dion:
    def __init__(self, M, Qe, Qm, g, m, q, K, J):
        self.M, self.Qe, self.Qm, self.g, self.m, self.q, self.K, self.J = M, Qe, Qm, g, m, q, K, J
        self.Q2 = Qe**2 + Qm**2
        self.Jc = np.sqrt(K**2 + q**2*Qm**2)
        if J is None:                      # marco con z || Jcal: J = Jcal, Theta tiene raíz doble en theta_c
            J = self.Jc
            self.J = J
        r, th, E = sp.symbols("r th E", real=True)
        B = 1 - 2*M/r + self.Q2/r**2 - g*r
        P5 = sp.expand(r**4*(E - q*Qe/r)**2 - m**2*r**4*B - K**2*r**2*B)
        Th = K**2 - (J + q*Qm*sp.cos(th))**2/sp.sin(th)**2
        self.P5s, self.Bs, self.r, self.E = P5, B, r, E
        self.P5 = sp.lambdify((r, E), P5, "numpy")
        self.dP5 = sp.lambdify((r, E), sp.diff(P5, r), "numpy")
        self.Th = sp.lambdify(th, Th, "numpy")
        self.dTh = sp.lambdify(th, sp.diff(Th, th), "numpy")
        self.B = sp.lambdify(r, B, "numpy")
        self.V = lambda x: q*Qe/x + np.sqrt(self.B(x)*(m**2 + K**2/x**2))

    def horizontes(self):
        c = [-self.g, 1, -2*self.M, self.Q2]                 # Delta = r^2 B
        return np.sort(np.real([x for x in np.roots(c) if abs(np.imag(x)) < 1e-12 and np.real(x) > 0]))

    def raices(self, E):
        coef = sp.Poly(self.P5s.subs(self.E, E), self.r).all_coeffs()
        rr = np.roots([float(c) for c in coef])
        return np.sort(np.real([x for x in rr if abs(np.imag(x)) < 1e-9]))

    def cos_limites(self):
        """Raíces de Theta en c = cos(theta): Jc^2 c^2 + 2 J q Qm c + J^2 - K^2 = 0."""
        a, b, c = self.Jc**2, 2*self.J*self.q*self.Qm, self.J**2 - self.K**2
        d = np.sqrt(max(b**2 - 4*a*c, 0.0))
        return (-b - d)/(2*a), (-b + d)/(2*a)

    def integra(self, E, r0, dr0_signo, lam, th0=None, n=40000):
        cmin, cmax = self.cos_limites()
        th0 = np.arccos(cmax) if th0 is None else th0
        dth0 = np.sqrt(max(self.Th(th0), 0.0))
        dr0 = dr0_signo*np.sqrt(max(self.P5(r0, E), 0.0))

        def f(l, y):
            r, rp, th, thp, ph = y
            s = np.sin(th)
            return [rp, 0.5*self.dP5(r, E), thp, 0.5*self.dTh(th), (self.J + self.q*self.Qm*np.cos(th))/s**2]

        ev = lambda l, y: y[0] - 0.05          # no seguir hasta la singularidad
        ev.terminal = True
        sol = solve_ivp(f, (0, lam), [r0, dr0, th0, dth0, 0.0], method="DOP853",
                        rtol=1e-12, atol=1e-13, t_eval=np.linspace(0, lam, n), events=ev)
        return sol


def dos_marcos(par, E, r0, signo, lam, n, etiqueta, corte=None):
    """Integra con J dado (marco original, chequeos) y con J = Jcal (marco alineado, figura)."""
    Do = Dion(*par)
    Da = Dion(*par[:-1], None)
    so = Do.integra(E, r0, signo, lam, n=n)
    sa = Da.integra(E, r0, signo, lam, n=n)
    if corte is not None:
        k = corte(sa)
        so.y, so.t, sa.y, sa.t = so.y[:, :k], so.t[:k], sa.y[:, :k], sa.t[:k]
    chequeo_vinculos(so, Do, E, etiqueta + " (marco original)")
    chequeo_cono(so, Do, etiqueta + " (marco original)")
    chequeo_vinculos(sa, Da, E, etiqueta + " (marco z||J)")
    print(f"   [5] {etiqueta}: max|r_original - r_alineado| = {np.abs(so.y[0] - sa.y[0]).max():.1e},"
          f"  max|theta_alineado - theta_c| = {np.abs(sa.y[2] - np.arccos(-Da.q*Da.Qm/Da.Jc)).max():.1e}")
    return sa, Da


def xyz(sol):
    r, th, ph = sol.y[0], sol.y[2], sol.y[4]
    return r*np.sin(th)*np.cos(ph), r*np.sin(th)*np.sin(ph), r*np.cos(th)


def chequeo_cono(sol, D, etiqueta):
    x, y, z = xyz(sol)
    n = np.vstack([x, y, z]).T/sol.y[0][:, None]
    # n.j = c  para j unitario:  minimizar |n a - 1| con a = j/c
    a, *_ = np.linalg.lstsq(n, np.ones(len(n)), rcond=None)
    c = 1/np.linalg.norm(a)
    j = a*c
    res = np.abs(n @ j - c).max()
    # orientación: j apunta a lo largo de +Jcal si j_z tiene el signo de J
    if np.sign(j[2]) != np.sign(D.J):
        j, c = -j, -c
    print(f"   [3] {etiqueta}: cos(angulo n,j) = {c:+.10f}  (-qQm/Jcal = {-D.q*D.Qm/D.Jc:+.10f}),"
          f"  max|n.j - c| = {res:.1e},  j_z = {j[2]:.6f} (J/Jcal = {D.J/D.Jc:.6f})")
    return j


def chequeo_vinculos(sol, D, E, etiqueta):
    r, rp, th, thp = sol.y[0], sol.y[1], sol.y[2], sol.y[3]
    er = np.abs(rp**2 - D.P5(r, E)).max()/max(1.0, np.abs(D.P5(r, E)).max())
    et = np.abs(thp**2 - D.Th(th)).max()/D.K**2
    print(f"   [4] {etiqueta}: max|r'^2 - P5|/escala = {er:.1e}, max|th'^2 - Theta|/K^2 = {et:.1e}")


# ----------------------------------------------------------------------------
# Verificaciones con los parámetros de la tesis
# ----------------------------------------------------------------------------
def verificaciones():
    print("[1] P5 contra ec. 7.6–7.7")
    r, E, m, M, g, K, q, Qe, Q = sp.symbols("r E m M gamma K q Q_e Q", real=True)
    B = 1 - 2*M/r + Q**2/r**2 - g*r
    P5 = r**4*(E - q*Qe/r)**2 - m**2*r**4*B - K**2*r**2*B
    tesis = (m**2*g*r**5 + (E**2 - m**2)*r**4 + (2*m**2*M + K**2*g - 2*E*q*Qe)*r**3
             - (m**2*Q**2 + K**2 - q**2*Qe**2)*r**2 + 2*M*K**2*r - K**2*Q**2)
    print("    diferencia =", sp.expand(P5 - tesis))

    D = Dion(1.0, 0.48, 0.64, 0.05, 1.0, 0.5, 4.0, 3.0)
    rm, rp, rpp = D.horizontes()
    print(f"[2] horizontes: r- = {rm:.6f}, r+ = {rp:.6f}, r++ = {rpp:.6f}  (tesis 0.397391, 1.810343, 17.792266)")
    o = minimize_scalar(lambda x: -D.V(x), bounds=(rp + 0.1, rpp - 0.1), method="bounded",
                        options={"xatol": 1e-12})
    rU, EU = o.x, D.V(o.x)
    print(f"    r_U = {rU:.6f}, E_U = {EU:.6f}  (tesis 3.0012, 0.9207)")
    rr = D.raices(0.8)
    print(f"    raíces reales de P5 con E = 0.8: {np.round(rr, 4)}  (tesis: rebote 0.397–2.185, mínimo dispersión 5.678)")
    return D, rU, EU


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


def esfera(ax, R, color="0.55", lw=0.35, n=14):
    u = np.linspace(0, 2*np.pi, 2*n)
    v = np.linspace(0, np.pi, n)
    ax.plot_wireframe(R*np.outer(np.cos(u), np.sin(v)), R*np.outer(np.sin(u), np.sin(v)),
                      R*np.outer(np.ones_like(u), np.cos(v)), color=color, lw=lw, rstride=1, cstride=1)


def circulo(ax, R, **kw):
    t = np.linspace(0, 2*np.pi, 400)
    ax.plot(R*np.cos(t), R*np.sin(t), **kw)


def fila(fig, gs_row, sol, D, horiz, extra_circ, titulo, lim, color, elev=22, azim=-60):
    x, y, z = xyz(sol)
    a3 = fig.add_subplot(gs_row[0], projection="3d")
    for R in horiz:
        esfera(a3, R)
    a3.plot(x, y, z, color=color, lw=0.7)
    a3.set_xlim(-lim, lim); a3.set_ylim(-lim, lim); a3.set_zlim(-lim, lim)
    a3.set_box_aspect((1, 1, 1))
    a3.set_xlabel("$x/M$", labelpad=-6); a3.set_ylabel("$y/M$", labelpad=-6); a3.set_zlabel("$z/M$", labelpad=-6)
    a3.tick_params(labelsize=8, pad=-2)
    a3.view_init(elev=elev, azim=azim)
    a3.xaxis.pane.fill = a3.yaxis.pane.fill = a3.zaxis.pane.fill = False
    a3.grid(False)
    a3.set_title(titulo, fontsize=11.5)
    a2 = fig.add_subplot(gs_row[1])
    for R in horiz:
        circulo(a2, R, color="0.35", lw=0.9)
    for R, ls in extra_circ:
        circulo(a2, R, color="0.55", lw=0.8, ls=ls)
    thc = np.arccos(-D.q*D.Qm/D.Jc)
    for sg in (1, -1):
        a2.plot([0, sg*lim*1.5*np.sin(thc)], [0, lim*1.5*np.cos(thc)], ":", color="k", lw=0.8)
    a2.plot(x, z, color=color, lw=0.7)
    a2.set_aspect("equal")
    a2.set_xlim(-lim, lim); a2.set_ylim(-lim, lim)
    a2.set_xlabel("$x/M$"); a2.set_ylabel("$z/M$")


def caso_ligadas(D7):
    """(a) Planetaria con los parámetros del cap. 8;  (b) ligada de segunda especie (rebote, cap. 7)."""
    # (a) cap. 8: M=1, Qe=0.18, Qm=0.24, gamma=0.001, m=1, q=-5, K=6, J=4 (marco original)
    par8 = (1.0, 0.18, 0.24, 0.001, 1.0, -5.0, 6.0, 4.0)
    D8 = Dion(*par8)
    rm8, rp8, rpp8 = D8.horizontes()
    rs = np.linspace(rp8 + 0.05, 200, 200000)
    V = D8.V(rs)
    sel = (rs > 5) & (rs < 60)
    rmin = rs[sel][np.argmin(V[sel])]; Vmin = V[sel].min()
    Vmax_in = V[(rs > rp8 + 0.05) & (rs < rmin)].max()
    Vmax_out = V[(rs > rmin) & (rs < rpp8)].max()
    Ea = Vmin + 0.35*(min(Vmax_in, Vmax_out) - Vmin)
    ra = D8.raices(Ea)
    ra = ra[(ra > rp8) & (ra < rpp8)]
    lo = ra[ra < rmin].max(); hi = ra[ra > rmin].min()
    print(f"\n[a] planetaria (cap. 8, q=-5, K=6, J=4): r_min(V) = {rmin:.4f}, E = {Ea:.6f},"
          f" raíces físicas {np.round(ra, 4)};  periastro = {lo:.4f}, apoastro = {hi:.4f}")
    sola, Da = dos_marcos(par8, Ea, lo + 1e-9, +1, 25.0, 60000, "planetaria")

    # (b) segunda especie: tesis, E = 0.8, rebote entre r ≈ 0.397 y 2.185
    par7 = (1.0, 0.48, 0.64, 0.05, 1.0, 0.5, 4.0, 3.0)
    Eb = 0.8
    rb = D7.raices(Eb)
    rm, rp, rpp = D7.horizontes()
    rin, rout = rb[(rb > 0.2) & (rb < rm + 0.05)].max(), rb[(rb > rp) & (rb < 3.0)].min()
    print(f"\n[b] segunda especie (tesis, E=0.8): r entre {rin:.4f} y {rout:.4f}")
    solb, Db = dos_marcos(par7, Eb, rout - 1e-12, -1, 6.0, 60000, "segunda especie")
    print(f"    r en la integración: [{solb.y[0].min():.4f}, {solb.y[0].max():.4f}]")

    estilo()
    fig = plt.figure(figsize=(10, 9.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1], hspace=0.28, wspace=0.12)
    fila(fig, [gs[0, 0], gs[0, 1]], sola, Da, [rp8], [(lo, ":"), (hi, ":")],
         rf"(a) planetaria: $q=-5$, $K=6$, $E={Ea:.4f}$", 1.15*hi, "#1f4fbf", elev=28)
    fila(fig, [gs[1, 0], gs[1, 1]], solb, Db, [rm, rp], [(rin, ":"), (rout, ":")],
         r"(b) segunda especie: $q=0.5$, $K=4$, $E=0.8$", 2.6, "#c8202b", elev=28)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"cap7_galeria_ligadas.{ext}"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def caso_criticas(D7, rU, EU):
    """COFK y COSK con E = E_U (1 - 1e-9), parámetros de la tesis."""
    par7 = (1.0, 0.48, 0.64, 0.05, 1.0, 0.5, 4.0, 3.0)
    E = EU*(1 - 1e-9)
    rr = D7.raices(E)
    rm, rp, rpp = D7.horizontes()
    r_in_branch = rr[(rr > rp) & (rr < rU)].max()
    r_out_branch = rr[(rr > rU) & (rr < rpp)].min()
    print(f"\n[c] críticas: E = E_U(1-1e-9) = {E:.10f}; retornos junto a r_U: {r_in_branch:.6f}, {r_out_branch:.6f}")

    def corte_c(s):                       # hasta que vuelve a r = 15
        k = np.where((s.y[0] > 15.0) & (np.arange(len(s.t)) > 10))[0]
        return k[0] if len(k) else len(s.t)

    def corte_d(s):                       # un poco después de cruzar r+
        k = np.where(s.y[0] < rp*0.999)[0]
        return min(k[0] + 400, len(s.t)) if len(k) else len(s.t)

    solc, Dc = dos_marcos(par7, E, 15.0, -1, 40.0, 80000, "COFK", corte_c)
    print(f"    COFK: r_min = {solc.y[0].min():.6f} (r_U = {rU:.6f}), vueltas = {abs(solc.y[4][-1])/(2*np.pi):.2f}")
    sold, Dd = dos_marcos(par7, E, r_in_branch - 1e-13, -1, 40.0, 80000, "COSK", corte_d)
    print(f"    COSK: vueltas antes de cruzar r+ = {abs(sold.y[4][-1])/(2*np.pi):.2f}")

    estilo()
    fig = plt.figure(figsize=(10, 9.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1], hspace=0.28, wspace=0.12)
    fila(fig, [gs[0, 0], gs[0, 1]], solc, Dc, [rp], [(rU, "--")],
         r"(c) crítica de primera especie (COFK)", 16.0, "#1f4fbf", elev=35)
    fila(fig, [gs[1, 0], gs[1, 1]], sold, Dd, [rm, rp], [(rU, "--")],
         r"(d) crítica de segunda especie (COSK)", 3.6, "#c8202b", elev=35)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"cap7_galeria_criticas.{ext}"), dpi=220, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    D7, rU, EU = verificaciones()
    caso_ligadas(D7)
    caso_criticas(D7, rU, EU)
    print("\nFiguras: TesinaParte2/caps_1_2_4_5_7_apendices/graficos/cap7_galeria_{ligadas,criticas}.{pdf,png}")
