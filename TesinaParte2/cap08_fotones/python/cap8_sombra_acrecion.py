#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 8: sombra del agujero negro diónico con quintaesencia iluminado por acreción
esférica en caída libre (modelo de Bambi 2013, usado por Kumaran y Övgün 2022, Figs. 13-14).

Modelo:
  * Emisividad monocromática en el sistema del gas, j(nu_e) ∝ delta(nu_e - nu_*)/r^2.
  * Intensidad integrada en frecuencia que recibe el observador:
        F(b) ∝ int_rayo g^4 (1/r^2) dl_prop,   dl_prop = -k_mu u_e^mu dlambda
    (g^3 de la invariancia de I_nu/nu^3 y un g más al integrar delta(nu_o/g - nu_*) en nu_o).
  * Observador ESTÁTICO en r_O < r_++:  u_O = (1/sqrt(B_O), 0, 0, 0).
  * Gas en caída libre radial que parte EN REPOSO desde el radio estático r_s, donde
    B'(r_s) = 0 (máximo de B en r_+ < r < r_++; ahí la atracción del agujero y la
    repulsión de la quintaesencia se equilibran).  Energía por unidad de masa
        eps = sqrt(B(r_s)),  u_e^t = eps/B,  u_e^r = -sqrt(eps^2 - B).
    Con gamma -> 0, r_s -> infinito y eps -> 1: se recupera la caída libre desde el reposo en
    el infinito de Bambi.  Para r > r_s el gas no puede caer (la quintaesencia lo empuja hacia
    afuera), así que la emisión se restringe a r_+ < r < r_em = min(r_s, r_O).
  * Fotón con E = 1:  k_t = -1, k_phi = b, k^r = s sqrt(1 - B b^2/r^2) (s = +1 saliente).
        g = (k.u_O)/(k.u_e) = B / { sqrt(B_O) [eps + s sqrt(1 - B b^2/r^2) sqrt(eps^2 - B)] }
        dl_prop = |k.u_e| dlambda = dr / (g sqrt(B_O) |k^r|)
        => F(b) = (1/sqrt(B_O)) int g^3 dr / (r^2 sqrt(1 - B b^2/r^2))
    Rayo con b > b_c: tramo entrante (s = -1) de r_em a r_D y saliente (s = +1) de r_D a r_em.
    Rayo con b < b_c: solo el tramo saliente, de r_+ a r_em.

Verifica:
  [1] SymPy: g y |k.u_e| contra la contracción explícita con la métrica; normalización
      u.u = -1, k.k = 0; r_s de B' = 0; eps -> 1 con gamma -> 0.
  [2] F(b) por cuadratura en r contra integración de la geodésica en el parámetro afín
      (solve_ivp en lambda, acumulando g^4 j |k.u_e|).
  [3] gamma = Q = 0: el máximo de F(b) está en b = 3 sqrt(3) M (con r_O = 50 y r_O = 10^4).
  [4] El máximo de F(b) coincide con b_c en los cuatro casos (divergencia logarítmica).
Salida: graficos/cap8_sombra_acrecion.{pdf,png}
"""
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.integrate import quad, solve_ivp
import matplotlib.pyplot as plt
from matplotlib import colors

from fotones_comun import B, Bp, horizontes, r_fotones, b_critico, r_estatico, estilo, guardar

M = 1.0
RO = 50.0
CASOS = [(0.0, 0.0), (0.8, 0.0), (0.0, 0.01), (0.8, 0.01)]           # (Q, gamma)
COL = {(0.0, 0.0): "black", (0.8, 0.0): "black", (0.0, 0.01): "#1f4fbf", (0.8, 0.01): "#1f4fbf"}
LS = {0.0: "-", 0.8: (0, (5, 2))}


class Acrecion:
    def __init__(self, Q, g, rO=RO):
        self.Q, self.g, self.rO = Q, g, rO
        self.rp = horizontes(M, Q, g)[1]
        self.rs = r_estatico(M, Q, g)
        self.eps = np.sqrt(B(self.rs, M, Q, g)) if g else 1.0
        self.rem = min(self.rs, rO)
        self.BO = B(rO, M, Q, g)
        self.bc = b_critico(M, Q, g)
        self.rph = r_fotones(M, Q, g)

    def Bf(self, r):
        return B(r, M, self.Q, self.g)

    def kr2(self, r, b):
        return 1 - self.Bf(r)*b**2/r**2

    def gfac(self, r, b, s):
        Bv = self.Bf(r)
        return Bv/(np.sqrt(self.BO)*(self.eps + s*np.sqrt(max(self.kr2(r, b), 0.0))*np.sqrt(max(self.eps**2 - Bv, 0.0))))

    def h(self, r, b, s):
        """g^3 / (sqrt(B_O) r^2 |k^r|): integrando en r."""
        return self.gfac(r, b, s)**3/(np.sqrt(self.BO)*r**2*np.sqrt(self.kr2(r, b)))

    def P4(self, b):
        """Coeficientes de P4(r) = r^4 (k^r)^2 = r^4 + gamma b^2 r^3 - b^2 r^2 + 2M b^2 r - Q^2 b^2."""
        return [1.0, self.g*b**2, -b**2, 2*M*b**2, -self.Q**2*b**2]

    def r_retorno(self, b):
        """Raíces de P4 a 40 cifras: devuelve (r_D, r_F, coeficientes de P3 = P4/(r - r_D)) si el rayo
        rebota (r_D > r_+ real), o None si cae."""
        mp.mp.dps = 40
        cm = [mp.mpf(x) for x in self.P4(b)]
        rts = mp.polyroots(cm, maxsteps=400, extraprec=200)
        reales = sorted(mp.re(x) for x in rts if abs(mp.im(x)) < mp.mpf(10)**-30)
        if not reales or reales[-1] <= self.rp:
            return None
        rD = reales[-1]
        rF = reales[-2] if len(reales) > 1 else self.rp
        p3 = [cm[0]]
        for a in cm[1:-1]:
            p3.append(a + p3[-1]*rD)
        return float(rD), float(rD - rF), [float(x) for x in p3]

    def F(self, b):
        res = self.r_retorno(b) if b > self.bc else None
        if res is None and b < 0.9*self.bc:                  # cae, lejos de b_c: cuadratura directa
            return quad(lambda r: self.h(r, b, +1), self.rp, self.rem, limit=600, epsabs=1e-14, epsrel=1e-11)[0]
        if res is None:                                      # cae: tramo saliente r_+ -> r_em
            # cerca de b_c, (k^r)^2 tiene un mínimo casi nulo en r ~ r_ph: r = r_ph + w sinh(v)
            k0 = self.kr2(self.rph, b)
            hh = 1e-3
            c2 = (self.kr2(self.rph + hh, b) - 2*k0 + self.kr2(self.rph - hh, b))/(2*hh**2)
            w = np.sqrt(max(k0, 1e-300)/c2)
            f = lambda v: self.h(self.rph + w*np.sinh(v), b, +1)*w*np.cosh(v)
            v1 = np.arcsinh((self.rem - self.rph)/w)
            v0 = np.arcsinh((self.rp - self.rph)/w)
            return quad(f, v0, v1, points=[0.0], limit=800, epsabs=1e-14, epsrel=1e-11)[0]
        rD, dF, p3 = res
        if rD >= self.rem:
            return 0.0
        # rebota: r = r_D + t^2,  (k^r)^2 = t^2 P3(r)/r^4  =>  2t h(r) = 2 g^3 /(sqrt(B_O) sqrt(P3(r)));
        # P3 ~ (r - r_F) casi se anula en t = 0 cerca de b_c: t = sqrt(r_D - r_F) sinh(v)
        def f(t):
            r = rD + t*t
            P3 = np.polyval(p3, r)
            kr = t*np.sqrt(P3)/r**2
            Bv = self.Bf(r)
            sq = np.sqrt(max(self.eps**2 - Bv, 0.0))
            gm = Bv/(np.sqrt(self.BO)*(self.eps - kr*sq))
            gp = Bv/(np.sqrt(self.BO)*(self.eps + kr*sq))
            return 2*(gp**3 + gm**3)/(np.sqrt(self.BO)*np.sqrt(P3))
        a = np.sqrt(dF)
        fv = lambda v: f(a*np.sinh(v))*a*np.cosh(v)
        return quad(fv, 0.0, np.arcsinh(np.sqrt(self.rem - rD)/a), limit=800, epsabs=1e-14, epsrel=1e-11)[0]

    def F_afin(self, b):
        """Comprobación independiente: geodésica en el parámetro afín."""
        rp, rem = self.rp, self.rem

        def rhs(lam, y):
            r, kr, I = y
            Bv = self.Bf(r)
            dkr = -0.5*b**2*(Bp(r, M, self.Q, self.g)/r**2 - 2*Bv/r**3)
            # el rayo se integra hacia atrás desde el observador: el fotón físico va en sentido opuesto
            s = -np.sign(kr) if kr != 0 else 1.0
            emite = (r < rem) and (r > rp)
            dI = self.gfac(r, b, s)**3/(np.sqrt(self.BO)*r**2) if emite else 0.0
            return [kr, dkr, dI]

        def ev_h(lam, y):
            return y[0] - rp*(1 + 1e-9)
        ev_h.terminal = True

        def ev_sal(lam, y):
            return y[0] - rem
        ev_sal.terminal, ev_sal.direction = True, 1
        # comienza en r_em hacia adentro (fuera de r_em no hay emisión)
        y0 = [rem*(1 - 1e-12), -np.sqrt(self.kr2(rem, b)), 0.0]
        sol = solve_ivp(rhs, (0, 1e4), y0, method="DOP853", rtol=1e-11, atol=1e-13, events=(ev_h, ev_sal), max_step=0.5)
        return sol.y[2, -1]


# ----------------------------------------------------------------------------
# [1] Verificación simbólica
# ----------------------------------------------------------------------------
def verificacion_simbolica():
    print("[1] SymPy: corrimiento g y longitud propia")
    r, b, eps, BO, s = sp.symbols("r b epsilon B_O s", positive=True)
    Bs = sp.Function("B")(r)
    gmet = sp.diag(-Bs, 1/Bs, r**2)                         # (t, r, phi) en el plano ecuatorial
    kr = s*sp.sqrt(1 - Bs*b**2/r**2)
    k_up = sp.Matrix([1/Bs, kr, b/r**2])                    # k^t = E/B, k^phi = L/r^2 (E = 1, L = b)
    ue = sp.Matrix([eps/Bs, -sp.sqrt(eps**2 - Bs), 0])
    uo = sp.Matrix([1/sp.sqrt(BO), 0, 0])
    dot = lambda x, y: sp.simplify((x.T*gmet*y)[0])
    print("    k.k =", sp.simplify(dot(k_up, k_up).subs(s, 1)))
    print("    u_e.u_e =", dot(ue, ue))
    kue = dot(k_up, ue)
    print("    k.u_e + [eps + s sqrt(1 - B b^2/r^2) sqrt(eps^2 - B)]/B =",
          sp.simplify(kue + (eps + kr*sp.sqrt(eps**2 - Bs))/Bs))
    # en el observador B(r) = B_O:  k.u_O = g_tt k^t u_O^t = -B_O (1/B_O)(1/sqrt(B_O)) = -1/sqrt(B_O)
    print("    k.u_O + 1/sqrt(B_O) =", sp.simplify((-BO*(1/BO)*(1/sp.sqrt(BO))) + 1/sp.sqrt(BO)))
    print("    => g = (k.u_O)/(k.u_e) = B/(sqrt(B_O)[eps + s sqrt(1 - B b^2/r^2) sqrt(eps^2 - B)])")
    # r_s y eps
    Ms, Qs, gm = sp.symbols("M Q gamma", positive=True)
    Bq = 1 - 2*Ms/r + Qs**2/r**2 - gm*r
    print("    r^3 B'(r) =", sp.expand(r**3*sp.diff(Bq, r)), " => gamma r_s^3 - 2 M r_s + 2 Q^2 = 0")
    rs0 = sp.sqrt(2*Ms/gm)
    print("    Q = 0: r_s = sqrt(2M/gamma), eps^2 = B(r_s) =", sp.simplify(Bq.subs(Qs, 0).subs(r, rs0)),
          " -> 1 con gamma -> 0")


# ----------------------------------------------------------------------------
# [2]-[4] Verificaciones numéricas
# ----------------------------------------------------------------------------
def verificaciones():
    print("\n[2] F(b): cuadratura en r contra geodésica en lambda")
    for Q, g in CASOS:
        A = Acrecion(Q, g)
        print(f"  (Q, gamma) = ({Q}, {g}): r_+ = {A.rp:.5f}, r_s = {A.rs:.4f}, eps = {A.eps:.6f}, r_em = {A.rem:.3f},"
              f" B_O = {A.BO:.5f}, r_ph = {A.rph:.5f}, b_c = {A.bc:.5f}")
        for b in (2.0, 4.0, A.bc*1.02, 8.0, 12.0):
            F1, F2 = A.F(b), A.F_afin(b)
            print(f"      b={b:7.4f}: cuadratura = {F1:.10e}   afín = {F2:.10e}   dif rel = {abs(F1 - F2)/max(F1, 1e-300):.1e}")
    print("\n[2b] bfrak(r) = r/sqrt(B) creciente en (r_ph, r_++)  =>  borde de la imagen en b = r_s/sqrt(B(r_s))")
    for Q, g in CASOS[2:]:
        A = Acrecion(Q, g)
        rpp = horizontes(M, Q, g)[2]
        rr = np.linspace(A.rph*1.0001, rpp*0.9999, 200000)
        bf = rr/np.sqrt(B(rr, M, Q, g))
        blim = A.rs/np.sqrt(B(A.rs, M, Q, g))
        print(f"    (Q, gamma) = ({Q}, {g}): min d(bfrak)/dr > 0: {bool((np.diff(bf) > 0).all())};  b_lim = {blim:.4f};"
              f"  F(b_lim - 0.01) = {A.F(blim - 0.01):.4e},  F(b_lim + 0.01) = {A.F(blim + 0.01):.1e}")
    print("\n[3] gamma = Q = 0: máximo de F(b) en b = 3 sqrt 3 =", f"{3*np.sqrt(3):.6f}")
    for ro in (RO, 1e4):
        A = Acrecion(0.0, 0.0, ro)
        bs = 3*np.sqrt(3) + np.linspace(-0.02, 0.02, 400) + 0.5e-4     # malla de paso 1e-4 que no pisa b_c
        Fs = np.array([A.F(b) for b in bs])
        print(f"    r_O = {ro:g}: argmax en una malla de paso 1e-4 (centrada en b_c) = {bs[Fs.argmax()]:.6f}"
              f"   |argmax - 3 sqrt 3| = {abs(bs[Fs.argmax()] - 3*np.sqrt(3)):.1e}")
    print("\n[4] máximo de F(b) contra b_c")
    for Q, g in CASOS:
        A = Acrecion(Q, g)
        bs = A.bc + np.linspace(-0.02, 0.02, 400) + 0.5e-4
        Fs = np.array([A.F(b) for b in bs])
        print(f"    (Q, gamma) = ({Q}, {g}): argmax = {bs[Fs.argmax()]:.6f}   b_c = {A.bc:.6f}"
              f"   F(b_c ± 1e-2) = {A.F(A.bc - 1e-2):.4e}, {A.F(A.bc + 1e-2):.4e};  F(b_c ± 1e-6) = {A.F(A.bc - 1e-6):.4e}, {A.F(A.bc + 1e-6):.4e};  F(b_c ± 1e-9) = {A.F(A.bc - 1e-9):.4e}, {A.F(A.bc + 1e-9):.4e}")


# ----------------------------------------------------------------------------
# Figura
# ----------------------------------------------------------------------------
def perfil(A, bmax=20.0, N=900):
    bs = np.unique(np.concatenate([np.linspace(0.0, bmax, N), A.bc + np.geomspace(1e-6, 0.5, 120),
                                   A.bc - np.geomspace(1e-6, 0.5, 120)]))
    bs = bs[(bs >= 0) & (bs <= bmax)]
    return bs, np.array([A.F(b) for b in bs])


def figura():
    estilo()
    datos = {}
    for c in CASOS:
        A = Acrecion(*c)
        datos[c] = (A, *perfil(A, bmax=24.0))
    vmax = max(np.percentile(d[2], 99.0) for d in datos.values())
    fig = plt.figure(figsize=(13.0, 9.6))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.05], hspace=0.28, wspace=0.08)
    L = 16.0
    xx = np.linspace(-L, L, 700)
    X, Y = np.meshgrid(xx, xx)
    Rb = np.hypot(X, Y)
    titulos = {(0.0, 0.0): r"$Q=0,\ \gamma=0$", (0.8, 0.0): r"$Q=0.8,\ \gamma=0$",
               (0.0, 0.01): r"$Q=0,\ \gamma=0.01$", (0.8, 0.01): r"$Q=0.8,\ \gamma=0.01$"}
    for k, c in enumerate(CASOS):
        A, bs, Fs = datos[c]
        ax = fig.add_subplot(gs[0, k])
        img = np.interp(Rb, bs, Fs, right=0.0)
        im = ax.imshow(img, extent=(-L, L, -L, L), origin="lower", cmap="afmhot",
                       norm=colors.PowerNorm(0.6, vmin=0, vmax=vmax), interpolation="bilinear")
        ax.plot(A.bc*np.cos(np.linspace(0, 2*np.pi, 300)), A.bc*np.sin(np.linspace(0, 2*np.pi, 300)),
                color="white", lw=0.5, ls=":", alpha=0.7)
        ax.set_title(titulos[c], fontsize=12.5)
        ax.set_xlabel(r"$X/M$")
        if k == 0:
            ax.set_ylabel(r"$Y/M$")
        else:
            ax.set_yticklabels([])
        ax.set_xticks([-15, -10, -5, 0, 5, 10, 15])
        ax.set_yticks([-15, -10, -5, 0, 5, 10, 15])
    cax = fig.add_axes([0.915, 0.555, 0.011, 0.32])
    fig.colorbar(im, cax=cax).set_label(r"$F(b)$ (unid. arb.)")
    # perfiles
    a1 = fig.add_subplot(gs[1, :2])
    a2 = fig.add_subplot(gs[1, 2:])
    for c in CASOS:
        A, bs, Fs = datos[c]
        for a in (a1, a2):
            a.plot(np.concatenate([-bs[::-1], bs]), np.concatenate([Fs[::-1], Fs]), color=COL[c], lw=1.5, ls=LS[c[0]],
                   label=titulos[c] + fr"  ($b_c={A.bc:.3f}$)")
    a1.set_xlim(-20, 20)
    a1.set_ylim(0, vmax*1.6)
    a1.set_xlabel(r"$b/M$")
    a1.set_ylabel(r"$F(b)$")
    a1.axvline(3*np.sqrt(3), color="0.6", lw=0.6, ls=":")
    a1.axvline(-3*np.sqrt(3), color="0.6", lw=0.6, ls=":")
    a1.legend(loc="upper left", frameon=False, fontsize=9.5)
    a1.set_title(r"perfil de intensidad ($r_O=50M$)", fontsize=12)
    a2.set_xlim(3.0, 18.0)
    a2.set_yscale("log")
    a2.set_ylim(1e-4, 2.0*max(d[2].max() for d in datos.values()))
    a2.set_xlabel(r"$b/M$")
    a2.set_title("escala logarítmica", fontsize=12)
    for c in ((0.0, 0.01), (0.8, 0.01)):
        A = datos[c][0]
        bmx = A.rem/np.sqrt(A.Bf(A.rem))
        a2.axvline(bmx, color=COL[c], lw=0.7, ls=":")
    a2.text(13.0, 2e-4, r"$b=r_s/\sqrt{B(r_s)}$", fontsize=10.5, color="#1f4fbf")
    guardar(fig, "cap8_sombra_acrecion")


if __name__ == "__main__":
    verificacion_simbolica()
    verificaciones()
    figura()
