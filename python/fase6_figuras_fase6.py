#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fase 6 -- Verificacion numerica (Python) del polinomio radial P5(r),
el checkpoint m->0 contra JOPV (Photon paths ..., Jelvez et al.), y la
reduccion de Weierstrass del subcaso K=0.

Genera:
  1. fig_P5_roots.png       -- P5(r) y sus raices reales / region fisica.
  2. fig_checkpoint_m0.png  -- P5(r)/E^2 (m pequeno) -> P4_JOPV(r) exacto.
  3. fig_K0_weierstrass.png -- r(sigma): integracion directa del cubico vs.
                                integracion independiente de la forma de
                                Weierstrass (dx/ds)^2=4x^3-g2 x-g3, mapeada
                                de vuelta con r = k x - b/(3a).
  4. fig_Veff.png           -- Potencial efectivo V_eff(r) para varios K.

No se usa mpmath (no disponible en este entorno): la verificacion de
Weierstrass se hace integrando DOS ODEs de segundo orden completamente
independientes (la cubica original en r, y la forma normalizada en x) y
comparando sus soluciones tras revertir el cambio de variable -- un
chequeo igual de fuerte que comparar contra una wp(.) evaluada, sin
requerir una libreria de funciones elipticas.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

plt.rcParams.update({
    "font.size": 11,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "figure.autolayout": True,
})

OUTDIR = "/home/claude/tesina/fase6/"


def B(r, M, Q, gamma):
    return 1 - 2 * M / r + Q**2 / r**2 - gamma * r


def Veff(r, M, Q, gamma, m, K):
    return B(r, M, Q, gamma) * (m**2 + K**2 / r**2)


def P5_coeffs(M, Q, gamma, m, K, E):
    """Devuelve [a5,a4,a3,a2,a1,a0] tal que P5(r)=sum a_i r^i (orden numpy: mayor a menor)."""
    a5 = m**2 * gamma
    a4 = E**2 - m**2
    a3 = 2 * m**2 * M + K**2 * gamma
    a2 = -(m**2 * Q**2 + K**2)
    a1 = 2 * M * K**2
    a0 = -K**2 * Q**2
    return np.array([a5, a4, a3, a2, a1, a0])


def P5_eval(r, M, Q, gamma, m, K, E):
    c = P5_coeffs(M, Q, gamma, m, K, E)
    return np.polyval(c, r)


def P4_JOPV(r, M, Q, gamma, b):
    return r**4 + gamma * b**2 * r**3 - b**2 * r**2 + 2 * M * b**2 * r - Q**2 * b**2


# ========================================================================
# FIGURA 1: P5(r) y sus raices reales
# ========================================================================
def figura_1():
    M, Q, gamma, m, K, E = 1.0, 0.5, 0.05, 1.0, 2.2, 1.10
    coeffs = P5_coeffs(M, Q, gamma, m, K, E)
    roots = np.roots(coeffs)
    real_roots = np.sort(roots[np.abs(roots.imag) < 1e-8].real)
    real_roots_pos = real_roots[real_roots > 0]
    print("Raices de P5(r):", roots)
    print("Raices reales positivas:", real_roots_pos)

    rmax = max(real_roots_pos.max() * 1.6, 8) if len(real_roots_pos) else 15
    r = np.linspace(0.05, rmax, 3000)
    P5 = P5_eval(r, M, Q, gamma, m, K, E)

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(r, P5, color="#1f5fa8", lw=1.8, label=r"$\mathcal{P}_5(r)$")
    ax.axhline(0, color="k", lw=0.8)
    ax.fill_between(r, 0, P5, where=(P5 >= 0), color="#1f8a4c", alpha=0.15,
                     label="región física $\\mathcal{P}_5\\geq0$")
    for rt in real_roots_pos:
        ax.plot(rt, 0, "o", color="#c0392b", ms=6, zorder=5)
    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$\mathcal{P}_5(r)$")
    ax.set_title(rf"$M={M},\,Q={Q},\,\gamma={gamma},\,m={m},\,K={K},\,E={E}$")
    ax.legend(fontsize=9.5)
    fig.savefig(OUTDIR + "fig_P5_roots.png", dpi=170)
    plt.close(fig)
    print("fig_P5_roots.png OK")


# ========================================================================
# FIGURA 2: checkpoint m->0
# ========================================================================
def figura_2():
    M, Q, gamma, K, E = 1.0, 0.8, 0.05, 10.0, 1.2
    b = K / E
    r = np.linspace(0.3, 20, 2000)

    P4_exact = P4_JOPV(r, M, Q, gamma, b)

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(r, P4_exact, color="k", lw=3.2, alpha=0.35,
             label=r"$\mathcal{P}_4^{\rm JOPV}(r)$ (exacto, JOPV)")

    for m_test, style in [(0.3, "--"), (0.1, "-."), (0.01, ":")]:
        P5_over_E2 = P5_eval(r, M, Q, gamma, m_test, K, E) / E**2
        err = np.max(np.abs(P5_over_E2 - P4_exact))
        ax.plot(r, P5_over_E2, style, lw=1.8,
                 label=rf"$\mathcal{{P}}_5(r)/E^2,\ m={m_test}$  (err.max={err:.3f})")

    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$\mathcal{P}_5(r)/E^2$")
    ax.set_title(rf"Checkpoint $m\to0$: $M={M},Q={Q},\gamma={gamma},K={K},E={E}$ ($b=K/E={b:.3f}$)")
    ax.legend(fontsize=8.5)
    fig.savefig(OUTDIR + "fig_checkpoint_m0.png", dpi=170)
    plt.close(fig)
    print("fig_checkpoint_m0.png OK")


# ========================================================================
# FIGURA 3: subcaso K=0, reduccion de Weierstrass
# ========================================================================
def figura_3():
    M, Q, gamma, m, E = 1.0, 0.5, 0.05, 1.0, 1.05
    a = m**2 * gamma
    bb = E**2 - m**2
    c = 2 * m**2 * M
    d = -m**2 * Q**2

    def C3(r):
        return a * r**3 + bb * r**2 + c * r + d

    def C3prime(r):
        return 3 * a * r**2 + 2 * bb * r + c

    # Punto de retorno: raiz real positiva de C3(r)=0
    roots_C3 = np.roots([a, bb, c, d])
    real_roots = np.sort(roots_C3[np.abs(roots_C3.imag) < 1e-8].real)
    real_pos = real_roots[real_roots > 1e-6]
    r0 = real_pos.max() if len(real_pos) else 5.0
    print("Raices de C3(r):", roots_C3, "  r0(turning point) =", r0)

    # --- Reduccion de Weierstrass (algebra de la Sec. 4 del documento) ---
    p_ = c - bb**2 / (3 * a)
    q_ = d - bb * c / (3 * a) + 2 * bb**3 / (27 * a**2)
    k = (4.0 / a) ** (1.0 / 3.0)
    g2 = -p_ * k
    g3 = -q_

    print(f"a={a}, b={bb}, c={c}, d={d}")
    print(f"p'={p_}, q''={q_}, k={k}, g2={g2}, g3={g3}")

    # --- Integracion 1: cubico original en r, variable sigma ---
    sigma_max = 3.0
    sigma_eval = np.linspace(0.0, sigma_max, 700)

    def rhs_r(s, y):
        r, rp = y
        return [rp, 0.5 * C3prime(r)]

    sol_r = solve_ivp(rhs_r, [0, sigma_max], [r0, 0.0], t_eval=sigma_eval,
                       method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01)
    r_of_sigma = sol_r.y[0]

    # --- Integracion 2: forma normalizada en x, variable s = sigma/k ---
    x0 = (r0 + bb / (3 * a)) / k
    s_eval = sigma_eval / k

    def rhs_x(s, y):
        # d/ds[(x')^2] = 2x'(x'' ) = d/ds[4x^3-g2 x-g3] = (12x^2-g2) x'
        # => x'' = (12x^2 - g2)/2 = 6x^2 - g2/2
        x, xp = y
        return [xp, 6 * x**2 - g2 / 2.0]

    sol_x = solve_ivp(rhs_x, [0, s_eval[-1]], [x0, 0.0], t_eval=s_eval,
                       method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01 / k)
    x_of_s = sol_x.y[0]
    r_from_x = k * x_of_s - bb / (3 * a)

    err = np.max(np.abs(r_of_sigma - r_from_x))
    print(f"Error maximo |r(sigma) - r_from_x(s=sigma/k)| = {err:.3e}")

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(sigma_eval, r_of_sigma, color="#1f5fa8", lw=2.2,
             label=r"integraci\'on directa de $(\mathrm{d}r/\mathrm{d}\sigma)^2=\mathcal{C}_3(r)$")
    ax.plot(sigma_eval[::18], r_from_x[::18], "o", ms=4.5, mfc="none", mew=1.3,
             color="#c0392b",
             label=r"$r=k\,x(s)-b/(3a)$, con $x(s)$ integrado independientemente de $(\mathrm{d}x/\mathrm{d}s)^2=4x^3-g_2x-g_3$")
    ax.set_xlabel(r"$\sigma$ (tiempo radial, $\mathrm{d}\sigma=\mathrm{d}\tau/r$)")
    ax.set_ylabel(r"$r(\sigma)$")
    ax.set_title(rf"Subcaso $K=0$ (ca\'ida radial): $M={M},Q={Q},\gamma={gamma},m={m},E={E}$"
                 f"\n" + rf"$|$error m\'aximo$|={err:.2e}$")
    ax.legend(fontsize=8)
    fig.savefig(OUTDIR + "fig_K0_weierstrass.png", dpi=170)
    plt.close(fig)
    print("fig_K0_weierstrass.png OK")


# ========================================================================
# FIGURA 4: potencial efectivo V_eff(r) para varios K
# ========================================================================
def figura_4():
    M, Q, gamma, m = 1.0, 0.8, 0.05, 1.0
    r = np.linspace(0.3, 20, 2000)

    fig, ax = plt.subplots(figsize=(8, 5))
    for K in [0.0, 2.0, 4.0, 6.0, 9.0, 12.0]:
        V = Veff(r, M, Q, gamma, m, K)
        ax.plot(r, V, lw=1.8, label=rf"$K={K}$")
    ax.axhline(1.0, color="gray", ls=":", lw=1.0, label=r"$E^2=1$ (part\'icula en reposo en $\infty$)")
    ax.set_ylim(-0.2, 3)
    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$V_{\rm eff}(r)=B(r)(m^2+K^2/r^2)$")
    ax.set_title(rf"Potencial efectivo: $M={M},Q={Q},\gamma={gamma},m={m}$")
    ax.legend(fontsize=8.5, ncol=2)
    fig.savefig(OUTDIR + "fig_Veff.png", dpi=170)
    plt.close(fig)
    print("fig_Veff.png OK")


if __name__ == "__main__":
    figura_1()
    figura_2()
    figura_3()
    figura_4()
    print("Listo.")
