#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fase 7 -- Verificacion numerica: phi(gamma) forma cerrada, checkpoint q->0,
identidad de residuos del subcaso K=0, y t(sigma) para K=0.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

plt.rcParams.update({
    "font.size": 11, "axes.grid": True, "grid.alpha": 0.3, "figure.autolayout": True,
})
OUTDIR = "/home/claude/tesina/fase7/"


def derived4(K, q, Q, J):
    Jcal = np.sqrt(K**2 + q**2 * Q**2)
    Jz = J - q * Q
    return Jcal, Jz


def xi_of_gamma(gamma, K, q, Q, J, gamma0=0.0):
    Jcal, Jz = derived4(K, q, Q, J)
    xi0 = -q * Q * Jz / Jcal**2
    A = K * np.sqrt(max(Jcal**2 - Jz**2, 0.0)) / Jcal**2
    return xi0 + A * np.cos(Jcal * (gamma - gamma0)), xi0, A, Jcal, Jz


# ========================================================================
# FIGURA 1 y 2: phi(gamma)
# ========================================================================
def figuras_phi():
    K, q, Q, J = 2.2, 0.6, 0.5, 1.4
    Jcal, Jz = derived4(K, q, Q, J)
    xi0 = -q * Q * Jz / Jcal**2
    A = K * np.sqrt(max(Jcal**2 - Jz**2, 0.0)) / Jcal**2
    xi_plus, xi_minus = xi0 + A, xi0 - A

    a_minus = 1 - xi0
    a_plus = 1 + xi0
    disc_minus = np.sqrt((1 - xi_plus) * (1 - xi_minus))
    disc_plus = np.sqrt((1 + xi_plus) * (1 + xi_minus))

    def phi_closed(gamma, gamma0=0.0):
        psi = Jcal * (gamma - gamma0)
        Acoef = J / 2.0
        Bcoef = (J - 2 * q * Q) / 2.0
        term1 = 2 * Acoef / (Jcal * disc_minus) * np.arctan(
            np.sqrt((a_minus + A) / (a_minus - A)) * np.tan(psi / 2.0))
        term2 = 2 * Bcoef / (Jcal * disc_plus) * np.arctan(
            np.sqrt((a_plus - A) / (a_plus + A)) * np.tan(psi / 2.0))
        return term1 + term2

    # Integracion numerica independiente de dphi/dgamma = u(xi)/(1-xi^2)
    def rhs(g, y):
        xi, _ = xi_of_gamma(np.array([g]), K, q, Q, J)[0], None
        u = Jz + q * Q * xi
        dphi = u / (1 - xi**2)
        return [dphi]

    gamma_max = 0.9 * (np.pi / Jcal)  # antes de tan(psi/2) diverger (psi=pi)
    gamma_eval = np.linspace(1e-4, gamma_max, 400)
    sol = solve_ivp(rhs, [gamma_eval[0], gamma_eval[-1]], [0.0], t_eval=gamma_eval,
                     method="DOP853", rtol=1e-11, atol=1e-13)
    phi_num = sol.y[0]

    # forma cerrada, offset para coincidir con condicion inicial phi(gamma_eval[0])=0
    phi_cf = phi_closed(gamma_eval) - phi_closed(gamma_eval[0])

    err = np.max(np.abs(phi_num - phi_cf))
    print(f"phi(gamma): error maximo forma cerrada vs numerica = {err:.3e}")

    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    ax.plot(gamma_eval, phi_cf, color="#1f5fa8", lw=2.2, label="forma cerrada (arctan)")
    ax.plot(gamma_eval[::18], phi_num[::18], "o", ms=4.5, mfc="none", mew=1.3,
             color="#c0392b", label="integración numérica de $d\\varphi/d\\gamma$")
    ax.set_xlabel(r"$\gamma$")
    ax.set_ylabel(r"$\varphi(\gamma)-\varphi(\gamma_0)$")
    ax.set_title(rf"$K={K},q={q},Q={Q},J={J}$  (error máx={err:.2e})")
    ax.legend(fontsize=9)
    fig.savefig(OUTDIR + "fig_phi_gamma.png", dpi=170)
    plt.close(fig)
    print("fig_phi_gamma.png OK")

    # --- checkpoint q->0 ---
    q0, K0, J0 = 0.0, 1.4, 1.4  # K=J cuando q=0
    gamma_eval2 = np.linspace(0, 3, 300)

    def rhs0(g, y):
        xi, *_ = xi_of_gamma(np.array([g]), K0, q0, Q, J0)
        u = (J0 - q0 * Q) + q0 * Q * xi
        return [u / (1 - xi**2)]

    sol0 = solve_ivp(rhs0, [0, 3], [0.0], t_eval=gamma_eval2, method="DOP853",
                      rtol=1e-11, atol=1e-13)
    phi0_num = sol0.y[0]
    phi0_lin = J0 * gamma_eval2

    fig, ax = plt.subplots(figsize=(7, 4.4))
    ax.plot(gamma_eval2, phi0_lin, color="#1f5fa8", lw=2.4, label=r"$J\gamma$ (predicción)")
    ax.plot(gamma_eval2[::15], phi0_num[::15], "o", ms=4.5, mfc="none", mew=1.3,
             color="#c0392b", label="integración numérica ($q=0$)")
    ax.set_xlabel(r"$\gamma$")
    ax.set_ylabel(r"$\varphi(\gamma)$")
    ax.set_title(rf"Checkpoint $q\to0$: $K=J={J0}$")
    ax.legend(fontsize=9.5)
    fig.savefig(OUTDIR + "fig_phi_q0.png", dpi=170)
    plt.close(fig)
    print("fig_phi_q0.png OK")


# ========================================================================
# FIGURA 3: identidad de residuos (subcaso K=0)
# ========================================================================
def figura_residuos():
    r_minus, r_plus, r_pp = 0.4, 1.3, 8.0  # horizontes de prueba (r_- < r_+ < r_++)

    def Dfun(r):
        return (r - r_minus) * (r - r_plus) * (r_pp - r)

    def Dprime(ri, others):
        return (ri - others[0]) * (others[1] - ri) if False else None

    Dp_minus = (r_minus - r_plus) * (r_pp - r_minus)
    Dp_plus = (r_plus - r_minus) * (r_pp - r_plus)
    Dp_pp = -(r_pp - r_minus) * (r_pp - r_plus)

    def rhs_direct(r):
        return r**3 / Dfun(r)

    def rhs_residues(r):
        return (-1
                + r_minus**3 / (Dp_minus * (r - r_minus))
                + r_plus**3 / (Dp_plus * (r - r_plus))
                + r_pp**3 / (Dp_pp * (r - r_pp)))

    r_test = np.linspace(2.0, 6.5, 400)  # region entre r_+ y r_++, lejos de polos
    lhs = rhs_direct(r_test)
    rhs = rhs_residues(r_test)
    err = np.max(np.abs(lhs - rhs))
    print(f"Identidad de residuos: error maximo = {err:.3e}")

    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    ax.plot(r_test, lhs, color="#1f5fa8", lw=3.0, alpha=0.4, label=r"$r^3/D(r)$ (directo)")
    ax.plot(r_test[::15], rhs[::15], "o", ms=4.5, mfc="none", mew=1.3, color="#c0392b",
             label=r"$-1+\sum_i r_i^3/[D'(r_i)(r-r_i)]$ (residuos)")
    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$r^3/D(r)$")
    ax.set_title(rf"$r_-={r_minus},r_+={r_plus},r_{{++}}={r_pp}$  (error máx={err:.2e})")
    ax.legend(fontsize=9.5)
    fig.savefig(OUTDIR + "fig_residuos_K0.png", dpi=170)
    plt.close(fig)
    print("fig_residuos_K0.png OK")


# ========================================================================
# FIGURA 4: t(sigma) para K=0, integracion conjunta (r,t)
# ========================================================================
def figura_t_sigma():
    M, Q, gamma, m, E = 1.0, 0.5, 0.05, 1.0, 1.05
    a = m**2 * gamma
    bb = E**2 - m**2
    c = 2 * m**2 * M
    d = -m**2 * Q**2

    def Bfun(r):
        return 1 - 2 * M / r + Q**2 / r**2 - gamma * r

    def C3(r):
        return a * r**3 + bb * r**2 + c * r + d

    def C3prime(r):
        return 3 * a * r**2 + 2 * bb * r + c

    roots = np.roots([a, bb, c, d])
    real_pos = np.sort(roots[np.abs(roots.imag) < 1e-8].real)
    r0 = real_pos[real_pos > 1e-6].max()

    sigma_max = 2.2
    sigma_eval = np.linspace(0, sigma_max, 500)

    def rhs(s, y):
        r, rp, t = y
        return [rp, 0.5 * C3prime(r), E * r / Bfun(r)]

    def event_horizon(s, y):
        return Bfun(y[0]) - 1e-3
    event_horizon.terminal = True
    event_horizon.direction = -1

    sol = solve_ivp(rhs, [0, sigma_max], [r0, 0.0, 0.0], t_eval=sigma_eval,
                     method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.01,
                     events=event_horizon)
    n = len(sol.t)
    sigma_eval = sol.t
    r_of_sigma = sol.y[0][:n]
    t_of_sigma = sol.y[2][:n]
    print(f"Integracion detenida en sigma={sigma_eval[-1]:.4f} (r={r_of_sigma[-1]:.4f}), "
          f"{n} puntos de {len(np.linspace(0, 2.2, 500))} solicitados.")

    # Verificacion cruzada: integrar dt/dsigma = E*r/B(r) por cuadratura directa
    # usando r(sigma) ya obtenido (chequeo de consistencia interna, no forma cerrada)
    integrand = E * r_of_sigma / Bfun(r_of_sigma)
    t_quad = np.concatenate([[0], np.cumsum(
        0.5 * (integrand[1:] + integrand[:-1]) * np.diff(sigma_eval))])
    err = np.max(np.abs(t_of_sigma - t_quad))
    print(f"t(sigma) K=0: error maximo EDO vs cuadratura = {err:.3e}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4))
    ax1.plot(sigma_eval, r_of_sigma, color="#1f5fa8", lw=2)
    ax1.set_xlabel(r"$\sigma$"); ax1.set_ylabel(r"$r(\sigma)$")
    ax1.set_title("Caída radial $K=0$")

    ax2.plot(sigma_eval, t_of_sigma, color="#1f5fa8", lw=2.2, label="EDO acoplada")
    ax2.plot(sigma_eval[::20], t_quad[::20], "o", ms=4.5, mfc="none", mew=1.3,
             color="#c0392b", label="cuadratura directa")
    ax2.set_xlabel(r"$\sigma$"); ax2.set_ylabel(r"$t(\sigma)$")
    ax2.set_title(rf"$t(\sigma)$ (error máx={err:.2e})")
    ax2.legend(fontsize=9)
    fig.savefig(OUTDIR + "fig_t_sigma_K0.png", dpi=170)
    plt.close(fig)
    print("fig_t_sigma_K0.png OK")


if __name__ == "__main__":
    figuras_phi()
    figura_residuos()
    figura_t_sigma()
    print("Listo.")
