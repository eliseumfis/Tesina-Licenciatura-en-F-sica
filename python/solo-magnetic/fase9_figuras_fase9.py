#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fase 9 -- Integracion numerica completa del sistema de Hamilton-Jacobi
(sin usar formas cerradas parciales de Fases 5-7), clasificacion de
P5(r), familia de potenciales efectivos.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

plt.rcParams.update({
    "font.size": 11, "axes.grid": True, "grid.alpha": 0.3, "figure.autolayout": True,
})
OUTDIR = "/home/claude/tesina/fase9/"


def Bfun(r, M, Q, gamma):
    return 1 - 2 * M / r + Q**2 / r**2 - gamma * r


def P5_coeffs_full(M, Q, gamma, m, K, E):
    a5 = m**2 * gamma
    a4 = E**2 - m**2
    a3 = 2 * m**2 * M + K**2 * gamma
    a2 = -(m**2 * Q**2 + K**2)
    a1 = 2 * M * K**2
    a0 = -K**2 * Q**2
    return np.array([a5, a4, a3, a2, a1, a0])


def P5_and_prime(r, coeffs):
    P5 = np.polyval(coeffs, r)
    dcoeffs = np.polyder(coeffs)
    P5p = np.polyval(dcoeffs, r)
    return P5, P5p


def Theta_and_prime(theta, K, q, Qbh, J, h=1e-6):
    def Th(th):
        u = J - q * Qbh * (1 - np.cos(th))
        return K**2 - u**2 / np.sin(th)**2
    Theta = Th(theta)
    Thp = (Th(theta + h) - Th(theta - h)) / (2 * h)
    return Theta, Thp


def integrate_full_mino(M, Q, gamma, m, q, Qbh, E, K, J, r0, theta0, gamma_max, n=6000):
    """Integra el sistema completo en tiempo de Mino usando EDOs de 2do orden
    robustas (r''=P5'(r)/2, theta''=Theta'(theta)/2), evitando el problema de
    signo de raiz cuadrada en los puntos de retorno. phi y t son de 1er orden
    (sin ambiguedad de signo)."""
    coeffs = P5_coeffs_full(M, Q, gamma, m, K, E)

    def rhs(g, y):
        r, rp, theta, thp, phi, t = y
        _, P5p = P5_and_prime(r, coeffs)
        _, Thp = Theta_and_prime(theta, K, q, Qbh, J)
        rpp = 0.5 * P5p  # (dr/dgamma)^2=P5(r) (Fase 6) => r''=P5'(r)/2
        thpp = 0.5 * Thp
        u = J - q * Qbh * (1 - np.cos(theta))
        phip = u / np.sin(theta)**2
        Bt = Bfun(r, M, Q, gamma)
        tp = E * r**2 / Bt
        return [rp, rpp, thp, thpp, phip, tp]

    # Condiciones iniciales consistentes con las ligaduras (dr/dg)^2=P5(r),
    # (dth/dg)^2=Theta(th): si theta0,r0 no son puntos de retorno, la derivada
    # inicial NO es cero, se calcula de la propia ligadura.
    P5_0, _ = P5_and_prime(r0, coeffs)
    Theta_0, _ = Theta_and_prime(theta0, K, q, Qbh, J)
    rp0 = np.sqrt(max(P5_0, 0.0))
    thp0 = np.sqrt(max(Theta_0, 0.0))

    gamma_eval = np.linspace(0, gamma_max, n)
    y0 = [r0, rp0, theta0, thp0, 0.0, 0.0]
    sol = solve_ivp(rhs, [0, gamma_max], y0, t_eval=gamma_eval, method="DOP853",
                     rtol=1e-10, atol=1e-12, max_step=(gamma_max / n) * 3)
    return sol.t, sol.y


# ========================================================================
# FIGURA 1: trayectoria 3D genérica
# ========================================================================
def E_for_turning_point(r0, M, Q, gamma, m, K):
    """Resuelve E>0 tal que P5(r0)=0 (r0 es un punto de retorno radial exacto)."""
    rest = (m**2 * gamma * r0**5 + (2 * m**2 * M + K**2 * gamma) * r0**3
            - (m**2 * Q**2 + K**2) * r0**2 + 2 * M * K**2 * r0 - K**2 * Q**2)
    E2 = m**2 - rest / r0**4
    if E2 <= 0:
        raise ValueError(f"E^2={E2}<=0 para estos parametros; elegir otro r0/K.")
    return np.sqrt(E2)


def figura_trayectoria():
    # gamma=0 aqui (sin quintaesencia) para garantizar un sector radial acotado
    # y robusto (evita el termino r^5 que puede producir escape a infinito para
    # parametros arbitrarios); el punto de esta figura es mostrar el confinamiento
    # ANGULAR al cono, ya demostrado analiticamente en Fases 4-5.
    M, Q, gamma, m, q, Qbh = 1.0, 0.3, 0.0, 1.0, 0.6, 0.5
    K, J = 3.0, 2.0
    r0 = 15.0
    E = E_for_turning_point(r0, M, Q, gamma, m, K)
    print(f"E (turning point en r0={r0}) = {E}")
    Jcal = np.sqrt(K**2 + q**2 * Qbh**2)
    Jz = J - q * Qbh
    xi0 = -q * Qbh * Jz / Jcal**2
    A = K * np.sqrt(max(Jcal**2 - Jz**2, 0.0)) / Jcal**2
    theta1 = np.arccos(np.clip(xi0 + A, -1, 1))
    theta2 = np.arccos(np.clip(xi0 - A, -1, 1))
    theta0 = np.arccos(xi0)

    gam, ys = integrate_full_mino(M, Q, gamma, m, q, Qbh, E, K, J, r0, theta0,
                                   gamma_max=6.0, n=8000)
    r, theta, phi = ys[0], ys[2], ys[4]

    x = r * np.sin(theta) * np.cos(phi)
    y = r * np.sin(theta) * np.sin(phi)
    z = r * np.cos(theta)

    fig = plt.figure(figsize=(11, 5))
    ax1 = fig.add_subplot(1, 2, 1)
    ax1.plot(x, y, lw=0.5, color="#1f5fa8")
    ax1.set_xlabel("$x$"); ax1.set_ylabel("$y$"); ax1.set_title("Proyección $x$-$y$")
    ax1.set_aspect("equal")

    ax2 = fig.add_subplot(1, 2, 2)
    ax2.plot(np.sqrt(x**2 + y**2), z, lw=0.5, color="#1f5fa8")
    rho_max = np.sqrt(x**2 + y**2).max() * 1.1
    for th, lbl in [(theta1, r"$\theta_1$"), (theta2, r"$\theta_2$")]:
        ax2.plot([0, rho_max * np.sin(th)], [0, rho_max * np.cos(th)], "--",
                  color="#c0392b", lw=1.2)
    ax2.set_xlabel(r"$\rho=\sqrt{x^2+y^2}$"); ax2.set_ylabel("$z$")
    ax2.set_title("Proyección $\\rho$-$z$ (con cono $\\theta_1,\\theta_2$)")
    ax2.set_aspect("equal")

    fig.suptitle(rf"$M={M},Q={Q},\gamma={gamma},q={q},K={K},J={J},E={E}$"
                 " -- integración completa (Fase 2), sin formas cerradas parciales")
    fig.savefig(OUTDIR + "fig_trayectoria_3D.png", dpi=160)
    plt.close(fig)
    print("fig_trayectoria_3D.png OK. theta range observado:",
          np.degrees(theta.min()), np.degrees(theta.max()),
          " vs prediccion:", np.degrees(min(theta1, theta2)), np.degrees(max(theta1, theta2)))


# ========================================================================
# FIGURA 2: orbita esferica D=0 (cono exacto)
# ========================================================================
def figura_cono():
    M, Q, gamma, m = 1.0, 0.5, 0.02, 1.0
    q, Qbh = 0.6, 0.5
    K = 4.5
    Jcal = np.sqrt(K**2 + q**2 * Qbh**2)
    J = q * Qbh + Jcal  # fuerza D=0 (Jz=Jcal)
    theta_c = np.arccos(-q * Qbh / Jcal)

    # E tal que r0 sea un radio circular razonable: elegimos E fijo y r0 grande arbitrario
    E = 1.01
    r0 = 15.0
    gam, ys = integrate_full_mino(M, Q, gamma, m, q, Qbh, E, K, J, r0, theta_c,
                                   gamma_max=6.0, n=8000)
    r, theta, phi = ys[0], ys[2], ys[4]

    err = np.max(np.abs(theta - theta_c))
    print(f"fig_orbita_esferica_cono.png: max|theta-theta_c| = {err:.3e} rad "
          f"(theta_c={np.degrees(theta_c):.4f} deg)")

    x = r * np.sin(theta) * np.cos(phi)
    y = r * np.sin(theta) * np.sin(phi)
    z = r * np.cos(theta)

    fig = plt.figure(figsize=(11, 5))
    ax1 = fig.add_subplot(1, 2, 1)
    ax1.plot(x, y, lw=0.5, color="#1f8a4c")
    ax1.set_xlabel("$x$"); ax1.set_ylabel("$y$"); ax1.set_aspect("equal")
    ax1.set_title("Proyección $x$-$y$")

    ax2 = fig.add_subplot(1, 2, 2)
    ax2.plot(gam, np.degrees(theta - theta_c), lw=0.8, color="#1f8a4c")
    ax2.axhline(0, color="gray", ls=":")
    ax2.set_xlabel(r"$\gamma$"); ax2.set_ylabel(r"$\theta-\theta_c$ (grados)")
    ax2.set_title(rf"Error máx = {err:.2e} rad")

    fig.suptitle(rf"Órbita esférica $D=0$: $\theta_c={np.degrees(theta_c):.3f}^\circ$"
                 " -- integración completa del sistema")
    fig.savefig(OUTDIR + "fig_orbita_esferica_cono.png", dpi=160)
    plt.close(fig)
    print("fig_orbita_esferica_cono.png OK")


# ========================================================================
# FIGURA 3: clasificacion de P5(r) en (E,K)
# ========================================================================
def figura_clasificacion():
    M, Q, gamma, m = 1.0, 0.8, 0.03, 1.0

    def P5_coeffs(K, E):
        a5 = m**2 * gamma
        a4 = E**2 - m**2
        a3 = 2 * m**2 * M + K**2 * gamma
        a2 = -(m**2 * Q**2 + K**2)
        a1 = 2 * M * K**2
        a0 = -K**2 * Q**2
        return [a5, a4, a3, a2, a1, a0]

    Es = np.linspace(0.9, 1.15, 90)
    Ks = np.linspace(0.1, 10, 90)
    nroots = np.zeros((len(Ks), len(Es)))

    for i, K in enumerate(Ks):
        for j, E in enumerate(Es):
            coeffs = P5_coeffs(K, E)
            roots = np.roots(coeffs)
            real_pos = roots[(np.abs(roots.imag) < 1e-7) & (roots.real > 0)]
            nroots[i, j] = len(real_pos)

    fig, ax = plt.subplots(figsize=(8, 6))
    im = ax.pcolormesh(Es, Ks, nroots, shading="auto", cmap="viridis")
    fig.colorbar(im, ax=ax, label=r"# raíces reales positivas de $\mathcal{P}_5(r)$")
    ax.set_xlabel("$E$")
    ax.set_ylabel("$K$")
    ax.set_title(rf"Clasificación $\mathcal{{P}}_5(r)$: $M={M},Q={Q},\gamma={gamma},m={m}$")
    fig.savefig(OUTDIR + "fig_clasificacion_P5.png", dpi=160)
    plt.close(fig)
    print("fig_clasificacion_P5.png OK")


# ========================================================================
# FIGURA 4: familia de Veff(r), Kc critico
# ========================================================================
def figura_veff_familia():
    M, Q, gamma, m = 1.0, 0.8, 0.03, 1.0
    r = np.linspace(0.5, 25, 3000)

    def Veff(rr, K):
        return Bfun(rr, M, Q, gamma) * (m**2 + K**2 / rr**2)

    fig, ax = plt.subplots(figsize=(8, 5.5))
    Ks_plot = [2, 3, 3.5, 3.75, 4, 5, 6]
    for K in Ks_plot:
        ax.plot(r, Veff(r, K), lw=1.6, label=f"$K={K}$")
    ax.axhline(1.0, color="gray", ls=":", lw=1)
    ax.set_ylim(-0.3, 2.5)
    ax.set_xlabel("$r$")
    ax.set_ylabel(r"$V_{\rm eff}(r)$")
    ax.set_title(rf"Familia $V_{{\rm eff}}(r)$: $M={M},Q={Q},\gamma={gamma},m={m}$"
                 " (pozo desaparece al aumentar $K$ más allá de $K_c$)")
    ax.legend(fontsize=8.5, ncol=2)
    fig.savefig(OUTDIR + "fig_veff_familia.png", dpi=160)
    plt.close(fig)
    print("fig_veff_familia.png OK")


if __name__ == "__main__":
    figura_trayectoria()
    figura_cono()
    figura_clasificacion()
    figura_veff_familia()
    print("Listo.")
