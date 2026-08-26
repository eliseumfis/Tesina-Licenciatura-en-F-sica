#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fase 5 -- Verificacion numerica (Python) de la solucion cerrada theta(gamma).

Genera las cuatro figuras referenciadas en fase5.tex:
  1. fig_Theta_Xi.png    -- Theta(theta) y Xi(xi) con raices marcadas.
  2. fig_theta_gamma.png -- theta(gamma) forma cerrada vs. integracion numerica
                             independiente de la ODE (xi'' = -J^2 xi - qQ Jz).
  3. fig_barrido_q.png   -- amplitud A(q) colapsando a cero cuando K=J y q->0.
  4. fig_raiz_doble.png  -- caso D=0 (orbita esferica), theta(gamma) = theta_c = const.

Convencion: se integra la ODE de segundo orden en xi = cos(theta),

    xi''(gamma) = -Jcal^2 xi - q Q Jz ,

obtenida al diferenciar (dxi/dgamma)^2 = Xi(xi) respecto de gamma. Esta
ecuacion es un oscilador armonico forzado (constante), lineal, SIN
ambiguedad de signo de raiz cuadrada -- exactamente el mismo patron
robusto usado en los scripts .wls de Fases 2-3 y 4 (evitar r'=+-sqrt(...)).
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

OUTDIR = "/home/claude/tesina/fase5/"

# ----------------------------------------------------------------------
# Cantidades derivadas (Fase 4)
# ----------------------------------------------------------------------
def derived(K, q, Q, J):
    Jcal = np.sqrt(K**2 + q**2 * Q**2)     # J = sqrt(K^2+q^2Q^2)
    Jz = J - q * Q                          # J_z = J - qQ
    D = K**2 * (Jcal**2 - Jz**2)            # discriminante
    return Jcal, Jz, D


def Theta_of_theta(theta, K, q, Q, J):
    u = J - q * Q * (1.0 - np.cos(theta))
    return K**2 - u**2 / np.sin(theta) ** 2


def Xi_of_xi(xi, K, q, Q, J):
    Jcal, Jz, _ = derived(K, q, Q, J)
    return -Jcal**2 * xi**2 - 2 * q * Q * Jz * xi + (K**2 - Jz**2)


def closed_form_theta(gamma, K, q, Q, J, gamma0=0.0, sign=+1.0):
    Jcal, Jz, D = derived(K, q, Q, J)
    xi0 = -q * Q * Jz / Jcal**2
    A = K * np.sqrt(max(Jcal**2 - Jz**2, 0.0)) / Jcal**2
    xi = xi0 + sign * A * np.cos(Jcal * (gamma - gamma0))
    xi = np.clip(xi, -1.0, 1.0)
    return np.arccos(xi), xi0, A, Jcal, Jz, D


# ========================================================================
# FIGURA 1: Theta(theta) y Xi(xi)
# ========================================================================
def figura_1(K, q, Q, J):
    Jcal, Jz, D = derived(K, q, Q, J)
    xi0 = -q * Q * Jz / Jcal**2
    A = K * np.sqrt(max(Jcal**2 - Jz**2, 0.0)) / Jcal**2
    xi_plus, xi_minus = xi0 + A, xi0 - A

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))

    # Panel izquierdo: Theta(theta)
    theta = np.linspace(0.02, np.pi - 0.02, 2000)
    Th = Theta_of_theta(theta, K, q, Q, J)
    ax = axes[0]
    ax.plot(np.degrees(theta), Th, color="#1f5fa8", lw=1.8)
    ax.axhline(0, color="k", lw=0.8)
    theta1, theta2 = np.arccos(xi_plus), np.arccos(xi_minus)
    for th, lbl in [(theta1, r"$\theta_1$"), (theta2, r"$\theta_2$")]:
        ax.axvline(np.degrees(th), color="#c0392b", ls="--", lw=1.1)
        ax.plot(np.degrees(th), 0, "o", color="#c0392b", ms=6, zorder=5)
    ax.set_xlabel(r"$\theta$ (grados)")
    ax.set_ylabel(r"$\Theta(\theta)$")
    ax.set_title(r"Potencial angular $\Theta(\theta)$")

    # Panel derecho: Xi(xi)
    xi = np.linspace(-1, 1, 2000)
    Xi = Xi_of_xi(xi, K, q, Q, J)
    ax = axes[1]
    ax.plot(xi, Xi, color="#1f8a4c", lw=1.8)
    ax.axhline(0, color="k", lw=0.8)
    for xr, lbl in [(xi_plus, r"$\xi_+$"), (xi_minus, r"$\xi_-$")]:
        ax.axvline(xr, color="#c0392b", ls="--", lw=1.1)
        ax.plot(xr, 0, "o", color="#c0392b", ms=6, zorder=5)
    ax.set_xlabel(r"$\xi=\cos\theta$")
    ax.set_ylabel(r"$\Xi(\xi)=(1-\xi^2)\Theta(\theta)$")
    ax.set_title(r"Polinomio cuadr\'atico $\Xi(\xi)$")

    fig.suptitle(
        rf"$K={K},\ q={q},\ Q={Q},\ J={J}$"
        rf"$\ \Rightarrow\ \mathcal{{J}}={Jcal:.4f},\ \mathcal{{J}}_z={Jz:.4f},\ D={D:.4f}$",
        fontsize=10,
    )
    fig.savefig(OUTDIR + "fig_Theta_Xi.png", dpi=170)
    plt.close(fig)
    print("fig_Theta_Xi.png OK  (xi_-, xi_+) =", (xi_minus, xi_plus))


# ========================================================================
# FIGURA 2: theta(gamma) forma cerrada vs. integracion numerica de la ODE
# ========================================================================
def figura_2(K, q, Q, J):
    Jcal, Jz, D = derived(K, q, Q, J)
    xi0 = -q * Q * Jz / Jcal**2
    A = K * np.sqrt(max(Jcal**2 - Jz**2, 0.0)) / Jcal**2

    gamma_max = 2.2 * (2 * np.pi / Jcal)
    gamma = np.linspace(0.0, gamma_max, 900)
    theta_closed, *_ = closed_form_theta(gamma, K, q, Q, J)

    # Integracion numerica INDEPENDIENTE: xi'' = -Jcal^2 xi - qQJz,
    # con condicion inicial en el punto de retorno xi(0)=xi0+A, xi'(0)=0
    # (NO se usa la forma cerrada para construir la ODE ni las C.I.).
    def rhs(g, y):
        xi, xip = y
        return [xip, -Jcal**2 * xi - q * Q * Jz]

    y0 = [xi0 + A, 0.0]
    sol = solve_ivp(
        rhs, [0.0, gamma_max], y0, method="DOP853",
        t_eval=gamma, rtol=1e-11, atol=1e-13,
    )
    xi_num = np.clip(sol.y[0], -1.0, 1.0)
    theta_num = np.arccos(xi_num)

    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    ax.plot(gamma, np.degrees(theta_closed), color="#1f5fa8", lw=2.2,
            label=r"forma cerrada $\theta(\gamma)=\arccos[\xi_0+\mathcal{A}\cos(\mathcal{J}(\gamma-\gamma_0))]$")
    ax.plot(gamma[::22], np.degrees(theta_num[::22]), "o", ms=4.5,
            color="#c0392b", mfc="none", mew=1.3,
            label=r"integraci\'on num\'erica de $\xi''=-\mathcal{J}^2\xi-qQ\mathcal{J}_z$")
    ax.set_xlabel(r"$\gamma$ (tiempo de Mino)")
    ax.set_ylabel(r"$\theta$ (grados)")
    ax.set_title(rf"$K={K},\ q={q},\ Q={Q},\ J={J}$   ($\omega_\theta=2\pi/\mathcal{{J}}={2*np.pi/Jcal:.4f}$)")
    ax.legend(fontsize=9, loc="upper right")
    fig.savefig(OUTDIR + "fig_theta_gamma.png", dpi=170)
    plt.close(fig)

    err = np.max(np.abs(theta_closed - theta_num))
    print(f"fig_theta_gamma.png OK  |error max forma cerrada vs numerica| = {err:.3e} rad")


# ========================================================================
# FIGURA 3: barrido en q (con K=J fijos) -- amplitud A -> 0 cuando q -> 0
# ========================================================================
def figura_3(K, Q):
    J = K  # alineacion especial: en q=0 la orbita es ecuatorial exacta
    qs = np.linspace(0.0, 1.4, 400)
    As = np.zeros_like(qs)
    xi0s = np.zeros_like(qs)
    for i, q in enumerate(qs):
        Jcal, Jz, D = derived(K, q, Q, J)
        As[i] = K * np.sqrt(max(Jcal**2 - Jz**2, 0.0)) / Jcal**2
        xi0s[i] = -q * Q * Jz / Jcal**2

    fig, ax = plt.subplots(figsize=(7, 4.6))
    ax.plot(qs, As, color="#1f5fa8", lw=2.0, label=r"amplitud $\mathcal{A}(q)$")
    ax.plot(qs, np.abs(xi0s), color="#8e44ad", lw=2.0, ls="--",
            label=r"centro $|\xi_0(q)|$")
    ax.axvline(0, color="k", lw=0.8)
    ax.plot(0, 0, "o", color="#c0392b", ms=7, zorder=5)
    ax.annotate(r"$q\to0:\ \mathcal{A},\xi_0\to0\Rightarrow\theta\equiv\pi/2$",
                xy=(0, 0), xytext=(0.25, 0.55*max(As)),
                fontsize=9.5, arrowprops=dict(arrowstyle="->", color="gray"))
    ax.set_xlabel(r"$q$ (carga espec\'ifica)")
    ax.set_ylabel(r"amplitud / centro de $\xi(\gamma)$")
    ax.set_title(rf"Barrido en $q$ con $K=J={K}$ fijos, $Q={Q}$")
    ax.legend(fontsize=9.5)
    fig.savefig(OUTDIR + "fig_barrido_q.png", dpi=170)
    plt.close(fig)
    print("fig_barrido_q.png OK")


# ========================================================================
# FIGURA 4: raiz doble D=0 -- orbita esferica, theta(gamma) = theta_c = const.
# ========================================================================
def figura_4(K, q, Q):
    Jcal, _, _ = derived(K, q, Q, 0.0)  # Jcal no depende de J
    J = q * Q + Jcal                    # fuerza Jz = Jcal  =>  D = 0
    Jcal, Jz, D = derived(K, q, Q, J)
    theta_c = np.arccos(-q * Q / Jcal)

    gamma_max = 2.2 * (2 * np.pi / Jcal)
    gamma = np.linspace(0.0, gamma_max, 600)
    theta_closed, xi0, A, *_ = closed_form_theta(gamma, K, q, Q, J)

    def rhs(g, y):
        xi, xip = y
        return [xip, -Jcal**2 * xi - q * Q * Jz]

    y0 = [np.cos(theta_c), 0.0]
    sol = solve_ivp(rhs, [0.0, gamma_max], y0, method="DOP853",
                     t_eval=gamma, rtol=1e-11, atol=1e-13)
    theta_num = np.arccos(np.clip(sol.y[0], -1, 1))

    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    ax.plot(gamma, np.degrees(theta_closed), color="#1f5fa8", lw=2.4,
            label=r"forma cerrada ($\mathcal{A}=0$)")
    ax.plot(gamma[::20], np.degrees(theta_num[::20]), "o", ms=4.5,
            color="#c0392b", mfc="none", mew=1.3, label=r"integraci\'on num\'erica")
    ax.axhline(np.degrees(theta_c), color="gray", ls=":", lw=1.2,
               label=rf"$\theta_c={np.degrees(theta_c):.3f}^\circ$ (Fase 4)")
    ax.set_ylim(np.degrees(theta_c) - 5, np.degrees(theta_c) + 5)
    ax.set_xlabel(r"$\gamma$ (tiempo de Mino)")
    ax.set_ylabel(r"$\theta$ (grados)")
    ax.set_title(rf"Ra\'iz doble $D=0$: $K={K},\ q={q},\ Q={Q},\ J={J:.4f}$ (\'orbita esf\'erica)")
    ax.legend(fontsize=9.5)
    fig.savefig(OUTDIR + "fig_raiz_doble.png", dpi=170)
    plt.close(fig)
    print(f"fig_raiz_doble.png OK  D={D:.3e}  theta_c={np.degrees(theta_c):.4f} deg  "
          f"max|theta_num-theta_c|={np.degrees(np.max(np.abs(theta_num-theta_c))):.3e} deg")


if __name__ == "__main__":
    K, q, Q, J = 2.2, 0.6, 0.5, 1.4
    figura_1(K, q, Q, J)
    figura_2(K, q, Q, J)
    figura_3(K=1.8, Q=0.5)
    figura_4(K=2.2, q=0.6, Q=0.5)
    print("Listo.")
