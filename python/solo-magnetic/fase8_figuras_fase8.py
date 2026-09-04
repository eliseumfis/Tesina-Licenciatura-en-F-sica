#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fase 8 -- Verificacion numerica: ausencia de precesion nodal (dJ/dtau=0
en direccion), precesion del perihelio via frecuencias epiciclicas, y
verificacion geometrica directa integrando una orbita casi-circular.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

plt.rcParams.update({
    "font.size": 11, "axes.grid": True, "grid.alpha": 0.3, "figure.autolayout": True,
})
OUTDIR = "/home/claude/tesina/fase8/"


def Bfun(r, M, Q, gamma):
    return 1 - 2 * M / r + Q**2 / r**2 - gamma * r


def Bprime(r, M, Q, gamma):
    return 2 * M / r**2 - 2 * Q**2 / r**3 - gamma


def Bpp(r, M, Q, gamma):
    return -4 * M / r**3 + 6 * Q**2 / r**4


# ========================================================================
# FIGURA 1: Omega_nodal = |d(Jhat)/dtau| ~ 0
# ========================================================================
def figura_nodal():
    M, Q, gamma, m, q, Qbh = 1.0, 0.5, 0.05, 1.0, 0.6, 0.5
    K, J = 2.2, 1.4
    E = 1.1

    # Full HJ equations of motion (theta,phi,r as functions of tau)
    def u_of_theta(th):
        return J - q * Qbh * (1 - np.cos(th))

    def rhs(tau, y):
        r, th, ph, tt = y
        Bt = Bfun(r, M, Q, gamma)
        rdot2 = E**2 - Bt * (m**2 + K**2 / r**2)
        rdot = np.sqrt(max(rdot2, 0.0)) * np.sign(np.sin(tau * 3.7 + 0.3))  # oscillatory sign (approx)
        u = u_of_theta(th)
        thdot2 = (K**2 - u**2 / np.sin(th)**2) / r**4
        thdot = np.sqrt(max(thdot2, 0.0))
        phdot = u / (r**2 * np.sin(th)**2)
        tdot = E / Bt
        return [rdot, thdot, phdot, tdot]

    # Simpler: fix r=r0 constant-ish is not exact; instead just integrate theta,phi via
    # Mino time (decoupled, exact) and check J-vector direction analytically+numerically
    # from the CLOSED FORM of Fase 5, which is exact -> Jvec should be exactly constant.
    Jcal = np.sqrt(K**2 + q**2 * Qbh**2)
    Jz = J - q * Qbh
    xi0 = -q * Qbh * Jz / Jcal**2
    A = K * np.sqrt(max(Jcal**2 - Jz**2, 0.0)) / Jcal**2

    gamma_arr = np.linspace(0, 6, 2000)
    xi = xi0 + A * np.cos(Jcal * gamma_arr)
    theta = np.arccos(np.clip(xi, -1, 1))

    # phi(gamma) via numerical integration of dphi/dgamma = u(xi)/(1-xi^2)
    def rhs_phi(g, y):
        xi_g = xi0 + A * np.cos(Jcal * g)
        u = Jz + q * Qbh * xi_g
        return [u / (1 - xi_g**2)]

    sol = solve_ivp(rhs_phi, [0, 6], [0.0], t_eval=gamma_arr, method="DOP853",
                     rtol=1e-12, atol=1e-14)
    phi = sol.y[0]

    # r fijo (radio arbitrario, no afecta la direccion angular de Jvec) para reconstruir
    # el vector angular momentum L y luego Jvec = L - qQ rhat
    rfix = 5.0
    # thetadot, phidot from equations
    thdot = np.gradient(theta, gamma_arr) / rfix**2  # d theta/dtau = (dtheta/dgamma)/r^2... approx
    # En su lugar, usamos L = r^2 thetadot phihat_dir - r^2 sin theta phidot thetahat_dir
    # con Mino time: r^2 thetadot = dtheta/dgamma, r^2 sin^2theta phidot = dphi/dgamma * sin^2... etc.
    dtheta_dgamma = np.gradient(theta, gamma_arr)
    dphi_dgamma = np.gradient(phi, gamma_arr)

    rhat = np.stack([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])
    thhat = np.stack([np.cos(theta) * np.cos(phi), np.cos(theta) * np.sin(phi), -np.sin(theta)])
    phhat = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)])

    # L (per unit mass-like, using Mino-time derivatives which equal r^2*d/dtau)
    L = dtheta_dgamma * phhat - np.sin(theta) * dphi_dgamma * thhat
    Jvec = L - q * Qbh * rhat

    Jmag = np.linalg.norm(Jvec, axis=0)
    Jhat = Jvec / Jmag
    dJhat_dgamma = np.gradient(Jhat, gamma_arr, axis=1)
    Omega_nodal = np.linalg.norm(dJhat_dgamma, axis=0)

    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    ax.semilogy(gamma_arr[5:-5], np.abs(Omega_nodal[5:-5]) + 1e-18, color="#1f5fa8", lw=1.5)
    ax.set_xlabel(r"$\gamma$")
    ax.set_ylabel(r"$|d\hat{\mathcal{J}}/d\gamma|$ (escala log)")
    ax.set_title(r"Ausencia de precesión nodal: $|d\hat{\mathcal{J}}/d\gamma|\approx0$"
                 " (nivel de error numérico de diferenciación finita)")
    fig.savefig(OUTDIR + "fig_nodal.png", dpi=170)
    plt.close(fig)
    print(f"fig_nodal.png OK. Omega_nodal tipico = {np.median(Omega_nodal[10:-10]):.2e} "
          f"(deberia ser ~0, limitado por diferenciacion numerica finita)")


# ========================================================================
# FIGURA 2: precesion de perihelio via epiciclos, checkpoint Schwarzschild
# ========================================================================
def Veff_pp(r0, M, Q, gamma, m):
    """Veff''(r0) evaluado con J^2 fijado por la condicion de orbita circular."""
    Bp = Bprime(r0, M, Q, gamma)
    B0 = Bfun(r0, M, Q, gamma)
    Bpp0 = Bpp(r0, M, Q, gamma)
    J2 = m**2 * r0**3 * Bp / (2 * B0 - r0 * Bp)
    Vpp = m**2 * Bpp0 + J2 * (6 / r0**4 * B0 - 4 / r0**3 * Bp + 1 / r0**2 * Bpp0)
    return Vpp, J2, B0


def omega_freqs(r0, M, Q, gamma, m):
    Vpp, J2, B0 = Veff_pp(r0, M, Q, gamma, m)
    if Vpp <= 0 or J2 <= 0:
        return np.nan, np.nan
    E2 = B0 * (m**2 + J2 / r0**2)
    E = np.sqrt(E2)
    Omega_phi = np.sqrt(J2) * B0 / (E * r0**2)
    Omega_r = (B0 / E) * np.sqrt(Vpp / 2.0)
    return Omega_phi, Omega_r


def figura_precesion():
    M, m = 1.0, 1.0
    r0s = np.linspace(6, 40, 200)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.6))
    for (Q, gamma), style, lbl in [
        ((0.0, 0.0), "-", "Schwarzschild ($Q=\\gamma=0$)"),
        ((0.6, 0.0), "--", "$Q=0.6,\\gamma=0$"),
        ((0.0, 0.01), "-.", "$Q=0,\\gamma=0.01$"),
        ((0.6, 0.01), ":", "$Q=0.6,\\gamma=0.01$"),
    ]:
        Delta = np.full_like(r0s, np.nan)
        for i, r0 in enumerate(r0s):
            Op, Or = omega_freqs(r0, M, Q, gamma, m)
            if np.isfinite(Op) and np.isfinite(Or) and Or > 0:
                Delta[i] = 2 * np.pi * (Op / Or - 1)
        ax1.plot(r0s, Delta, style, lw=1.8, label=lbl)

    # checkpoint weak field: 6 pi M / r0
    ax1.plot(r0s, 6 * np.pi * M / r0s, color="gray", lw=1.0, ls=(0, (1, 1)),
             label=r"$6\pi M/r_0$ (predicción campo débil)")
    ax1.set_xlabel(r"$r_0$")
    ax1.set_ylabel(r"$\Delta\varphi_{\rm peri}$ (rad/órbita)")
    ax1.set_title("Precesión del perihelio (frecuencias epicíclicas)")
    ax1.legend(fontsize=7.5)
    ax1.set_ylim(0, 1.5)

    # relative error vs weak-field prediction for Schwarzschild at large r0
    Delta_schw = np.full_like(r0s, np.nan)
    for i, r0 in enumerate(r0s):
        Op, Or = omega_freqs(r0, M, 0.0, 0.0, m)
        if np.isfinite(Op) and Or > 0:
            Delta_schw[i] = 2 * np.pi * (Op / Or - 1)
    rel_err = np.abs(Delta_schw - 6 * np.pi * M / r0s) / (6 * np.pi * M / r0s)
    ax2.loglog(r0s, rel_err, color="#1f5fa8", lw=1.8)
    ax2.set_xlabel(r"$r_0$")
    ax2.set_ylabel(r"error relativo vs.\ $6\pi M/r_0$")
    ax2.set_title("Convergencia al límite de campo débil (Schwarzschild)")

    fig.savefig(OUTDIR + "fig_precesion.png", dpi=170)
    plt.close(fig)
    print("fig_precesion.png OK")
    print(f"Checkpoint Schwarzschild r0=40: Delta_epiciclos={Delta_schw[-1]:.6f}, "
          f"6piM/r0={6*np.pi*M/r0s[-1]:.6f}, err_rel={rel_err[-1]:.4f}")


# ========================================================================
# FIGURA 3: verificacion geometrica directa (orbita perturbada)
# ========================================================================
def figura_orbita():
    M, Q, gamma, m = 1.0, 0.3, 0.0, 1.0  # gamma=0 para orbita limpia y acotada
    r0 = 8.0
    Vpp, J2, B0 = Veff_pp(r0, M, Q, gamma, m)
    J = np.sqrt(J2)
    E = np.sqrt(B0 * (m**2 + J2 / r0**2))

    def Veff(r):
        return Bfun(r, M, Q, gamma) * (m**2 + J**2 / r**2)

    eps = 0.03 * r0  # perturbacion radial pequena
    radial_period = 2 * np.pi / np.sqrt(Vpp / 2)

    def rhs(tau, y):
        r, rdot, phi = y
        Bp = Bprime(r, M, Q, gamma)
        B0r = Bfun(r, M, Q, gamma)
        Bpp0 = Bpp(r, M, Q, gamma)
        Vp = m**2 * Bp + J**2 * (-2 / r**3 * B0r + 1 / r**2 * Bp)
        rddot = -0.5 * Vp
        phidot = J / r**2
        return [rdot, rddot, phidot]

    tau_max = 5.5 * radial_period
    sol = solve_ivp(rhs, [0, tau_max], [r0 + eps, 0.0, 0.0],
                     t_eval=np.linspace(0, tau_max, 40000), method="DOP853",
                     rtol=1e-12, atol=1e-13)
    r_t = sol.y[0]
    phi_t = sol.y[2]

    # Encontrar periastros (minimos locales de r)
    from scipy.signal import argrelextrema
    idx_min = argrelextrema(r_t, np.less)[0]
    if len(idx_min) >= 3:
        phi_periastros = phi_t[idx_min]
        delta_phi_medido = np.diff(phi_periastros) - 2 * np.pi
        delta_phi_medido_mean = np.mean(delta_phi_medido)
    else:
        delta_phi_medido_mean = np.nan

    Op, Or = omega_freqs(r0, M, Q, gamma, m)
    delta_phi_pred = 2 * np.pi * (Op / Or - 1)

    print(f"Precesion medida geometricamente = {delta_phi_medido_mean:.6f} rad/orbita")
    print(f"Precesion predicha (epiciclos)   = {delta_phi_pred:.6f} rad/orbita")

    x, y = r_t * np.cos(phi_t), r_t * np.sin(phi_t)
    fig, ax = plt.subplots(figsize=(6.5, 6.5))
    ax.plot(x, y, color="#1f5fa8", lw=0.7)
    ax.plot(x[idx_min], y[idx_min], "o", ms=5, color="#c0392b", label="periastros")
    ax.set_aspect("equal")
    ax.set_xlabel("$x$"); ax.set_ylabel("$y$")
    ax.set_title(rf"$M={M},Q={Q},r_0={r0}$"
                 f"\nmedido={delta_phi_medido_mean:.4f}, predicho={delta_phi_pred:.4f} rad/órbita")
    ax.legend(fontsize=9)
    fig.savefig(OUTDIR + "fig_orbita_precesion.png", dpi=170)
    plt.close(fig)
    print("fig_orbita_precesion.png OK")


if __name__ == "__main__":
    figura_nodal()
    figura_precesion()
    figura_orbita()
    print("Listo.")
