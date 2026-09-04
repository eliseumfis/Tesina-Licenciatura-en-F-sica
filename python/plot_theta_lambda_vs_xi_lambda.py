#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 2 (capitulo 5, recomendacion #2): xi(lambda) es un oscilador
armonico simple exacto, mientras que theta(lambda)=arccos[xi(lambda)] es
periodico con el mismo periodo pero NO sinusoidal (ecs. 5.9-5.18).

En tiempo tipo Mino (dlambda=dtau/r^2), la ec. 5.11 completa el cuadrado
de Xi(xi) y da (ec. 5.9, 5.12-5.15):

    (dxi/dlambda)^2 = Jcal^2 [A^2-(xi-xi0)^2]

que es exactamente la ecuacion de un oscilador armonico simple en la
variable xi, de "frecuencia angular" Jcal y amplitud A. La solucion es

    xi(lambda) = xi0 + A cos(Jcal (lambda-lambda0))              (forma de ec. 5.16 en xi)
    theta(lambda) = arccos(xi(lambda))                            (ec. 5.16)

Se verifica numericamente: (a) la identidad (dxi/dlambda)^2=Xi(xi) en
varios puntos; (b) que theta(lambda) tiene exactamente el mismo periodo
que xi(lambda), omega_theta=2 pi/Jcal (ec. 5.18); (c) que, pese a tener
el mismo periodo, theta(lambda) NO es sinusoidal (su serie de Fourier
tiene armonicos superiores no despreciables), a diferencia de xi(lambda)
que es un coseno puro por construccion.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

K, J, q, Qm = 4.0, 3.0, 0.5, 0.64
Jcal = np.sqrt(K**2 + q**2*Qm**2)
xi0 = -q*Qm*J/Jcal**2
Acal = K*np.sqrt(Jcal**2 - J**2)/Jcal**2

def Xi_formula(xi):
    return -Jcal**2*xi**2 - 2*q*Qm*J*xi + (K**2 - J**2)

# --- verificacion (a): (dxi/dlambda)^2 == Xi(xi) ---
lam_chk = np.linspace(0.1, 5.3, 9)
xi_chk = xi0 + Acal*np.cos(Jcal*lam_chk)
dxidlam_chk = -Acal*Jcal*np.sin(Jcal*lam_chk)
dev_a = np.max(np.abs(dxidlam_chk**2 - Xi_formula(xi_chk)))
print(f"max |(dxi/dlam)^2 - Xi(xi)| = {dev_a:.3e}  (debe ser ~0)")
assert dev_a < 1e-9

period = 2*np.pi/Jcal  # ec. 5.18
print(f"periodo omega_theta = 2 pi/Jcal = {period:.6f}")

# --- verificacion (b): theta(lambda) tiene el mismo periodo ---
lam_probe = 0.73
xi_a = xi0 + Acal*np.cos(Jcal*lam_probe)
xi_b = xi0 + Acal*np.cos(Jcal*(lam_probe + period))
th_a, th_b = np.arccos(xi_a), np.arccos(xi_b)
print(f"theta(lambda0)={np.degrees(th_a):.8f}  theta(lambda0+periodo)={np.degrees(th_b):.8f}  (deben coincidir)")
assert np.isclose(th_a, th_b, atol=1e-10)

# --- verificacion (c): theta(lambda) no es sinusoidal (contenido armonico) ---
n_periods_fft = 8
lam_fft = np.linspace(0, n_periods_fft*period, 4096, endpoint=False)
xi_fft = xi0 + Acal*np.cos(Jcal*lam_fft)
th_fft = np.arccos(np.clip(xi_fft, -1, 1))
th_fft_centered = th_fft - th_fft.mean()
spec = np.abs(np.fft.rfft(th_fft_centered))
spec /= spec.max()
# el pico fundamental esta en el armonico n_periods_fft (una oscilacion completa
# por periodo); el siguiente armonico impar relevante (3er armonico, index
# 3*n_periods_fft) mide cuanto se aparta theta(lambda) de un coseno puro
fundamental_idx = n_periods_fft
third_harm_idx = 3*n_periods_fft
print(f"amplitud relativa del 3er armonico de theta(lambda): {spec[third_harm_idx]:.4f}  "
      f"(0 significaria sinusoidal pura; xi(lambda) da {0:.4f} por construccion)")
assert spec[third_harm_idx] > 0.01  # confirma que NO es sinusoidal pura

# ---------------------------------------------------------------
mpl.rcParams.update({"font.size": 12.2, "axes.linewidth": 1.05, "figure.dpi": 150})
fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.4))

n_periods_plot = 2.5
lam_plot = np.linspace(0, n_periods_plot*period, 3000)
xi_plot = xi0 + Acal*np.cos(Jcal*lam_plot)
th_plot_deg = np.degrees(np.arccos(np.clip(xi_plot, -1, 1)))

ax0 = axes[0]
ax0.plot(lam_plot, xi_plot, color="#1f77b4", lw=2.0)
ax0.axhline(xi0, color="0.6", lw=0.8, ls=":")
for n in range(int(n_periods_plot) + 1):
    ax0.axvline(n*period, color="0.75", lw=0.8, ls="--")
ax0.set_xlabel(r"$\lambda$ (tiempo de Mino)")
ax0.set_ylabel(r"$\xi(\lambda)=\cos\theta(\lambda)$")
ax0.set_title(r"$\xi(\lambda)=\xi_0+A\cos[\mathcal{J}(\lambda-\lambda_0)]$"
              "\n" r"oscilador armónico simple EXACTO (ec. 5.16)", fontsize=11.6)
ax0.text(0.02, 0.04, rf"$\xi_0={xi0:.4f}$, $A={Acal:.4f}$" "\n" rf"período $=2\pi/\mathcal{{J}}={period:.4f}$",
          transform=ax0.transAxes, fontsize=9.3, color="0.25", va="bottom",
          bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.75", lw=0.7, alpha=0.92))

ax1 = axes[1]
ax1.plot(lam_plot, th_plot_deg, color="#d62728", lw=2.0)
ax1.axhline(np.degrees(np.arccos(xi0)), color="0.6", lw=0.8, ls=":")
for n in range(int(n_periods_plot) + 1):
    ax1.axvline(n*period, color="0.75", lw=0.8, ls="--")
ax1.set_xlabel(r"$\lambda$ (tiempo de Mino)")
ax1.set_ylabel(r"$\theta(\lambda)$ (grados)")
ax1.set_title(r"$\theta(\lambda)=\arccos[\xi(\lambda)]$: mismo período," "\n"
              r"pero deformada (no sinusoidal) por el $\arccos$", fontsize=11.6)
ax1.text(0.02, 0.04, rf"contenido del 3er armónico: {spec[third_harm_idx]*100:.1f}%" "\n"
          r"(0% sería sinusoidal pura)",
          transform=ax1.transAxes, fontsize=9.3, color="0.25", va="bottom",
          bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.75", lw=0.7, alpha=0.92))

fig.suptitle(r"Tiempo de Mino: el movimiento polar es SHM exacto en $\xi=\cos\theta$ (ecs. 5.9-5.18)",
             fontsize=13.0, y=1.01)
fig.tight_layout()
out_png = "/home/claude/tesina/plots/theta_lambda_vs_xi_lambda.png"
out_pdf = "/home/claude/tesina/plots/theta_lambda_vs_xi_lambda.pdf"
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
