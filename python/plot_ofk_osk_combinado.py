#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Analogos OFK / OSK (capitulo 7, seccion de fotones, Figuras 7.4 y 7.5)
para el caso general masivo y cargado (m!=0, K!=0), en UNA sola figura
de dos paneles (formato solicitado: titulo con resumen de parametros y
horizontes en el subtitulo, paleta viridis por energia, horizontes r_-,
r_+, r_++ dibujados y etiquetados en cada panel).

Fisica (igual que plot_ofk_osk_cofk_cosk_masivo.py, ya verificada):
  - r(lambda): a partir de P5(r;E,K)=0 (ec. 7.6-7.7) y
    dr/dlambda=sqrt(P5(r)) (ec. 7.5), invertido numericamente rama a
    rama con cuadratura adaptativa.
  - phi(lambda): ec. 6.14 corregida, dphidlam(lambda) sobre el cono de
    Poincare (independiente de r(lambda) salvo por compartir el mismo
    lambda).
  - OFK (primera especie): turning point unico e1>r_b(K), la particula
    "rebota" en e1 y regresa -- como el termino de quintaesencia hace
    B(r)<0 para r grande, el analogo de "infinito" es el horizonte de
    quintaesencia r_++, asi que la rama se corta ahi (r_max=0.97 r_++).
  - OSK (segunda especie): SOLO la mitad infalling de la rama rebote,
    desde el punto de retorno e_hi en (r_+,r_b) cayendo hacia r_+.

K=4, J=3 (parametros de referencia de toda la tesina). Cuatro energias
por panel, cada vez mas cercanas a E_b(K) (mas vueltas de espiral
segun se acercan a la barrera), coloreadas con la paleta viridis.
"""
import numpy as np
from scipy import integrate, optimize
import matplotlib.pyplot as plt
import matplotlib as mpl

# ------------------------------------------------------------------
# 1. Parametros de referencia y horizontes
# ------------------------------------------------------------------
M, Q, Qe, Qm, gam, m, q = 1.0, 0.8, 0.48, 0.64, 0.05, 1.0, 0.5
K, Jz = 4.0, 3.0
scriptJ = np.sqrt(K**2 + q**2*Qm**2)

def B(r):
    return 1 - 2*M/r + Q**2/r**2 - gam*r

def Veff(r, K):
    f = B(r)*(m**2 + K**2/r**2)
    return q*Qe/r + np.sqrt(np.maximum(f, 0.0))

horiz = np.roots([-gam, 1, -2*M, Q**2])
r_minus, r_plus, r_pp = sorted(horiz[np.abs(horiz.imag) < 1e-9].real)

def coeffs(E, K):
    a5 = m**2*gam
    a4 = E**2 - m**2
    a3 = 2*m**2*M + K**2*gam - 2*E*q*Qe
    a2 = q**2*Qe**2 - m**2*Q**2 - K**2
    a1 = 2*M*K**2
    a0 = -K**2*Q**2
    return [a5, a4, a3, a2, a1, a0]

def make_P5(E, K):
    c = coeffs(E, K)
    def P5(r):
        a5, a4, a3, a2, a1, a0 = c
        return a5*r**5 + a4*r**4 + a3*r**3 + a2*r**2 + a1*r + a0
    return P5

res = optimize.minimize_scalar(lambda r: -Veff(r, K),
                                bounds=(r_plus*1.0001, r_pp*0.9999),
                                method="bounded", options={"xatol": 1e-13})
r_b, E_b = res.x, Veff(res.x, K)
print(f"Horizontes: r-={r_minus:.6f}  r+={r_plus:.6f}  r++={r_pp:.6f}")
print(f"Barrera: r_b={r_b:.6f}  E_b={E_b:.6f}")

def invert_branch(P5, r_lo, r_hi, r0, n=700, eps_lo=1e-9, eps_hi=1e-9):
    rs = np.linspace(r_lo+eps_lo, r_hi-eps_hi, n)
    lam = np.array([integrate.quad(lambda rp: 1/np.sqrt(np.maximum(P5(rp), 1e-30)),
                                    r0, r, limit=400)[0] for r in rs])
    return lam, rs

def dphidlam(lam, lam0=0.0):
    alpha_minus = 1 + q*Qm*Jz/scriptJ**2
    A = K*np.sqrt(scriptJ**2 - Jz**2)/scriptJ**2
    xi0 = 1 - alpha_minus
    psi = scriptJ*(lam - lam0)
    x = xi0 + A*np.cos(psi)
    return 0.5*(Jz+q*Qm)/(1-x) + 0.5*(Jz-q*Qm)/(1+x)

def phi_of_lam_array(lams):
    phis = np.zeros_like(lams)
    for i in range(1, len(lams)):
        phis[i] = phis[i-1] + integrate.quad(dphidlam, lams[i-1], lams[i], limit=200)[0]
    return phis

def xy_from(lam, r):
    order = np.argsort(lam)
    lam_s, r_s = lam[order], r[order]
    phi_s = phi_of_lam_array(lam_s)
    x = r_s*np.cos(phi_s); y = r_s*np.sin(phi_s)
    return x, y

def draw_horizons(ax, r_lim):
    th = np.linspace(0, 2*np.pi, 300)
    # r_++ : horizonte de quintaesencia, circulo grande punteado-guion
    ax.plot(r_pp*np.cos(th), r_pp*np.sin(th), color="0.45", ls="-.", lw=1.1, zorder=1)
    ax.text(r_pp*0.98, 0.6, r"$r_{++}$", color="#8c1c13", fontsize=10.5, ha="left", va="bottom")
    # r_+ : horizonte de eventos exterior, guion
    ax.plot(r_plus*np.cos(th), r_plus*np.sin(th), color="0.45", ls="--", lw=1.0, zorder=1)
    ax.text(r_plus*1.05, 0.6, r"$r_+$", color="#8c1c13", fontsize=10.5, ha="left", va="bottom")
    # r_- : horizonte de Cauchy, punteado
    ax.plot(r_minus*np.cos(th), r_minus*np.sin(th), color="0.45", ls=":", lw=1.0, zorder=1)
    ax.text(-r_minus*3.2, 0.6, r"$r_-$", color="#8c1c13", fontsize=10.5, ha="right", va="bottom")
    ax.set_aspect("equal")
    ax.set_xlim(-r_lim, r_lim); ax.set_ylim(-r_lim, r_lim)
    ax.set_xlabel("x"); ax.set_ylabel("y")

mpl.rcParams.update({"font.size": 11.5, "axes.linewidth": 1.05, "figure.dpi": 150})
cmap = plt.get_cmap("viridis")

# ==================================================================
# Energias: 4 valores por panel, cada vez mas cerca de E_b (mas
# vueltas de espiral segun se acercan a la barrera)
# ==================================================================
E_list = [0.75, 0.85, 0.90, 0.908]
colors = [cmap(t) for t in np.linspace(0.05, 0.85, len(E_list))]

fig, (axL, axR) = plt.subplots(1, 2, figsize=(13.5, 7.0))
r_lim = 1.12*r_pp

# ---------------- OFK (izquierda) --------------------------------
for E, col in zip(E_list, colors):
    P5 = make_P5(E, K)
    roots = sorted(np.roots(coeffs(E, K)).real[np.abs(np.roots(coeffs(E, K)).imag) < 1e-6])
    e1 = roots[-1]
    r_max = min(e1 + 30, r_pp*0.97)
    lam_half, r_half = invert_branch(P5, e1, r_max, e1, n=700)
    lam = np.concatenate([-lam_half[::-1], lam_half])
    r = np.concatenate([r_half[::-1], r_half])
    x, y = xy_from(lam, r)
    axL.plot(x, y, color=col, lw=1.9, label=rf"$E={E:.4f}$".replace("0.", "."))
draw_horizons(axL, r_lim)
axL.set_title("OFK", fontsize=15, fontweight="bold")
axL.legend(loc="upper right", fontsize=9, framealpha=0.9)

# ---------------- OSK (derecha) -----------------------------------
for E, col in zip(E_list, colors):
    P5 = make_P5(E, K)
    roots = sorted(np.roots(coeffs(E, K)).real[np.abs(np.roots(coeffs(E, K)).imag) < 1e-6])
    e_lo, e_hi = roots[0], roots[1]
    lam, r = invert_branch(P5, e_lo, e_hi, e_hi, n=700)
    lam = -lam  # cayendo desde lambda=0 en e_hi hacia el horizonte (y mas alla, hasta e_lo)
    x, y = xy_from(lam, r)
    axR.plot(x, y, color=col, lw=1.9, label=rf"$E={E:.4f}$".replace("0.", "."))
draw_horizons(axR, r_lim)
axR.set_title("OSK", fontsize=15, fontweight="bold")
axR.legend(loc="upper right", fontsize=9, framealpha=0.9)

fig.suptitle(
    r"Órbitas de partícula cargada general ($m\neq0$, $q\neq0$ vía $K$): "
    "OFK (primera especie) y OSK (segunda especie)\n"
    rf"$M={M},\ Q={Q},\ \gamma={gam},\ m={m},\ q={q}$   "
    rf"($r_-={r_minus:.4f},\ r_+={r_plus:.4f},\ r_{{++}}={r_pp:.4f}$,  "
    rf"$K={K},\ J={Jz},\ E_b={E_b:.4f}$)",
    fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.90])

out = "/home/claude/tesina/plots/ofk_osk_combinado_K4_Jz3.png"
fig.savefig(out)
print("guardado:", out)
