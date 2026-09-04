#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura (b): r(lambda) para los 4 regimenes de orbita radial (comparando E
con E_U(K)), integrando la ecuacion de 2do orden r''=P5'(r)/2 (patron
robusto ya validado en el proyecto, evita r'=+-sqrt(P5(r)) cerca de los
turning points). Rango largo en lambda en cada panel para mostrar varios
ciclos u oscilaciones prolongadas cerca de la barrera, segun pidio el
usuario.

  (a) Rebote/ligada  (E<E_U, rama interior): periodica entre las dos
      raices menores de P5, atravesando r_+.
  (b) Dispersion/flyby (E<E_U, rama exterior): viene de r->infinito
      (aqui, hasta 0.97 r_++, limite fisico de la zona III con
      quintaesencia), rebota en el unico punto de retorno de esa rama,
      vuelve a alejarse.
  (c) Marginal/critica (E=E_U): las raices colisionan en r_U; se muestran
      las dos ramas asintoticas (acercandose desde afuera y desde adentro)
      con E muy cercano a E_U (truco estandar del proyecto) para verlas
      en tiempo finito con varias "vueltas" de espera cerca de r_U.
  (d) Captura: P5(r)>0 en toda la Zona III, cruce monotono r_+ -> r_++.
"""
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import matplotlib as mpl
import sys, os
sys.path.insert(0, ".")
from orbitas_generales_common import (M, Q, gam, Qe, Qm, m, q, K, J,
                                       r_minus, r_plus, r_pp, P5, P5p,
                                       real_roots, R_U, E_U, setup_fonts)

setup_fonts()
mpl.rcParams.update({"font.size": 11.6, "figure.dpi": 150, "font.family": "EB Garamond"})


def integrate_case(E, r0, rdot0, lam_max, event=None, max_step=0.01):
    def rhs(lam, y):
        return [y[1], 0.5*P5p(y[0], E)]
    kw = {}
    if event is not None:
        kw["events"] = event
    sol = solve_ivp(rhs, [0, lam_max], [r0, rdot0], max_step=max_step, rtol=1e-12,
                     atol=1e-14, dense_output=True, **kw)
    t_end = sol.t_events[0][0] if (event is not None and len(sol.t_events[0])) else sol.t[-1]
    lam = np.linspace(0, t_end, 6000)
    y = sol.sol(lam)
    return lam, y[0], y[1]


fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.2))

# ---------------- (a) rebote/ligada: E<E_U, rama interior -----------------
E_a = 0.80
roots_a = real_roots(E_a)
r_lo_a, r_hi_a = roots_a[0], roots_a[1]
lam_a, r_a, rdot_a = integrate_case(E_a, r_lo_a, 0.0, 40.0)
diff_a = np.max(np.abs(rdot_a**2 - P5(r_a, E_a)))
print(f"(a) rebote: E={E_a}, raices interiores=[{r_lo_a:.4f},{r_hi_a:.4f}], "
      f"verificacion max|rdot^2-P5|={diff_a:.2e}")
ax = axes[0, 0]
ax.plot(lam_a, r_a, color="#1f77b4", lw=1.3)
ax.axhline(r_plus, color="0.55", lw=0.8, ls=":")
ax.text(lam_a[-1]*0.02, r_plus, r"$r_+$", color="0.4", fontsize=9.5, va="bottom")
ax.set_title(rf"(a) Rebote/ligada — $E={E_a}<E_U={E_U:.4f}$" "\n"
             rf"oscila entre $r={r_lo_a:.3f}$ y $r={r_hi_a:.3f}$, cruza $r_+$", fontsize=11.6)
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$r(\lambda)$")

# ---------------- (b) dispersion/flyby: E<E_U, rama exterior --------------
r_ret_b = roots_a[2]  # unico punto de retorno de la rama exterior
r_far = 0.97*r_pp
lam_half, r_half, _ = integrate_case(E_a, r_ret_b, 0.0, 60.0,
                                      event=(lambda lam, y: y[0]-r_far), max_step=0.01)
# reconstruir ambas mitades (viene de r_far, rebota en r_ret_b, vuelve a r_far)
lam_b = np.concatenate([-lam_half[::-1], lam_half[1:]])
r_b = np.concatenate([r_half[::-1], r_half[1:]])
diff_b = np.max(np.abs(np.gradient(r_b, lam_b)**2 - P5(r_b, E_a)))
print(f"(b) dispersion: E={E_a}, punto de retorno e1={r_ret_b:.4f}, "
      f"r hasta {r_far:.3f} (0.97 r_++)")
ax = axes[0, 1]
ax.plot(lam_b, r_b, color="#9467bd", lw=1.3)
ax.axhline(r_pp, color="0.55", lw=0.8, ls="-.")
ax.text(lam_b[0]*0.9, r_pp, r"$r_{++}$", color="0.4", fontsize=9.5, va="top")
ax.set_title(rf"(b) Dispersión/flyby — $E={E_a}<E_U$, rama exterior" "\n"
             rf"único punto de retorno $e_1={r_ret_b:.3f}$, vuelve hacia $r_{{++}}$",
             fontsize=11.6)
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$r(\lambda)$")

# ---------------- (c) marginal/critica: E=E_U (aprox.) ---------------------
# Truco estandar del proyecto (ya usado en gen_capitulo6_graficos.py / figuras
# OFK-OSK): tomar E MUY cercano a E_U (por debajo) para que las dos raices que
# colisionarian exactamente en r_U con E=E_U queden separadas por un margen
# minusculo -- el tiempo de permanencia (dwell time) cerca de r_U diverge
# logaritmicamente al achicar ese margen, dando varias "vueltas" de espera
# antes de que la trayectoria se aleje, sin necesidad de alcanzar r_U en
# tiempo lambda infinito.
eps = 1e-9
E_c = E_U*(1-eps)
roots_c = real_roots(E_c)
close = roots_c[roots_c > r_plus]
r_in_c, r_out_c = close[0], close[1]  # las dos raices casi-degeneradas junto a r_U
print(f"(c) marginal: E_U={E_U:.9f}, E={E_c:.9f} (E_U(1-1e-9)), raices cercanas a r_U: "
      f"{r_in_c:.7f}, {r_out_c:.7f}")

# rama ligada (analogo interior, "desde adentro"): arranca en el turning
# point r_in_c (rdot=0) y cae hacia la region interior, con una demora
# (dwell time) muy larga junto a r_in_c~r_U antes de alejarse -- se recorta
# un solo semiperiodo para que esa demora se vea claramente en la escala.
lam_c, r_c, _ = integrate_case(E_c, r_in_c, 0.0, 25.0, max_step=0.002)
diff_c = np.max(np.abs(np.gradient(r_c, lam_c)**2 - P5(r_c, E_c)))
print(f"    verificacion max|rdot^2-P5| (marginal) = {diff_c:.2e}")
ax = axes[1, 0]
ax.plot(lam_c, r_c, color="#d62728", lw=1.2)
ax.axhline(R_U, color="0.4", lw=0.9, ls="--")
ax.text(lam_c[-1]*0.03, R_U, r"$r_U$", color="0.3", fontsize=9.5, va="bottom")
ax.set_title(rf"(c) Marginal/crítica — $E=E_U(1-10^{{-9}})\approx E_U={E_U:.4f}$" "\n"
             r"demora (dwell) prolongada junto a $r_U$ antes de alejarse",
             fontsize=11.6)
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$r(\lambda)$")

# ---------------- (d) captura: E>E_U ---------------------------------------
E_d = 0.96
r0_d = r_plus*1.0005
rdot0_d = np.sqrt(P5(r0_d, E_d))
lam_d, r_d, rdot_d = integrate_case(E_d, r0_d, rdot0_d, 200.0,
                                     event=(lambda lam, y: y[0]-r_pp*0.999))
diff_d = np.max(np.abs(rdot_d**2 - P5(r_d, E_d)))
print(f"(d) captura: E={E_d}>E_U, cruza monotonamente r_+ -> r_++, "
      f"verificacion max|rdot^2-P5|={diff_d:.2e}")
ax = axes[1, 1]
ax.plot(lam_d, r_d, color="#2ca02c", lw=1.3)
ax.axhline(r_plus, color="0.55", lw=0.8, ls=":")
ax.axhline(r_pp, color="0.55", lw=0.8, ls="-.")
ax.text(lam_d[-1]*0.02, r_plus, r"$r_+$", color="0.4", fontsize=9.5, va="bottom")
ax.text(lam_d[-1]*0.02, r_pp, r"$r_{++}$", color="0.4", fontsize=9.5, va="top")
ax.set_title(rf"(d) Captura — $E={E_d}>E_U={E_U:.4f}$" "\n"
             r"$\mathcal{P}_5(r)>0$ en toda la Zona III: cruce monótono", fontsize=11.6)
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$r(\lambda)$")

fig.suptitle(
    r"Los cuatro regímenes de $r(\lambda)$ según $E$ vs. $E_U(K)$"
    "\n" rf"($M={M},Q={Q},\gamma={gam},m={m},q={q},K={K:.0f}$; $r_+={r_plus:.4f}$, "
    rf"$r_{{++}}={r_pp:.4f}$)", fontsize=13.6, y=1.01)
fig.tight_layout(rect=[0, 0, 1, 0.955])

out_png = "/home/claude/tesina/plots/orbitas_generales_4regimenes_r_lambda.png"
out_pdf = "/home/claude/tesina/plots/orbitas_generales_4regimenes_r_lambda.pdf"
os.makedirs("/home/claude/tesina/plots", exist_ok=True)
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
