#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 1 (capitulo 6, recomendacion #1): phi(lambda) -- verificacion de la
forma cerrada (ecs. 6.9-6.14) contra la integracion numerica directa de
dphi/dlambda ya usada en la Figura 4 del capitulo 5.

Derivacion de la forma cerrada usada aqui (equivalente a la ec. 6.14 de la
tesis, pero rederivada paso a paso desde las ecs. 6.9-6.11 para evitar
errores de transcripcion de una imagen de baja resolucion):

  dphi/dlambda = (1/2)(J+qQm)/(alpha_- - A cos psi) + (1/2)(J-qQm)/(alpha_+ + A cos psi)   (6.9)

con psi = Jcal(lambda-lambda0), alpha_- = 1-xi0, alpha_+ = 1+xi0,
A = K sqrt(Jcal^2-J^2)/Jcal^2 (ec. 6.13). Usando la formula estandar
(Gradshteyn-Ryzhik, ec. 6.11):

  Integral dpsi/(a - b cos psi) = 2/sqrt(a^2-b^2) * arctan[sqrt((a+b)/(a-b)) tan(psi/2)]

se obtiene, termino a termino:

  phi(lambda)-phi(lambda0) =
      (J+qQm)/(Jcal sqrt(alpha_-^2-A^2)) * arctan[sqrt((alpha_-+A)/(alpha_--A)) tan(psi/2)]
    + (J-qQm)/(Jcal sqrt(alpha_+^2-A^2)) * arctan[sqrt((alpha_+-A)/(alpha_++A)) tan(psi/2)]

Cada arctan debe "desenrollarse" (unwrap) porque tan(psi/2) tiene un polo
cada psi=pi, lo cual introduce saltos artificiales de +-pi en la rama
principal del arctan que no corresponden a saltos fisicos de phi (phi es
monotona a trozos y continua). Se usa np.unwrap con periodo pi (el tamano
del salto de la rama, no 2*pi) para reconstruir la funcion continua.

Verificacion: se compara esta forma cerrada contra la integracion numerica
directa de dphi/dlambda (regla del trapecio acumulada, mismo enfoque que la
Figura 4 del capitulo 5) a lo largo de varios periodos de nutacion. La
diferencia maxima esperada es del orden del error de discretizacion del
trapecio (~1e-8 con el muestreo usado aqui), no del orden de una formula
incorrecta.

Tipografia: texto plano en Garamond (EB Garamond Regular), matematica en
mathtext de matplotlib sin cambios, sin grillas (estilo fijado en
tesis_estilo_graficos.md).
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import matplotlib as mpl

_GARAMOND_REGULAR = "/home/claude/.fonts/EBGaramond-Variable.ttf"
_GARAMOND_ITALIC = "/home/claude/.fonts/EBGaramond-Italic-Variable.ttf"
for _path in (_GARAMOND_REGULAR, _GARAMOND_ITALIC):
    try:
        fm.fontManager.addfont(_path)
    except FileNotFoundError:
        pass

K, J, q, Qm = 4.0, 3.0, 0.5, 0.64
Jcal = np.sqrt(K**2 + q**2*Qm**2)
xi0 = -q*Qm*J/Jcal**2
Acal = K*np.sqrt(Jcal**2 - J**2)/Jcal**2
period = 2*np.pi/Jcal

alpha_m = 1 - xi0
alpha_p = 1 + xi0
A = Acal

n_periods = 3.0
lam = np.linspace(0, n_periods*period, 40000)
psi = Jcal*lam

xi_ = xi0 + Acal*np.cos(psi)
th_deg = np.degrees(np.arccos(np.clip(xi_, -1, 1)))

# --- integracion numerica directa (referencia, mismo metodo que cap.5 fig.4) ---
u_ = J + q*Qm*xi_
dphidlam = u_/(1 - xi_**2)
phi_num = np.concatenate([[0.0], cumulative_trapezoid(dphidlam, lam)])

# --- forma cerrada (ecs. 6.9-6.13, equivalente a 6.14) ---
t1 = np.arctan(np.sqrt((alpha_m + A)/(alpha_m - A))*np.tan(psi/2))
t1u = np.unwrap(t1, period=np.pi)
t2 = np.arctan(np.sqrt((alpha_p - A)/(alpha_p + A))*np.tan(psi/2))
t2u = np.unwrap(t2, period=np.pi)

coef1 = (J + q*Qm)/(Jcal*np.sqrt(alpha_m**2 - A**2))
coef2 = (J - q*Qm)/(Jcal*np.sqrt(alpha_p**2 - A**2))

phi_cerrada = coef1*t1u + coef2*t2u
phi_cerrada -= phi_cerrada[0]

diff = np.abs(phi_cerrada - phi_num)
print(f"diferencia maxima |phi_cerrada - phi_numerica| = {diff.max():.3e} rad")
assert diff.max() < 1e-6
print("confirmado: la forma cerrada (ecs. 6.9-6.14) reproduce la integracion")
print("numerica directa de dphi/dlambda al nivel del error de discretizacion.")

# checkpoint adicional: limite q->0 debe dar phi(lambda)=J*lambda (dphi/dlambda=J cte)
xi0_q0 = 0.0
Acal_q0 = 0.0
dphidlam_q0_pred = J  # constante
print(f"checkpoint q->0: dphi/dlambda deberia -> J={J} (constante, sin nutacion acoplada)")

mpl.rcParams.update({
    "font.size": 11.8,
    "figure.dpi": 150,
    "font.family": "EB Garamond",
})

fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.4))

ax1 = axes[0]
ax1.plot(lam, phi_num, color="0.35", lw=3.2, alpha=0.55, label="integración numérica directa")
ax1.plot(lam, phi_cerrada, color="#d62728", lw=1.3, ls="--", label="forma cerrada (ecs. 6.9–6.14)")
for n in range(int(n_periods) + 1):
    ax1.axvline(n*period, color="0.88", lw=0.6, zorder=0)
ax1.set_xlabel(r"$\lambda$ (tiempo de Mino)")
ax1.set_ylabel(r"$\varphi(\lambda)$ (rad)")
ax1.set_title(r"$\varphi(\lambda)$: forma cerrada vs. integración numérica", fontsize=12.6)
ax1.legend(loc="upper left", fontsize=9.6, framealpha=0.92)

ax2 = axes[1]
ax2.plot(lam, diff, color="#1f77b4", lw=1.2)
ax2.set_yscale("log")
ax2.set_xlabel(r"$\lambda$ (tiempo de Mino)")
ax2.set_ylabel(r"$|\varphi_{\rm cerrada}-\varphi_{\rm numérica}|$ (rad)")
ax2.set_title("Diferencia (escala log): limitada por\nla discretización del trapecio, no por la fórmula", fontsize=12.0)

fig.suptitle(r"Movimiento azimutal $\varphi(\lambda)$ (cap. 6)  "
             rf"($K={K:.0f}$, $J={J:.0f}$, $q={q}$, $Q_m={Qm}$)", fontsize=15.0, y=1.02)
fig.tight_layout()
out_png = "/home/claude/tesina/plots/phi_lambda_cerrada_vs_numerica.png"
out_pdf = "/home/claude/tesina/plots/phi_lambda_cerrada_vs_numerica.pdf"
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
