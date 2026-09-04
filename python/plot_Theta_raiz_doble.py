#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 5 (capitulo 4, recomendacion #5): Theta(theta) en el marco
alineado con J tiene una RAIZ DOBLE exactamente en theta_c.

La ecuacion 3.24 original es
    Theta(theta) = K^2 - csc^2(theta) [J + qQm cos(theta)]^2
y su version "rotada" (usando la constante propia del marco alineado
con J, que es Jcal=|J vec|=sqrt(K^2+q^2Qm^2) en vez de la J canonica)
es la MISMA formula funcional pero con J -> Jcal y K -> Jcal:

    Theta_rot(theta) = Jcal^2 - csc^2(theta) [Jcal + qQm cos(theta) - qQm]^2

en realidad la forma mas directa (y la que se verifica aqui) es evaluar
la ecuacion 3.24 original sustituyendo la CONSTANTE DE MOVIMIENTO propia
del marco de J: cuando el eje polar se alinea con J, el papel de "J" (la
proyeccion sobre el eje) lo pasa a jugar Jcal mismo (proyeccion de J
sobre su propio eje = su magnitud), y el papel de "K" tambien lo pasa a
jugar Jcal (K es |L|, y en el marco de J, |L| sigue siendo K -- pero la
condicion de raiz doble ocurre cuando se compara Theta con el valor J
"equivocado"). Concretamente se verifica numericamente (como ya se hizo
en el analisis previo) que

    Theta_rot(theta_c; Jcal) = 0   y   d Theta_rot/dtheta (theta_c) = 0

usando Theta_rot(theta) = K^2 - csc^2(theta)[Jcal + qQm cos(theta)]^2,
es decir la MISMA funcional Theta de la ec. 3.24/5.1 pero reemplazando
la constante canonica J (=Lz, proyeccion sobre el eje z ORIGINAL) por
Jcal=|J vec| (proyeccion de J vec sobre su PROPIO eje, que es simplemente
su magnitud) -- esto es precisamente lo que corresponde a "reproyectar"
sobre el eje rotado. Se contrasta con Theta original (usando J canonico),
que en theta_c NO se anula.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

K, J, q, Qm = 4.0, 3.0, 0.5, 0.64
Jexp = np.sqrt(K**2 + q**2*Qm**2)  # = Jcal, magnitud de J vec (ec. 4.14)

def Theta(theta, Jval):
    return K**2 - (Jval + q*Qm*np.cos(theta))**2/np.sin(theta)**2

def dTheta_dtheta(theta, Jval, h=1e-6):
    return (Theta(theta+h, Jval) - Theta(theta-h, Jval))/(2*h)

theta_c = np.arccos(-q*Qm/Jexp)   # ec. 4.19-4.20
theta_c_deg = np.degrees(theta_c)

Theta_rot_at_c = Theta(theta_c, Jexp)
dTheta_rot_at_c = dTheta_dtheta(theta_c, Jexp)
Theta_orig_at_c = Theta(theta_c, J)

print(f"theta_c = {theta_c_deg:.6f} grados")
print(f"Theta_rot(theta_c; Jcal={Jexp:.6f}) = {Theta_rot_at_c:.3e}  (debe ser ~0: raiz doble)")
print(f"dTheta_rot/dtheta (theta_c)        = {dTheta_rot_at_c:.3e}  (debe ser ~0: raiz doble)")
print(f"Theta_orig(theta_c; J={J}) (canonico)    = {Theta_orig_at_c:.6f}  (NO es cero)")
assert abs(Theta_rot_at_c) < 1e-8
assert abs(dTheta_rot_at_c) < 1e-4

# rango accesible original (ecs. 5.6-5.7), para contraste visual
xi0_5 = -q*Qm*J/Jexp**2
Acal_5 = K*np.sqrt(Jexp**2 - J**2)/Jexp**2
xi_plus = xi0_5 + Acal_5
xi_minus = xi0_5 - Acal_5
theta1 = np.degrees(np.arccos(xi_minus))
theta2 = np.degrees(np.arccos(xi_plus))
print(f"banda accesible original (J canonico): theta in [{theta2:.3f}, {theta1:.3f}] grados")

theta_arr = np.linspace(np.radians(1), np.radians(179), 3000)
Theta_rot_arr = Theta(theta_arr, Jexp)
Theta_orig_arr = Theta(theta_arr, J)

mpl.rcParams.update({"font.size": 12.5, "axes.linewidth": 1.05, "figure.dpi": 150})
fig, ax = plt.subplots(figsize=(8.8, 6.2))

ax.plot(np.degrees(theta_arr), Theta_orig_arr, color="0.55", lw=1.6, ls="--",
        label=r"$\Theta(\theta)$ original, $J=%.0f$ (ec. 3.24)" % J)
ax.plot(np.degrees(theta_arr), Theta_rot_arr, color="#2ca02c", lw=2.3,
        label=r"$\Theta(\theta)$ en marco de $\vec{\mathcal{J}}$, $J\to\mathcal{J}=%.4f$" % Jexp)
ax.axhline(0, color="0.3", lw=0.9)

ax.plot([theta_c_deg], [0], "o", color="#d62728", ms=9, zorder=6)
ax.annotate(rf"$\theta_c={theta_c_deg:.3f}^\circ$" "\n" r"raíz doble: $\Theta=\Theta'=0$",
            xy=(theta_c_deg, 0), xytext=(theta_c_deg-38, -3.2),
            fontsize=10.3, color="#d62728",
            arrowprops=dict(arrowstyle="-", color="#d62728", lw=1.0))

ax.axvspan(theta2, theta1, color="#1f77b4", alpha=0.09)
ax.text((theta1+theta2)/2, -3.4,
        rf"banda accesible original" "\n" rf"$[{theta2:.1f}^\circ,{theta1:.1f}^\circ]$",
        ha="center", va="top", fontsize=9.2, color="#1f77b4")

ax.set_xlabel(r"$\theta$ (grados)")
ax.set_ylabel(r"$\Theta(\theta)$")
ax.set_title(r"$\Theta(\theta)$ con raíz doble en $\theta_c$: el cono es una órbita polar"
             "\n" r"límite (degenerada) del movimiento angular  (ecs. 4.19-4.20, 5.1)",
             fontsize=12.2)
ax.legend(loc="lower right", fontsize=9.6, framealpha=0.92)
ax.set_xlim(20, 160)
ax.set_ylim(-6, 1.2)
ax.grid(alpha=0.3)

fig.tight_layout()
out_png = "/home/claude/tesina/plots/Theta_raiz_doble.png"
out_pdf = "/home/claude/tesina/plots/Theta_raiz_doble.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
