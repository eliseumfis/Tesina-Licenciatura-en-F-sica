#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 3 (capitulo 3, recomendacion #3): diagrama esquematico de la
fuerza de Lorentz fuera del plano ecuatorial, origen del termino
qQm sin(theta) phidot en la ecuacion polar (ec. 3.33):
    r^2 thetadd + 2 r rdot thetadot = r^2 sin(theta)cos(theta) phidot^2
                                        + qQm sin(theta) phidot

El campo de un monopolo magnetico es B = Qm rhat / r^2 (radial puro).
Una particula que orbita instantaneamente en el plano ecuatorial con
velocidad v ~ v_phi phihat (saliendo/entrando de la pagina, direccion
azimutal) siente F = q v x B ~ q v_phi B_r (phihat x rhat) = q v_phi B_r
thetahat, es decir una fuerza puramente POLAR (perpendicular al plano),
nunca radial ni azimutal. Este es el "fenomeno de Poincare" (1896): una
carga electrica en el campo de un monopolo magnetico no permanece en un
plano, sino que recorre un cono.

Se dibuja un corte meridional (plano r-z que contiene al eje polar y a
la particula), con la velocidad azimutal v representada mediante el
simbolo estandar "circulo-punto" (saliendo de la pagina).

Verificacion numerica: se calcula F = q v x B explicitamente en
coordenadas cartesianas (con v y B construidos a partir de sus
componentes esfericas en un punto del ecuador) y se confirma que:
  (i) F es puramente polar (solo componente thetahat, sin componente
      radial ni azimutal),
  (ii) |F| coincide con q*v_phi*Qm/r^2, el coeficiente exacto que
       multiplica a phidot en el termino extra de la ec. 3.33 dividido
       por r^2 (recordando thetadd = ... + qQm sin(theta) phidot / r^2).
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import FancyArrowPatch, Circle, Arc

# ---------------------------------------------------------------
# Verificacion numerica en un punto arbitrario del ecuador (theta=pi/2)
# ---------------------------------------------------------------
q, Qm = 0.5, 0.64
r0 = 3.0
phi0 = 0.7
v_phi = 1.3   # componente fisica de v en phihat

theta0 = np.pi/2
rhat = np.array([np.sin(theta0)*np.cos(phi0), np.sin(theta0)*np.sin(phi0), np.cos(theta0)])
thetahat = np.array([np.cos(theta0)*np.cos(phi0), np.cos(theta0)*np.sin(phi0), -np.sin(theta0)])
phihat = np.array([-np.sin(phi0), np.cos(phi0), 0.0])

assert np.allclose(np.cross(rhat, thetahat), phihat, atol=1e-12)
assert np.allclose(np.cross(thetahat, phihat), rhat, atol=1e-12)
assert np.allclose(np.cross(phihat, rhat), thetahat, atol=1e-12)

Bfield = (Qm/r0**2) * rhat
vvec = v_phi * phihat
Fvec = q * np.cross(vvec, Bfield)

F_mag = np.linalg.norm(Fvec)
F_expected = q * v_phi * Qm / r0**2
print(f"|F| = {F_mag:.6f}   q*v_phi*Qm/r0^2 = {F_expected:.6f}")
assert np.isclose(F_mag, abs(F_expected), rtol=1e-12)
assert np.isclose(np.dot(Fvec, rhat), 0.0, atol=1e-12)
assert np.isclose(np.dot(Fvec, phihat), 0.0, atol=1e-12)
print("Verificado: F=qv×B es puramente polar (perpendicular al ecuador), "
      "consistente con el termino qQm sin(theta) phidot de la ec. 3.33.")

# ---------------------------------------------------------------
# Figura esquematica: corte meridional (plano r-z)
# ---------------------------------------------------------------
mpl.rcParams.update({"font.size": 12.5, "figure.dpi": 150})

fig, ax = plt.subplots(figsize=(8.0, 6.4))
ax.set_aspect("equal")

# eje polar (z) y linea del ecuador
ax.axvline(0, color="0.55", lw=1.0, ls=":", zorder=0)
ax.axhline(0, color="#a9c6e8", lw=1.6, zorder=0)
ax.text(5.3, 0.14, "plano ecuatorial", color="#5b8ac0", fontsize=10, ha="right")
ax.text(0.12, 3.15, r"$z$ (eje polar)", color="0.4", fontsize=10, ha="left")

# agujero negro en el origen
ax.add_patch(Circle((0, 0), 0.16, color="black", zorder=6))
ax.text(-0.35, -0.42, "agujero negro\n(monopolo $Q_m$)", color="0.2", fontsize=9.5, ha="center")

# particula sobre el ecuador, a distancia r0 (esquematico, no a escala)
xP = 2.6
ax.add_patch(Circle((xP, 0), 0.075, color="#1b1b1b", zorder=6))
ax.text(xP, -0.42, "partícula $q$", color="0.15", fontsize=10.5, ha="center")

def arrow(p0, p1, color, lw=2.6, mut=18):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=mut,
                                  color=color, lw=lw, zorder=7))

# vector radial r-hat = B (horizontal, del origen a la particula y mas alla)
arrow((0, 0), (xP + 0.85, 0), "#d62728")
ax.text(xP + 1.0, -0.20, r"$\hat r\ \parallel\ \vec B=Q_m\hat r/r^2$", color="#d62728",
        fontsize=11, ha="left", va="top")

# velocidad v: azimutal, sale de la pagina -> simbolo circulo-punto
ax.add_patch(Circle((xP, 0), 0.20, facecolor="white", edgecolor="#1f77b4", lw=1.8, zorder=8))
ax.add_patch(Circle((xP, 0), 0.045, facecolor="#1f77b4", edgecolor="#1f77b4", zorder=9))
ax.text(xP + 0.34, 0.30, r"$\vec v=v_\varphi\hat\varphi$" "\n(sale de la página)",
        color="#1f77b4", fontsize=10.5, ha="left", va="bottom")

# fuerza F = q v x B: perpendicular al plano, direccion +z (theta-hat)
arrow((xP, 0), (xP, 1.55), "#2ca02c")
ax.text(xP + 0.12, 1.62, r"$\vec F=q\vec v\times\vec B\ \parallel\ \hat\theta$",
        color="#2ca02c", fontsize=11.5, ha="left", va="bottom", weight="bold")

# arco pequeño mostrando el angulo recto en la particula (F perpendicular al ecuador)
ax.add_patch(Arc((xP, 0), 0.5, 0.5, angle=0, theta1=0, theta2=90, color="0.5", lw=1.0))

ax.set_xlim(-1.4, 6.1)
ax.set_ylim(-1.3, 3.4)
ax.axis("off")

ax.set_title(r"Fuerza de Lorentz fuera del plano: $\vec F=q\vec v\times\vec B_{\rm monopolo}$"
             "\n" r"origen del término $qQ_m\sin\theta\,\dot\varphi$ en la ec.\ 3.33",
             fontsize=13, pad=14)

note = (r"$\vec B=Q_m\hat r/r^2$ (campo radial puro de un monopolo)." "\n"
        r"Una órbita instantáneamente ecuatorial ($\vec v\parallel\hat\varphi$) sufre" "\n"
        r"una fuerza puramente polar $\vec F\parallel\hat\theta$: la carga es" "\n"
        r"empujada fuera del plano (fenómeno de Poincaré, 1896).")
ax.text(0.02, -0.02, note, transform=ax.transAxes, fontsize=9.6, color="0.25", va="top",
        bbox=dict(boxstyle="round,pad=0.45", fc="white", ec="0.75", lw=0.8, alpha=0.95))

fig.tight_layout()
out_png = "/home/claude/tesina/plots/lorentz_fuera_plano_esquema.png"
out_pdf = "/home/claude/tesina/plots/lorentz_fuera_plano_esquema.pdf"
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
