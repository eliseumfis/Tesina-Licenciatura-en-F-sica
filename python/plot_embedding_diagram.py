#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 2.Y (recomendacion #5): diagrama de encaje (embedding diagram) de la
tajada espacial t=const, theta=pi/2 de la metrica del capitulo 2 (ec. 2.4):

    ds^2_slice = dr^2/B(r) + r^2 dphi^2

Se encaja como superficie de revolucion z=z(r) en R^3 plano:
    dz^2 + dr^2 + r^2 dphi^2  =  (1+z'(r)^2) dr^2 + r^2 dphi^2
    =>  z'(r) = sqrt(1/B(r) - 1),   valido donde B(r) < 1.

Con la funcion lapso 2.32 (M=1,Q=0.8,gamma=0.05) se verifica numericamente
que B(r) < 1 en TODO el intervalo (r_+, r_++) (dominio de comunicacion
exterior de este espacio-tiempo con quintaesencia, que no es asintoticamente
plano): la region "flota" entre el horizonte de eventos r_+ y el horizonte
de quintaesencia r_++, y B(r)->0 en AMBOS extremos, por lo que z'(r)->infty
en ambos bordes (superficie con tangente vertical en r_+ y en r_++, forma
tipo "vasija/amfora" cerrada por los dos lados).

Se regulariza la singularidad integrable de z'(r) en los extremos con la
sustitucion r = r_+ + (r_++-r_+) sin^2(theta), theta in [0,pi/2], que
absorbe el 1/sqrt(...) en ambos bordes simultaneamente.

Guarda las dos figuras (perfil 2D y superficie 3D) POR SEPARADO, cada una
en .png y .pdf (vectorial, editable en Illustrator), sin grid de fondo.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid
import matplotlib.pyplot as plt
import matplotlib as mpl
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

M, Q, gam = 1.0, 0.8, 0.05

def B(r):
    return 1 - 2*M/r + Q**2/r**2 - gam*r

horiz = np.roots([-gam, 1, -2*M, Q**2])
r_minus, r_plus, r_pp = sorted(horiz[np.abs(horiz.imag) < 1e-9].real)
print(f"Horizontes: r-={r_minus:.6f}  r+={r_plus:.6f}  r++={r_pp:.6f}")

# --- chequeo: B(r) < 1 en todo (r_plus, r_pp) -----------------------------
rchk = np.linspace(r_plus*1.0001, r_pp*0.9999, 20000)
assert np.all(B(rchk) < 1.0), "B(r) supera 1 en el intervalo: el encaje no cubre todo (r_+,r_++)"
assert np.all(B(rchk) > 0.0), "B(r) cambia de signo dentro del intervalo (r_+,r_++)"
print(f"B(r) en (r_+,r_++): min={B(rchk).min():.4f}  max={B(rchk).max():.4f}  (ambos < 1, OK)")

# --- integracion regularizada theta in [0,pi/2] ----------------------------
n = 4000
theta = np.linspace(0.0, np.pi/2, n)
t = np.sin(theta)**2                       # in [0,1]
r_of_theta = r_plus + (r_pp - r_plus)*t
dr_dtheta = (r_pp - r_plus)*2*np.sin(theta)*np.cos(theta)

Bvals = B(r_of_theta)
integrand = np.sqrt(np.maximum(1.0/Bvals - 1.0, 0.0)) * dr_dtheta
# los extremos son formalmente 0*inf -> limite finito; forzamos continuidad
integrand[0] = 0.0
integrand[-1] = 0.0

z = cumulative_trapezoid(integrand, theta, initial=0.0)
r_vals = r_of_theta
print(f"altura total del encaje (z_max - z_min) = {z[-1]-z[0]:.6f}")

mpl.rcParams.update({"font.size": 12, "figure.dpi": 150})

subtitle = (rf"$M={M},\ Q={Q},\ \gamma={gam}$  "
            rf"($r_+={r_plus:.4f}$ rojo, $r_{{++}}={r_pp:.4f}$ azul)")

# ------------------------------------------------------------------
# Figura 1: perfil meridional 2D (r,z)
# ------------------------------------------------------------------
fig1, ax1 = plt.subplots(figsize=(6.2, 6.2))
ax1.plot(r_vals, z, color="#1b1b1b", lw=2.2)
ax1.plot(-r_vals, z, color="#1b1b1b", lw=2.2)  # espejo, sugiere la revolucion
ax1.axvline(0, color="0.8", lw=0.8, ls=":")
ax1.scatter([r_plus, -r_plus], [z[0], z[0]], color="#8c1c13", zorder=5, s=28)
ax1.scatter([r_pp, -r_pp], [z[-1], z[-1]], color="#0b5394", zorder=5, s=28)
ax1.text(r_plus, z[0]-0.35, r"$r_+$", color="#8c1c13", ha="center", fontsize=11)
ax1.text(r_pp, z[-1]+0.15, r"$r_{++}$", color="#0b5394", ha="center", fontsize=11)
ax1.set_xlabel(r"$r$")
ax1.set_ylabel(r"$z(r)$")
ax1.set_title("Perfil del encaje (corte meridional)\n" + subtitle, fontsize=11.5)
ax1.set_aspect("equal")

fig1.tight_layout()
out1_png = "/home/claude/tesina/plots/embedding_perfil_M1_Q08_gam005.png"
out1_pdf = "/home/claude/tesina/plots/embedding_perfil_M1_Q08_gam005.pdf"
fig1.savefig(out1_png)
fig1.savefig(out1_pdf)
print("guardado:", out1_png)
print("guardado:", out1_pdf)

# ------------------------------------------------------------------
# Figura 2: superficie de revolucion 3D
# ------------------------------------------------------------------
fig2 = plt.figure(figsize=(7.5, 6.5))
ax2 = fig2.add_subplot(1, 1, 1, projection="3d")
n_phi = 90
phi = np.linspace(0, 2*np.pi, n_phi)
R, PHI = np.meshgrid(r_vals, phi)
Z = np.tile(z, (n_phi, 1))
X = R*np.cos(PHI)
Y = R*np.sin(PHI)

surf = ax2.plot_surface(X, Y, Z, cmap="viridis", rstride=3, cstride=60,
                         linewidth=0, antialiased=True, alpha=0.95)
# aro inferior (r_+) y superior (r_++)
th_circ = np.linspace(0, 2*np.pi, 200)
ax2.plot(r_plus*np.cos(th_circ), r_plus*np.sin(th_circ), z[0],
          color="#8c1c13", lw=2.2, zorder=10)
ax2.plot(r_pp*np.cos(th_circ), r_pp*np.sin(th_circ), z[-1],
          color="#0b5394", lw=2.2, zorder=10)
ax2.set_box_aspect([1, 1, 0.55])
ax2.set_xlabel("x"); ax2.set_ylabel("y"); ax2.set_zlabel(r"$z$")
ax2.set_title("Superficie de revolución\n" + subtitle, fontsize=11.5)
ax2.view_init(elev=22, azim=-55)
# sin grid / paneles de fondo (mas limpio para editar en Illustrator)
ax2.grid(False)
for pane in (ax2.xaxis.pane, ax2.yaxis.pane, ax2.zaxis.pane):
    pane.set_facecolor((1.0, 1.0, 1.0, 0.0))
    pane.set_edgecolor((0.0, 0.0, 0.0, 0.0))

fig2.tight_layout()
out2_png = "/home/claude/tesina/plots/embedding_superficie_M1_Q08_gam005.png"
out2_pdf = "/home/claude/tesina/plots/embedding_superficie_M1_Q08_gam005.pdf"
fig2.savefig(out2_png)
fig2.savefig(out2_pdf)
print("guardado:", out2_png)
print("guardado:", out2_pdf)
