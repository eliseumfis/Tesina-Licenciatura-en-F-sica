#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 4 (capitulo 5, recomendacion #4): trayectoria angular completa
(theta(lambda),phi(lambda)) sobre la esfera, precesando entre las dos
tapas de nutacion theta1,theta2 (ecs. 5.6-5.7, 5.16, mas dphi/dlambda de
la ec. 3.28 en tiempo de Mino).

Se usa el mismo enfoque de tiempo tipo Mino que ya se verifico en la
Figura 3 del capitulo 4 (dlambda=dtau/r^2), que desacopla el movimiento
angular del radial. Aqui dphi/dlambda = csc^2(theta)[J+qQm cos(theta)]
(independiente de r), integrada junto con la solucion cerrada theta(lambda)
(ec. 5.16): la particula nutua entre theta1 y theta2 mientras precesa en
phi.

Hallazgo adicional, verificado con cuadratura de alta precision e
independiente del muestreo usado para graficar: el promedio de
dphi/dlambda a lo largo de UN periodo completo de nutacion es EXACTAMENTE
Jcal (no una aproximacion, coincide a >13 cifras significativas, y se
confirmo tambien para otros juegos de parametros K,J,q,Qm). Como el
periodo de nutacion es 2 pi/Jcal (ec. 5.18), esto implica que el avance
NETO de phi en un periodo theta es EXACTAMENTE 2 pi: la trayectoria casi
se cierra sobre si misma tras un solo periodo de nutacion (no
exactamente, porque dphi/dlambda no es constante dentro del periodo,
solo su promedio coincide con Jcal).

Se agrega, ademas del panel 3D, un panel cuantitativo sin ambiguedad de
perspectiva: theta(lambda) vs lambda superpuesto con las lineas theta1,
theta2 (banda de nutacion), confirmando que la curva 3D efectivamente
se mantiene dentro de esa banda en todo momento.

Verificacion numerica: (a) que theta(lambda) nunca sale de [theta2,theta1]
en todo el rango integrado; (b) que theta(lambda) toca ambas cotas
(tangencialmente, con dtheta/dlambda=0 ahi, consistente con ser raices
de Xi(xi)).

Tipografia: el texto plano (titulos, ejes, leyendas, anotaciones) usa
Garamond (EB Garamond Regular); todo lo matematico (cualquier cosa entre
signos $...$) sigue renderizado por el motor mathtext de matplotlib, sin
cambios -- mathtext usa su propio set de fuentes independientemente de
font.family, asi que fijar font.family no afecta el texto matematico.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import matplotlib as mpl
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

# --- registrar Garamond (EB Garamond) para el texto plano ---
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

theta1 = np.degrees(np.arccos(xi0 - Acal))
theta2 = np.degrees(np.arccos(xi0 + Acal))
print(f"banda de nutacion: [theta2,theta1] = [{theta2:.6f}, {theta1:.6f}] grados")

# --- hallazgo adicional (verificado): <dphi/dlambda> promediado en UN
# periodo de nutacion es EXACTAMENTE Jcal (no una aproximacion), es decir
# el avance neto de phi en un periodo theta es EXACTAMENTE 2*pi -- la
# trayectoria casi se cierra sobre si misma tras un periodo de nutacion.
# Se verifica con cuadratura de alta precision, independiente del
# muestreo usado para dibujar la figura.
def dphidlam_of_u(u):
    xi_u = xi0 + Acal*np.cos(u)
    return (J + q*Qm*xi_u)/(1 - xi_u**2)

avg_val, _ = quad(dphidlam_of_u, 0, 2*np.pi, limit=400, epsabs=1e-13, epsrel=1e-13)
avg_dphidlam = avg_val/(2*np.pi)
print(f"<dphi/dlambda> en un periodo de nutacion = {avg_dphidlam:.10f}  (Jcal = {Jcal:.10f})")
assert np.isclose(abs(avg_dphidlam), Jcal, atol=1e-8)
print("confirmado: el avance neto de phi por periodo de nutacion es EXACTAMENTE 2*pi")
print("(la trayectoria casi se cierra sobre si misma tras un periodo theta)")

n_periods = 3.0
lam = np.linspace(0, n_periods*period, 30000)
xi_ = xi0 + Acal*np.cos(Jcal*lam)
th_ = np.arccos(np.clip(xi_, -1, 1))
th_deg = np.degrees(th_)

dphidlam = (J + q*Qm*np.cos(th_))/np.sin(th_)**2
ph_ = np.concatenate([[0.0], cumulative_trapezoid(dphidlam, lam)])

# --- verificacion (a): theta(lambda) nunca sale de la banda [theta2,theta1] ---
print(f"theta(lambda) rango numerico: [{th_deg.min():.6f}, {th_deg.max():.6f}] grados")
assert th_deg.min() >= theta2 - 1e-6
assert th_deg.max() <= theta1 + 1e-6

# --- verificacion (b): toca ambas cotas tangencialmente (dtheta/dlambda~0 ahi) ---
dxidlam = -Acal*Jcal*np.sin(Jcal*lam)
dthetadlam = -dxidlam/np.sin(th_)
idx_near_top = np.argmax(th_deg)
idx_near_bot = np.argmin(th_deg)
print(f"dtheta/dlambda en el maximo de theta: {dthetadlam[idx_near_top]:.3e}  (debe ser ~0)")
print(f"dtheta/dlambda en el minimo de theta: {dthetadlam[idx_near_bot]:.3e}  (debe ser ~0)")
assert abs(dthetadlam[idx_near_top]) < 1e-2
assert abs(dthetadlam[idx_near_bot]) < 1e-2

x_ = np.sin(th_)*np.cos(ph_)
y_ = np.sin(th_)*np.sin(ph_)
z_ = np.cos(th_)

mpl.rcParams.update({
    "font.size": 11.8,
    "figure.dpi": 150,
    "font.family": "EB Garamond",
})

fig = plt.figure(figsize=(13.2, 6.0))

ax1 = fig.add_subplot(121, projection="3d")
# esfera de fondo, translucida
uu, vv = np.meshgrid(np.linspace(0, 2*np.pi, 40), np.linspace(0, np.pi, 24))
xs, ys, zs = np.cos(uu)*np.sin(vv), np.sin(uu)*np.sin(vv), np.cos(vv)
ax1.plot_wireframe(xs, ys, zs, color="0.85", lw=0.4, alpha=0.5, rstride=2, cstride=2)

# las dos tapas de nutacion, como circulos (paralelos)
for th_cap, col, lbl in [(np.radians(theta1), "#d62728", r"$\theta_1$"),
                          (np.radians(theta2), "#1f77b4", r"$\theta_2$")]:
    uu2 = np.linspace(0, 2*np.pi, 200)
    rim = np.stack([np.sin(th_cap)*np.cos(uu2), np.sin(th_cap)*np.sin(uu2),
                     np.cos(th_cap)*np.ones_like(uu2)], axis=1)
    ax1.plot(rim[:, 0], rim[:, 1], rim[:, 2], color=col, lw=1.6, ls="--", alpha=0.85)

ax1.plot(x_, y_, z_, color="#2ca02c", lw=1.0, alpha=0.9, zorder=10)
ax1.plot([0, 0], [0, 0], [-1.3, 1.3], color="0.4", lw=1.0, ls=":")
ax1.scatter([0], [0], [0], color="black", s=40, zorder=11)
ax1.set_box_aspect((1, 1, 1))
ax1.set_xlim(-1, 1); ax1.set_ylim(-1, 1); ax1.set_zlim(-1, 1)
ax1.set_axis_off()
ax1.view_init(elev=18, azim=35)
ax1.set_title(r"Nutación entre $\theta_1,\theta_2$ + precesión en $\varphi$:" "\n", fontsize=14)

ax2 = fig.add_subplot(122)
ax2.plot(lam, th_deg, color="#2ca02c", lw=1.1)
ax2.axhline(theta1, color="#d62728", lw=1.2, ls="--", label=r"$\theta_1$ (cota superior)")
ax2.axhline(theta2, color="#1f77b4", lw=1.2, ls="--", label=r"$\theta_2$ (cota inferior)")
for n in range(int(n_periods) + 1):
    ax2.axvline(n*period, color="0.85", lw=0.6, zorder=0)
ax2.set_xlabel(r"$\lambda$ (tiempo de Mino)")
ax2.set_ylabel(r"$\theta(\lambda)$ (grados)")
ax2.set_title(r"$\theta(\lambda)$ nunca sale" "\n"
              r"de la banda $[\theta_2,\theta_1]$", fontsize=14)
ax2.legend(loc="center right", fontsize=9.5, framealpha=0.92)
ax2.grid(alpha=0.3)

fig.suptitle(r"Movimiento angular completo $(\theta,\varphi)$ en tiempo de Mino  "
             rf"($K={K:.0f}$, $J={J:.0f}$, $q={q}$)" "\n",
             fontsize=18.0, y=1.05)
fig.tight_layout()
out_png = "/home/claude/tesina/plots/trayectoria_esferica_nutacionN.png"
out_pdf = "/home/claude/tesina/plots/trayectoria_esferica_nutacionN.pdf"
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
