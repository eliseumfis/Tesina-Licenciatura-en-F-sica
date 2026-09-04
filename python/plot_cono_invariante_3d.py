#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 3 (capitulo 4, recomendacion #3): el cono invariante theta_c
(ec. 4.17-4.20) visualizado en 3D, en dos marcos de referencia:

  Panel A: marco alineado con el vector de Poincare J (rotando el eje z
  original hasta Jhat). En este marco, el angulo entre rhat y Jhat es
  EXACTAMENTE constante = theta_c a lo largo de toda la trayectoria (ec.
  4.18-4.20): la particula se mueve sobre un cono geometrico perfecto,
  sin nutacion.

  Panel B: la MISMA trayectoria en el marco original z (el que usa el
  capitulo 5 para theta(lambda)). Como J esta inclinado respecto a z
  (theta_J = arccos(Jz/J) != 0 en general), el angulo polar medido desde
  z nutuca entre dos valores theta_1, theta_2 (ec. 5.7) aunque la
  trayectoria sea el mismo cono fijo alrededor de J. Esto resuelve
  aparente tension entre "cono unico sin nutacion" (cap. 4) y "oscila
  entre dos conos" (cap. 5): son la MISMA trayectoria vista desde dos
  ejes distintos.

Verificacion numerica: se integra una geodesica generica (mismas
ecuaciones ya verificadas en capitulo 3/figura 2 de este capitulo) y se
comprueba que el angulo entre rhat(tau) y Jhat (constante) es
exactamente theta_c en todo tau, mientras que el angulo entre rhat(tau)
y zhat oscila entre dos valores.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid
import matplotlib.pyplot as plt
import matplotlib as mpl
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

M, Q, Qe, Qm, gam, m, q = 1.0, 0.8, 0.48, 0.64, 0.05, 1.0, 0.5
K, J = 4.0, 3.0
K2 = K**2
Jexp = np.sqrt(K2 + q**2*Qm**2)

# --------------------------------------------------------------
# Trayectoria angular exacta usando tiempo tipo Mino lambda (dlambda=
# dtau/r^2), que DESACOPLA theta (y phi) del comportamiento radial r(tau)
# por completo (capitulo 5, ecs. 5.9-5.16). Esto evita tener que elegir
# una energia E que de una orbita radial acotada (con estos K,J el
# potencial V+(r) solo tiene una barrera, sin pozo, asi que en tau
# cualquier trayectoria termina escapando o cayendo al horizonte en
# tiempo finito) -- pero la PRECESION angular alrededor del cono es
# exactamente periodica en lambda sin importar el destino de r.
#
# theta(lambda) = arccos[xi0 + A cos(Jcal (lambda-lambda0))]  (ec. 5.16)
# con xi0=-qQm J/Jcal^2, A=K sqrt(Jcal^2-J^2)/Jcal^2  (ec. 5.10)
# --------------------------------------------------------------
xi0 = -q*Qm*J/Jexp**2
Acal = K*np.sqrt(Jexp**2 - J**2)/Jexp**2
print(f"xi0={xi0:.6f}  A={Acal:.6f}  J_cal={Jexp:.6f}")

# verificacion: dxi/dlambda analitico vs la ecuacion 5.9 (xi')^2=Xi(xi)
lam_chk = np.linspace(0, 3, 5)
xi_chk = xi0 + Acal*np.cos(Jexp*lam_chk)
dxidlam_chk = -Acal*Jexp*np.sin(Jexp*lam_chk)
Xi_chk = Jexp**2*(Acal**2 - (xi_chk-xi0)**2)   # forma completando cuadrado, eq 5.11
print("max |(dxi/dlam)^2 - Xi(xi)| =", np.max(np.abs(dxidlam_chk**2 - Xi_chk)))

period = 2*np.pi/Jexp   # ec. 5.18
n_periods = 3.2
lam = np.linspace(0, n_periods*period, 20000)
xi_ = xi0 + Acal*np.cos(Jexp*lam)
th_ = np.arccos(np.clip(xi_, -1, 1))

# dphi/dlambda = r^2 dphi/dtau = csc^2(theta)[J+qQm cos(theta)]  (ec. 3.28,
# independiente de r porque dlambda=dtau/r^2 cancela el r^2)
dphidlam = (J + q*Qm*np.cos(th_))/np.sin(th_)**2
ph_ = np.concatenate([[0.0], cumulative_trapezoid(dphidlam, lam)])

posdir = np.stack([np.sin(th_)*np.cos(ph_), np.sin(th_)*np.sin(ph_), np.cos(th_)], axis=1)
thhat_ = np.stack([np.cos(th_)*np.cos(ph_), np.cos(th_)*np.sin(ph_), -np.sin(th_)], axis=1)
phhat_ = np.stack([-np.sin(ph_), np.cos(ph_), np.zeros_like(ph_)], axis=1)

# L = r^2 thetadot phihat - r^2 sin(theta) phidot thetahat (ec. 4.3), y
# tanto r^2 thetadot como r^2 sin(theta) phidot son independientes de r
# en tiempo Mino: r^2 thetadot = dtheta/dlambda = -(1/sin theta) dxi/dlambda,
# r^2 sin(theta) phidot = sin(theta) dphi/dlambda = csc(theta)[J+qQm cos(theta)]
dxidlam = -Acal*Jexp*np.sin(Jexp*lam)
r2thetadot = -dxidlam/np.sin(th_)
r2sinth_phidot = (J + q*Qm*np.cos(th_))/np.sin(th_)

Ltheta_comp = -r2sinth_phidot
Lphi_comp = r2thetadot
Lcart = Ltheta_comp[:, None]*thhat_ + Lphi_comp[:, None]*phhat_
Jcart = Lcart - q*Qm*posdir

Lmag = np.linalg.norm(Lcart, axis=1)
Jmag = np.linalg.norm(Jcart, axis=1)
print(f"|L|: min={Lmag.min():.10f} max={Lmag.max():.10f}  (K={K})")
print(f"|J|: min={Jmag.min():.10f} max={Jmag.max():.10f}  (esperado {Jexp:.10f})")
Jvec = Jcart.mean(axis=0)
Jhat = Jvec/np.linalg.norm(Jvec)
print("desviacion estandar de J componentes:", Jcart.std(axis=0))

cos_thc_traj = posdir @ Jhat
thc_deg = np.degrees(np.arccos(np.clip(cos_thc_traj, -1, 1)))
print(f"angulo(rhat,Jhat): min={thc_deg.min():.6f} max={thc_deg.max():.6f} grados")
thc_formula = np.degrees(np.arccos(-q*Qm/Jexp))
print(f"theta_c formula (ec. 4.19) = {thc_formula:.6f} grados")

cos_th_z = posdir @ np.array([0,0,1.0])
thz_deg = np.degrees(np.arccos(np.clip(cos_th_z, -1, 1)))
print(f"angulo(rhat,z): min={thz_deg.min():.6f} max={thz_deg.max():.6f} grados (nutacion)")

# --------------------------------------------------------------
# rotacion que lleva Jhat -> zhat (formula de Rodrigues)
# --------------------------------------------------------------
def rotation_to_z(vhat):
    z = np.array([0, 0, 1.0])
    v = np.cross(vhat, z)
    s = np.linalg.norm(v)
    c = np.dot(vhat, z)
    if s < 1e-12:
        return np.eye(3) if c > 0 else -np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx@vx*((1-c)/s**2)

Rmat = rotation_to_z(Jhat)
posdir_Jframe = posdir @ Rmat.T   # posicion vista en el marco alineado con J

mpl.rcParams.update({"font.size": 11.5, "figure.dpi": 150})
fig = plt.figure(figsize=(12.5, 6.3))

def draw_cone_and_traj(ax, traj, axis_label, thc_rad, title, cone_color="#9ecae1", elev=16, zlim=None):
    # cono de semiangulo thc_rad alrededor de +z, radio (slant) = hcone.
    # Se dibuja como ALAMBRE (generatrices + borde), NUNCA como superficie
    # solida: plot_surface en matplotlib 3D no ordena correctamente la
    # profundidad frente a una linea, y ocultaba partes de la trayectoria.
    hcone = 1.15
    nrim = 200
    u = np.linspace(0, 2*np.pi, nrim)
    rim = np.stack([hcone*np.sin(thc_rad)*np.cos(u),
                     hcone*np.sin(thc_rad)*np.sin(u),
                     hcone*np.cos(thc_rad)*np.ones_like(u)], axis=1)
    ax.plot(rim[:, 0], rim[:, 1], rim[:, 2], color=cone_color, lw=1.3, alpha=0.8)
    for uu in np.linspace(0, 2*np.pi, 14, endpoint=False):
        p = np.array([hcone*np.sin(thc_rad)*np.cos(uu), hcone*np.sin(thc_rad)*np.sin(uu),
                       hcone*np.cos(thc_rad)])
        ax.plot([0, p[0]], [0, p[1]], [0, p[2]], color=cone_color, lw=0.7, alpha=0.55)
    # trayectoria real: reescalada a radio (slant) hcone, misma direccion angular
    traj_scaled = traj*hcone
    ax.plot(traj_scaled[:, 0], traj_scaled[:, 1], traj_scaled[:, 2], color="#d62728", lw=1.5, zorder=10)
    ax.plot([0, 0], [0, 0], [0, hcone*1.25], color="0.4", lw=1.2, ls=":")
    ax.text(0, 0, hcone*1.32, axis_label, color="0.3", fontsize=11, ha="center")
    ax.scatter([0], [0], [0], color="black", s=50, zorder=11)
    ax.set_box_aspect((1, 1, 1))
    zl = zlim if zlim is not None else (-0.1, hcone*1.4)
    ax.set_xlim(-hcone, hcone); ax.set_ylim(-hcone, hcone); ax.set_zlim(*zl)
    ax.set_axis_off()
    ax.view_init(elev=elev, azim=35)
    ax.set_title(title, fontsize=11.8)

ax1 = fig.add_subplot(121, projection="3d")
thc_rad = np.arccos(-q*Qm/Jexp)
draw_cone_and_traj(ax1, posdir_Jframe, r"$\hat{\mathcal{J}}$", thc_rad,
                    rf"Marco alineado con $\vec{{\mathcal{{J}}}}$: cono perfecto"
                    "\n" rf"$\theta_c={thc_formula:.2f}^\circ$ constante, sin nutación"
                    "\n" r"(casi plano: $\theta_c$ apenas pasa de $90^\circ$)",
                    elev=22)

ax2 = fig.add_subplot(122, projection="3d")
thz_min_rad, thz_max_rad = np.radians(thz_deg.min()), np.radians(thz_deg.max())
draw_cone_and_traj(ax2, posdir, r"$\hat z$", thz_min_rad,
                    rf"Mismo movimiento, visto desde $\hat z$ original"
                    "\n" rf"$\theta(\tau)$ nutúa entre {thz_deg.min():.2f}$^\circ$ y {thz_deg.max():.2f}$^\circ$"
                    r" (cap. 5)", elev=18, zlim=(-1.15*1.4, 1.15*1.4))
# segundo cono (limite superior de la nutacion) en panel B, como alambre
hcone = 1.15
u = np.linspace(0, 2*np.pi, 200)
rim2 = np.stack([hcone*np.sin(thz_max_rad)*np.cos(u), hcone*np.sin(thz_max_rad)*np.sin(u),
                  hcone*np.cos(thz_max_rad)*np.ones_like(u)], axis=1)
ax2.plot(rim2[:, 0], rim2[:, 1], rim2[:, 2], color="#fdae6b", lw=1.1, alpha=0.8, ls="--")

fig.suptitle(r"El cono invariante $\theta_c$ (ec. 4.17-4.20): misma trayectoria, dos ejes de referencia",
             fontsize=13.2, y=0.99)
note = (r"Panel izquierdo: alrededor del eje físico $\vec{\mathcal{J}}$ (fijo, en general inclinado" "\n"
        r"respecto a $z$), la partícula recorre un cono geométrico exacto de semiángulo $\theta_c$." "\n"
        r"Panel derecho: el mismo movimiento, pero midiendo $\theta$ desde el eje $z$ original" "\n"
        r"(el que usa la solución $\theta(\lambda)$ del capítulo 5) — no hay contradicción, solo" "\n"
        r"un cambio de eje de referencia; $z$ no coincide con $\hat{\mathcal{J}}$ salvo caso degenerado.")
fig.text(0.5, 0.02, note, fontsize=9.3, color="0.25", ha="center", va="bottom",
         bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="0.75", lw=0.8, alpha=0.93))

fig.tight_layout(rect=[0,0.13,1,0.94])
out_png = "/home/claude/tesina/plots/cono_invariante_3d.png"
out_pdf = "/home/claude/tesina/plots/cono_invariante_3d.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
