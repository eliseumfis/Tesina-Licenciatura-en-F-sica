#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 4 (capitulo 6, recomendacion #4): trayectoria completa (r,theta,phi,t)
en tiempo de Mino, combinando los tres sectores desarrollados hasta este
capitulo -- radial (ec. 7.5, integrada numericamente, sin necesidad de las
funciones de Lauricella del capitulo 7), angular (solucion cerrada theta(lambda)
del capitulo 5) y azimutal+temporal (dphi/dlambda, dt/dlambda de este capitulo).

Sector radial: se busca primero, por biseccion sobre el numero de raices
reales de P5(r), la energia critica E_crit para la cual dos raices de P5(r)
se funden en una raiz doble (una "barrera" de potencial radial, analoga a
E_barrier en las figuras OFK/OSK ya usadas en el proyecto). Con K=4,q=0.5,
Qe=0.48 (parametros de referencia) se obtiene E_crit=0.920708, con la raiz
doble en r_barrera=3.001249. Se toma E=0.999995*E_crit (fraccion muy cercana
a 1, mismo truco ya usado en las figuras OFK/OSK del proyecto): con esto
P5(r) tiene una raiz simple en r_b=3.009227 (turning point) y es positivo
para todo r>r_b -- es decir, la particula sale disparada desde el turning
point con una "espera" prolongada cerca de la barrera casi-marginal (varias
oscilaciones angulares visibles) antes de escapar hacia radios mayores.
Se corta la integracion en r=8 (bien dentro de la Zona III, r_+ < r < r_++,
sin cruzar ningun horizonte) para tener una trayectoria acotada y legible.

IMPORTANTE -- por que se evito la region "acotada" (r_-,r_a) de P5(r) con
estos parametros: para el E de referencia de las Figuras 2-3 (E=0.85), la
region con P5(r)>0 mas cercana a r=0 es (r_-, r_a)=(0.397,2.315), que
CONTIENE al horizonte r_+=1.810 en su interior -- es decir, no es una orbita
acotada exterior al agujero negro, sino una trayectoria que cruza r_+ (tipo
"OSK", segunda especie). Ademas dt/dlambda tiene un polo simple exactamente
en r_+ (ec. 6.17, ver Figura 2), asi que t(lambda) diverge en cada cruce y
no puede graficarse de forma continua con las coordenadas usadas aqui (se
requeriria una extension tipo Eddington-Finkelstein, fuera del alcance de
esta figura). Por eso esta figura usa en cambio la rama de "escape casi-
marginal" descrita arriba, enteramente dentro de la Zona III, donde B(r)>0
y tanto dt/dlambda como dphi/dlambda son suaves y finitos en todo momento.

Verificacion numerica: (a) que (dr/dlambda)^2 coincide con P5(r(lambda))
evaluado sobre la trayectoria integrada, a lo largo de toda la orbita; (b)
que r(lambda) nunca cruza r_+ ni r_++ (se mantiene en la Zona III todo el
tiempo); (c) que t(lambda) es monotona creciente (dt/dlambda>0 en todo el
rango de r recorrido, consistente con la Figura 2 fuera de los polos).

Tipografia: texto plano en Garamond, matematica en mathtext sin cambios,
sin grillas.
"""
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import matplotlib as mpl
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

_GARAMOND_REGULAR = "/home/claude/.fonts/EBGaramond-Variable.ttf"
_GARAMOND_ITALIC = "/home/claude/.fonts/EBGaramond-Italic-Variable.ttf"
for _path in (_GARAMOND_REGULAR, _GARAMOND_ITALIC):
    try:
        fm.fontManager.addfont(_path)
    except FileNotFoundError:
        pass

M, Q, gamma = 1.0, 0.8, 0.05
Qe, Qm = 0.48, 0.64
m, q = 1.0, 0.5
K, J = 4.0, 3.0

coeffs_hor = [-gamma, 1, -2*M, Q**2]
horizons = np.sort(np.roots(coeffs_hor).real)
rm, rp, rpp = horizons
print(f"horizontes: r-={rm:.6f}  r+={rp:.6f}  r++={rpp:.6f}")


def P5_coeffs(E):
    return [m**2*gamma, (E**2 - m**2), (2*m**2*M + K**2*gamma - 2*E*q*Qe),
            -(m**2*Q**2 + K**2 - q**2*Qe**2), 2*M*K**2, -K**2*Q**2]


def n_real_roots(E):
    r_ = np.roots(P5_coeffs(E))
    return np.sum(np.abs(r_.imag) < 1e-6)


# --- biseccion para hallar E_crit (raiz doble = barrera radial) ---
lo, hi = 0.90, 0.94
for _ in range(60):
    mid = (lo + hi)/2
    if n_real_roots(mid) >= 3:
        lo = mid
    else:
        hi = mid
E_crit = lo
r_ = np.roots(P5_coeffs(E_crit))
r_barrera = np.sort(r_[np.abs(r_.imag) < 1e-6].real)[-1]
print(f"E_crit = {E_crit:.6f}  (raiz doble en r_barrera = {r_barrera:.6f})")

E = 0.999995*E_crit
roots_E = np.sort(np.roots(P5_coeffs(E))[np.abs(np.roots(P5_coeffs(E)).imag) < 1e-6].real)
r_b = roots_E[-1]
print(f"E = {E:.6f} (0.999995*E_crit), turning point r_b = {r_b:.6f}")
assert rp < r_b < rpp


def P5(r):
    a5, a4, a3, a2, a1, a0 = P5_coeffs(E)
    return a5*r**5 + a4*r**4 + a3*r**3 + a2*r**2 + a1*r + a0


def P5p(r):
    a5, a4, a3, a2, a1, a0 = P5_coeffs(E)
    return 5*a5*r**4 + 4*a4*r**3 + 3*a3*r**2 + 2*a2*r + a1


r_cut = 8.0


def event_rcut(lam, y):
    return y[0] - r_cut


event_rcut.terminal = True
event_rcut.direction = 1


def rhs_r(lam, y):
    r, rdot = y
    return [rdot, 0.5*P5p(r)]


sol = solve_ivp(rhs_r, [0, 200], [r_b, 0.0], max_step=0.004, rtol=1e-12, atol=1e-14,
                 events=event_rcut, dense_output=True)
lam_max = sol.t_events[0][0]
print(f"lambda_max (hasta r={r_cut}) = {lam_max:.6f}")

lam = np.linspace(0, lam_max, 20000)
r_lam = sol.sol(lam)[0]
rdot_lam = sol.sol(lam)[1]

# --- verificacion (a): (dr/dlambda)^2 == P5(r(lambda)) ---
constraint_diff = np.max(np.abs(rdot_lam**2 - P5(r_lam)))
print(f"verificacion (dr/dlambda)^2 = P5(r): diferencia maxima = {constraint_diff:.3e}")
assert constraint_diff < 1e-4

# --- verificacion (b): r(lambda) nunca sale de la Zona III ---
print(f"r(lambda) rango: [{r_lam.min():.6f}, {r_lam.max():.6f}]  "
      f"(Zona III: [{rp:.6f}, {rpp:.6f}])")
assert r_lam.min() > rp and r_lam.max() < rpp

# --- sector angular (cap. 5, mismos K,J,q,Qm de referencia) ---
Jcal = np.sqrt(K**2 + q**2*Qm**2)
xi0 = -q*Qm*J/Jcal**2
Acal = K*np.sqrt(Jcal**2 - J**2)/Jcal**2
period_th = 2*np.pi/Jcal
print(f"periodo angular = {period_th:.6f}  (lambda_max/periodo = {lam_max/period_th:.4f})")

xi_lam = xi0 + Acal*np.cos(Jcal*lam)
th_lam = np.arccos(np.clip(xi_lam, -1, 1))

# --- sector azimutal (cap. 6, ecs. 6.1-6.4) ---
u_lam = J + q*Qm*xi_lam
dphidlam = u_lam/(1 - xi_lam**2)
phi_lam = np.concatenate([[0.0], cumulative_trapezoid(dphidlam, lam)])

# --- sector temporal (cap. 6, ecs. 6.16-6.18) ---
r_gamma = 1/(3*gamma)


def Dcal(r):
    return (r - rm)*(r - rp)*(rpp - r)


def Ncal(r):
    return 3*r_gamma*r**2*(E*r**2 - q*Qe*r)


dtdlam = Ncal(r_lam)/Dcal(r_lam)
t_lam = np.concatenate([[0.0], cumulative_trapezoid(dtdlam, lam)])

# --- verificacion (c): t(lambda) monotona creciente ---
print(f"dt/dlambda rango: [{dtdlam.min():.4f}, {dtdlam.max():.4f}]")
assert np.all(dtdlam > 0)
assert np.all(np.diff(t_lam) > 0)
print("confirmado: t(lambda) es monotona creciente en todo el recorrido")
print("(la trayectoria no cruza ningun horizonte, dt/dlambda>0 en toda la Zona III recorrida).")

x_ = r_lam*np.sin(th_lam)*np.cos(phi_lam)
y_ = r_lam*np.sin(th_lam)*np.sin(phi_lam)
z_ = r_lam*np.cos(th_lam)

mpl.rcParams.update({
    "font.size": 11.4,
    "figure.dpi": 150,
    "font.family": "EB Garamond",
})

fig = plt.figure(figsize=(13.2, 10.4))

ax1 = fig.add_subplot(221)
ax1.plot(lam, r_lam, color="#2ca02c", lw=1.4)
ax1.axhline(r_b, color="0.7", lw=0.8, ls=":")
ax1.axhline(r_cut, color="0.7", lw=0.8, ls=":")
ax1.set_xlabel(r"$\lambda$")
ax1.set_ylabel(r"$r(\lambda)$")
ax1.set_title(r"Sector radial: escape casi-marginal desde $r_b$"
              "\n" rf"($E=0.999995\,E_{{\rm crit}}$, $r_b={r_b:.3f}$)", fontsize=12.2)

ax2 = fig.add_subplot(222)
ax2.plot(lam, t_lam, color="#9467bd", lw=1.4)
ax2.set_xlabel(r"$\lambda$")
ax2.set_ylabel(r"$t(\lambda)$")
ax2.set_title(r"Sector temporal: $t(\lambda)$ monótona"
              "\n(sin cruzar horizontes, ec. 6.40)", fontsize=12.2)

ax3 = fig.add_subplot(223, projection="3d")
uu, vv = np.meshgrid(np.linspace(0, 2*np.pi, 30), np.linspace(0, np.pi, 18))
xs, ys, zs = rp*np.cos(uu)*np.sin(vv), rp*np.sin(uu)*np.sin(vv), rp*np.cos(vv)
ax3.plot_wireframe(xs, ys, zs, color="0.8", lw=0.35, alpha=0.55, rstride=2, cstride=2)
n_loop = int(0.85*len(lam))  # tramo de nutacion cerca de la barrera (color fijo)
ax3.plot(x_[:n_loop], y_[:n_loop], z_[:n_loop], color="#2ca02c", lw=1.6, alpha=0.9)
ax3.plot(x_[n_loop:], y_[n_loop:], z_[n_loop:], color="#d62728", lw=2.0, alpha=0.95)
ax3.scatter([x_[0]], [y_[0]], [z_[0]], color="black", s=18, zorder=6)
ax3.set_box_aspect((1, 1, 1))
lim = 4.6
ax3.set_xlim(-lim, lim); ax3.set_ylim(-lim, lim); ax3.set_zlim(-lim, lim)
ax3.set_axis_off()
ax3.view_init(elev=24, azim=48)
ax3.set_title(r"Trayectoria 3D: nutación $\theta$ + precesión $\varphi$ cerca"
              "\nde la barrera (verde) + escape radial (rojo)", fontsize=12.2)

ax4 = fig.add_subplot(224)
ax4.plot(lam, rdot_lam**2, color="0.3", lw=3.0, alpha=0.5, label=r"$(dr/d\lambda)^2$ numérico")
ax4.plot(lam, P5(r_lam), color="#d62728", lw=1.1, ls="--", label=r"$\mathcal{P}_5(r(\lambda))$")
ax4.set_xlabel(r"$\lambda$")
ax4.set_ylabel(r"$(dr/d\lambda)^2$")
ax4.set_title(r"Verificación: la trayectoria numérica respeta"
              "\n" r"$(dr/d\lambda)^2=\mathcal{P}_5(r)$ en todo momento", fontsize=12.2)
ax4.legend(loc="upper left", fontsize=9.2, framealpha=0.92)

fig.suptitle(r"Trayectoria completa $(r,\theta,\varphi,t)(\lambda)$ — capítulo 6  "
             rf"($K={K:.0f}$, $J={J:.0f}$, $q={q}$, $E={E:.6f}$)", fontsize=15.2, y=1.005)
fig.tight_layout()
out_png = "/home/claude/tesina/plots/trayectoria_completa_r_t_phi.png"
out_pdf = "/home/claude/tesina/plots/trayectoria_completa_r_t_phi.pdf"
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
