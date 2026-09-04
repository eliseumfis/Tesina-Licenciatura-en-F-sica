#!/usr/bin/env python3
"""
Fase 6 -- Continuacion: verificacion numerica de
  (I)  la depresion de Tschirnhaus del quintico P5(r), y
  (II) la forma cerrada lambda(r) via la funcion de Lauricella F_D^(4),
       cruzada contra cuadratura directa del integrando hiperelitico
       original y contra integracion independiente de la EDO de 2do
       orden r''(lambda) = P5'(r)/2 (mismo patron usado en las Fases 5-9).

Genera:
  fig_depresion_tschirnhaus.png
  fig_lambda_r_FD.png
  fig_checkpoint_m0_FD.png
  fig_clasificacion_extendida.png
"""

import numpy as np
from scipy import special
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import interp1d
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# =====================================================================
# 0. P5(r) y utilidades
# =====================================================================

def P5_coeffs(M, Q, gamma_q, m, K, E):
    """Coeficientes [a5,a4,a3,a2,a1,a0] de P5(r), orden numpy (mayor grado primero)."""
    a5 = m**2 * gamma_q
    a4 = E**2 - m**2
    a3 = 2 * m**2 * M + K**2 * gamma_q
    a2 = -(m**2 * Q**2 + K**2)
    a1 = 2 * M * K**2
    a0 = -K**2 * Q**2
    return np.array([a5, a4, a3, a2, a1, a0])


def real_roots(coeffs, tol=1e-6):
    r = np.roots(coeffs)
    return np.sort(r[np.abs(r.imag) < tol].real)


# =====================================================================
# 1. Depresion de Tschirnhaus: c3,c2,c1,c0 (formulas corregidas, ver texto)
# =====================================================================

def tschirnhaus_depress(a5, a4, a3, a2, a1, a0):
    h = a4 / (5 * a5)
    c3 = a3 - 2 * a4**2 / (5 * a5)
    c2 = a2 - 3 * a3 * a4 / (5 * a5) + 4 * a4**3 / (25 * a5**2)
    c1 = a1 - 2 * a2 * a4 / (5 * a5) + 3 * a3 * a4**2 / (25 * a5**2) - 3 * a4**4 / (125 * a5**3)
    c0 = (a0 - a1 * a4 / (5 * a5) + a2 * a4**2 / (25 * a5**2)
          - a3 * a4**3 / (125 * a5**3) + 4 * a4**5 / (3125 * a5**4))
    return h, c3, c2, c1, c0


# =====================================================================
# 2. Funcion de Lauricella F_D^(4) via cuadratura directa de la
#    representacion integral de Euler
# =====================================================================

def FD4(a, b, c, x, **quad_kw):
    """F_D^{(4)}(a; b1,b2,b3,b4; c; x1,x2,x3,x4) via cuadratura 1D."""
    pref = special.gamma(c) / (special.gamma(a) * special.gamma(c - a))

    def integrand(t):
        val = t**(a - 1) * (1 - t)**(c - a - 1)
        for bi, xi in zip(b, x):
            val *= (1 - xi * t)**(-bi)
        return val

    I, err = quad(integrand, 0.0, 1.0, limit=400, **quad_kw)
    return pref * I


def lambda_FD(r, e1, others, a5):
    """Ec. (eq:lambda-final): lambda(r) - lambda(e1) via F_D^(4)."""
    x = [(r - e1) / (ei - e1) for ei in others]
    prod = np.prod([ei - e1 for ei in others])
    val = FD4(0.5, [0.5, 0.5, 0.5, 0.5], 1.5, x)
    return (2.0 / np.sqrt(a5)) * np.sqrt((r - e1) / prod) * val


# =====================================================================
# Parametros de referencia (elegidos para tener las 5 raices REALES,
# condicion necesaria para poder comparar la formula de Lauricella
# contra la cuadratura directa sin entrar en aritmetica compleja)
# =====================================================================

M0, Q0, GAMMAQ0, m0, K0, E0 = 1.0, 0.3, 0.005, 1.0, 6.0, 1.2241379310344827

coeffs0 = P5_coeffs(M0, Q0, GAMMAQ0, m0, K0, E0)
a5_0, a4_0, a3_0, a2_0, a1_0, a0_0 = coeffs0
roots0 = real_roots(coeffs0)
print("Raices P5 (parametros de referencia):", roots0)
assert len(roots0) == 5, "se requieren las 5 raices reales para esta figura"

# e1 = raiz que actua de punto de retorno (periapsis matematico); el
# intervalo fisicamente relevante (P5>=0) es (e1, r_apo) con r_apo la
# siguiente raiz mayor
e1_0 = roots0[2]
r_apo0 = roots0[3]
others0 = [roots0[0], roots0[1], roots0[3], roots0[4]]

p0 = np.poly1d(coeffs0)
p0prime = p0.deriv()

# =====================================================================
# FIGURA 1: depresion de Tschirnhaus -- raices directas vs. raices del
# quintico deprimido trasladadas de vuelta
# =====================================================================

h0, c3_0, c2_0, c1_0, c0_0 = tschirnhaus_depress(*coeffs0)
depressed0 = np.array([a5_0, 0.0, c3_0, c2_0, c1_0, c0_0])
rho0 = real_roots(depressed0)
r_from_rho0 = np.sort(rho0 - h0)
r_direct0 = np.sort(roots0)

err_tschirnhaus = np.max(np.abs(r_from_rho0 - r_direct0))
print(f"Depresion de Tschirnhaus: error maximo = {err_tschirnhaus:.3e}")

fig, ax = plt.subplots(figsize=(8, 4.5))
ax.plot(r_direct0, np.zeros_like(r_direct0), 'o', ms=11, mfc='none',
        mec='C0', mew=2, label=r'raices directas ($\mathtt{numpy.roots}(\mathcal{P}_5)$)')
ax.plot(r_from_rho0, 0.02 * np.ones_like(r_from_rho0), 'x', ms=10, mew=2,
        color='C3', label=r'raices deprimidas trasladadas ($\rho_i-a_4/(5a_5)$)')
for rr in r_direct0:
    ax.annotate(f"{rr:.3f}", (rr, 0.0), textcoords="offset points",
                xytext=(0, -18), ha='center', fontsize=8)
ax.set_ylim(-0.05, 0.12)
ax.set_yticks([])
ax.set_xlabel(r"$r$")
ax.set_title("Depresión de Tschirnhaus del quíntico $\\mathcal{P}_5(r)$\n"
             f"(error máximo entre ambas rutas: {err_tschirnhaus:.2e})")
ax.legend(loc='upper center', fontsize=9)
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig("fig_depresion_tschirnhaus.png", dpi=150)
plt.close(fig)

# =====================================================================
# FIGURA 2: lambda(r) -- F_D^(4) de Lauricella vs. cuadratura directa
# vs. integracion de la EDO de 2do orden r''(lambda)=P5'(r)/2
# =====================================================================

def P5_0(r):
    return p0(r)


def P5p_0(r):
    return p0prime(r)


r_grid = np.linspace(e1_0 + 1e-6, r_apo0 - 1e-6, 60)

lam_FD_vals = np.array([lambda_FD(r, e1_0, others0, a5_0) for r in r_grid])

lam_direct_vals = np.array([
    quad(lambda t: 1.0 / np.sqrt(max(P5_0(t), 1e-300)), e1_0 + 1e-9, r, limit=400)[0]
    for r in r_grid
])

# integracion independiente de la EDO robusta de 2do orden (mismo patron
# de las Fases 5-9), partiendo del punto de retorno e1 con velocidad nula
eps_ode = 1e-6
r0_ode = e1_0 + eps_ode
rp0_ode = np.sqrt(max(P5_0(r0_ode), 0.0))


def rhs(lam, y):
    r, rp = y
    return [rp, 0.5 * P5p_0(r)]


def event_turning(lam, y):
    return y[1]


event_turning.terminal = True
event_turning.direction = -1

sol_ode = solve_ivp(rhs, [0, 10], [r0_ode, rp0_ode], max_step=1e-3,
                     rtol=1e-11, atol=1e-13, events=event_turning)

lam_of_r_ode = interp1d(sol_ode.y[0], sol_ode.t, bounds_error=False, fill_value=np.nan)
lam_ode_vals = lam_of_r_ode(r_grid)

err_FD_vs_direct = np.nanmax(np.abs(lam_FD_vals - lam_direct_vals))
err_FD_vs_ode = np.nanmax(np.abs(lam_FD_vals - lam_ode_vals))
print(f"lambda(r): max|F_D - cuadratura directa| = {err_FD_vs_direct:.3e}")
print(f"lambda(r): max|F_D - EDO 2do orden|      = {err_FD_vs_ode:.3e}")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
ax1.plot(r_grid, lam_FD_vals, '-', color='C0', lw=2,
         label=r'$F_D^{(4)}$ de Lauricella (fórmula cerrada)')
ax1.plot(r_grid[::4], lam_direct_vals[::4], 'o', ms=5, color='C1',
         label='cuadratura directa del integrando')
ax1.plot(r_grid[::4], lam_ode_vals[::4], 'x', ms=6, color='C3',
         label=r"EDO 2do orden $r''(\lambda)=\mathcal{P}_5'(r)/2$")
ax1.set_xlabel(r"$r$")
ax1.set_ylabel(r"$\lambda(r)-\lambda(e_1)$")
ax1.set_title(r"$\lambda(r)$: tres verificaciones independientes")
ax1.legend(fontsize=8, loc='upper left')
ax1.grid(alpha=0.3)

ax2.semilogy(r_grid, np.abs(lam_FD_vals - lam_direct_vals) + 1e-16, '-',
             color='C1', label=r'$|F_D - \mathrm{cuadratura\ directa}|$')
ax2.semilogy(r_grid, np.abs(lam_FD_vals - lam_ode_vals) + 1e-16, '-',
             color='C3', label=r'$|F_D - \mathrm{EDO\ 2do\ orden}|$')
ax2.set_xlabel(r"$r$")
ax2.set_ylabel("error absoluto")
ax2.set_title("Errores de las verificaciones cruzadas")
ax2.legend(fontsize=8)
ax2.grid(alpha=0.3, which='both')

fig.tight_layout()
fig.savefig("fig_lambda_r_FD.png", dpi=150)
plt.close(fig)

# =====================================================================
# FIGURA 3: checkpoint m -> 0 (colapso estructural F_D^(4) -> F_D^(3),
# i.e. hacia la integral eliptica de JOPV)
# =====================================================================

M1, Q1, GAMMAQ1, K1, E1 = 1.0, 0.3, 0.005, 6.0, 1.05

m_values = [0.9, 0.7, 0.5]
colors_m = ['C0', 'C1', 'C2']

fig, ax = plt.subplots(figsize=(7.5, 5))

for mval, col in zip(m_values, colors_m):
    coeffs_m = P5_coeffs(M1, Q1, GAMMAQ1, mval, K1, E1)
    roots_m = real_roots(coeffs_m)
    if len(roots_m) != 5:
        continue
    e1_m = roots_m[2]
    r_apo_m = roots_m[3]
    others_m = [roots_m[0], roots_m[1], roots_m[3], roots_m[4]]
    a5_m = coeffs_m[0]
    rgrid_m = np.linspace(e1_m + 1e-6, r_apo_m - 1e-6, 40)
    lam_m = np.array([lambda_FD(r, e1_m, others_m, a5_m) for r in rgrid_m])
    ax.plot(rgrid_m, lam_m, '-', color=col, lw=2, label=fr"$m={mval}$ ($F_D^{{(4)}}$)")

# limite m->0: P5 degenera a la cuartica P4 de JOPV (Fase 6, Sec.3):
# a4=E^2, a3=K^2 gamma_q, a2=-K^2, a1=2MK^2, a0=-K^2Q^2
a4_q = E1**2
a3_q = K1**2 * GAMMAQ1
a2_q = -K1**2
a1_q = 2 * M1 * K1**2
a0_q = -K1**2 * Q1**2
coeffs_quartic = [a4_q, a3_q, a2_q, a1_q, a0_q]
p_quartic = np.poly1d(coeffs_quartic)
roots_q = real_roots(coeffs_quartic)
print("Raices P4 (limite m->0):", roots_q)

pos_roots_q = np.sort(roots_q[roots_q > 0])
if len(pos_roots_q) >= 2:
    e1_q, r_apo_q = pos_roots_q[0], pos_roots_q[1]
    rgrid_q = np.linspace(e1_q + 1e-6, r_apo_q - 1e-6, 40)
    lam_q = np.array([
        quad(lambda t: 1.0 / np.sqrt(max(p_quartic(t), 1e-300)), e1_q + 1e-9, r, limit=400)[0]
        for r in rgrid_q
    ])
    ax.plot(rgrid_q, lam_q, '--', color='k', lw=2.5,
            label=r"$m\to0$: cuártica $\mathcal{P}_4(r)$ (JOPV, cuadratura directa)")

ax.set_xlabel(r"$r$")
ax.set_ylabel(r"$\lambda(r)-\lambda(e_1)$")
ax.set_title(r"Checkpoint $m\to0$: colapso estructural $F_D^{(4)}\to F_D^{(3)}\sim$ elíptica")
ax.legend(fontsize=8.5)
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig("fig_checkpoint_m0_FD.png", dpi=150)
plt.close(fig)

# =====================================================================
# FIGURA 4: clasificacion extendida (E,K) -> numero de raices reales
# positivas de P5(r), generalizando la Fase 9
# =====================================================================

Mc, Qc, GAMMAQc, mc = 1.0, 0.3, 0.005, 1.0
E_range = np.linspace(0.85, 1.6, 140)
K_range = np.linspace(0.5, 8.0, 140)

n_real_pos = np.zeros((len(K_range), len(E_range)))

for i, Kv in enumerate(K_range):
    for j, Ev in enumerate(E_range):
        c = P5_coeffs(Mc, Qc, GAMMAQc, mc, Kv, Ev)
        r = real_roots(c)
        n_real_pos[i, j] = np.sum(r > 0)

fig, ax = plt.subplots(figsize=(8, 6))
im = ax.pcolormesh(E_range, K_range, n_real_pos, cmap='viridis', shading='auto')
cbar = fig.colorbar(im, ax=ax, ticks=[1, 2, 3, 4, 5])
cbar.set_label(r"número de raíces reales positivas de $\mathcal{P}_5(r)$")
ax.scatter([E0], [K0], marker='*', s=220, color='red', edgecolor='k',
           label='parámetros de referencia (Figs. 2-3)')
ax.set_xlabel(r"$E$")
ax.set_ylabel(r"$K$")
ax.set_title(r"Clasificación extendida $(E,K)\to\#\{$raíces reales positivas de $\mathcal{P}_5\}$"
             f"\n$M={Mc},\\,Q={Qc},\\,\\gamma_q={GAMMAQc},\\,m={mc}$")
ax.legend(fontsize=9, loc='upper right')
fig.tight_layout()
fig.savefig("fig_clasificacion_extendida.png", dpi=150)
plt.close(fig)

print("\nTodas las figuras generadas correctamente.")
