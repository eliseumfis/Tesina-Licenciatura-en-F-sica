#!/usr/bin/env python3
"""
Figura 2 -- Corrimiento del periastro Delta_phi(r0) en la ventana de órbitas
estables, ecuación boxed (8.7) (fórmula epicíclica cerrada), superpuesta con
puntos obtenidos de la integración numérica directa de la geodésica radial+azimutal
para una órbita ligeramente excéntrica alrededor de cada r0 (perturbación
dE=E-E0=1e-5, régimen donde la aproximación cuadrática epicíclica es válida --
ver comprobación numérica preliminar: para dE=1e-5 la diferencia entre el
Delta_phi medido directamente entre dos periapsis sucesivos y la fórmula cerrada
es ~0.03%, consistente con el orden del error esperado O(dE)).

q=0, M=1, Q=0.3, gamma=0.001 (parámetros del ejemplo verificado en capitulo8.tex).
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fig8_common"))
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.signal import argrelextrema
from style import setup_style, no_grid, save_fig
from physics import (V_plus, find_circular_orbits, Rpp, delta_phi_precesion,
                      R_radial, integrate_massive_orbit)

setup_style()

M, Q, gamma, q = 1.0, 0.3, 0.001, 0.0

# --- curva cerrada: sweep fino de J para la rama estable ---
Js = np.linspace(2.5, 5.8, 220)
r0_list, dphi_list = [], []
for Jv in Js:
    r0s = find_circular_orbits(Jv, q, Q, M, gamma, r_min=1.0, r_max=100.0, n=60000)
    if len(r0s) < 3:
        continue
    r0s = np.sort(r0s)
    rpps = np.array([Rpp(r0, V_plus(r0, Jv, q, Q, M, gamma), Jv, q, Q, M, gamma) for r0 in r0s])
    stable = r0s[rpps < 0]
    if len(stable) == 0:
        continue
    r0 = stable[0]
    r0_list.append(r0)
    dphi_list.append(delta_phi_precesion(r0, Jv, q, Q, M, gamma))

r0_arr = np.array(r0_list)
dphi_arr = np.array(dphi_list)
order = np.argsort(r0_arr)
r0_arr, dphi_arr = r0_arr[order], dphi_arr[order]

# --- puntos numéricos: para unos pocos J representativos, integrar la órbita perturbada ---
J_checks = [3.0, 3.3, 3.6, 3.9, 4.2]
r0_num, dphi_num = [], []
for Jv in J_checks:
    r0s = np.sort(find_circular_orbits(Jv, q, Q, M, gamma, r_min=1.0, r_max=100.0, n=60000))
    if len(r0s) < 3:
        continue
    rpps = np.array([Rpp(r0, V_plus(r0, Jv, q, Q, M, gamma), Jv, q, Q, M, gamma) for r0 in r0s])
    stable = r0s[rpps < 0]
    if len(stable) == 0:
        continue
    r0 = stable[0]
    E0 = V_plus(r0, Jv, q, Q, M, gamma)
    dE = 1e-5
    E = E0 + dE
    f = lambda r: R_radial(r, E, Jv, q, Q, M, gamma)
    try:
        r_p = brentq(f, r0 * 0.7, r0)
        r_a = brentq(f, r0, r0 * 1.3)
    except ValueError:
        continue
    # tmax adaptativo: crecer hasta encontrar >=2 periapsis (dt fijo ~ tmax/60000)
    found = False
    for tmax in (900, 2000, 4000, 8000):
        n_eval = int(tmax / 0.01)
        sol = integrate_massive_orbit(r_a, E, Jv, q, Q, M, gamma, (0, tmax), n_eval=n_eval)
        r = sol.y[0]; phi = sol.y[1]
        idx_min = argrelextrema(r, np.less)[0]
        if len(idx_min) >= 2:
            dphi_measured = (phi[idx_min][1] - phi[idx_min][0]) - 2 * np.pi
            r0_num.append(r0)
            dphi_num.append(dphi_measured)
            found = True
            break
    if not found:
        print(f"  (Jv={Jv}: no se hallaron 2 periapsis hasta tmax=8000, se omite)")

fig, ax = plt.subplots(figsize=(7.4, 5.2))
ax.plot(r0_arr, dphi_arr, color="#1a3f6b", lw=2.2,
        label=r"fórmula cerrada, ec. (8.7)")
ax.plot(r0_num, dphi_num, "o", color="#c0392b", ms=7, mfc="none", mew=1.6,
        label=r"integración numérica directa ($\delta E=10^{-5}$)")

ax.set_xlabel(r"$r_0/M$ (rama estable)")
ax.set_ylabel(r"$\Delta\varphi$ (rad/órbita)")
ax.set_title("Corrimiento del periastro en la ventana de estabilidad\n"
              r"($M=1,\ Q=0.3,\ \gamma=0.001,\ q=0$)")
ax.legend(loc="upper right", frameon=False)
no_grid(ax)
fig.tight_layout()

base = "/mnt/user-data/outputs/cap8_figuras/fig2_delta_phi_vs_r0"
pdf_path, png_path = save_fig(fig, base)
print("guardado:", pdf_path)
print("r0_num:", r0_num)
print("dphi_num:", dphi_num)
print("dphi_closed interpolado en esos r0:", np.interp(r0_num, r0_arr, dphi_arr))
