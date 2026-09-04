#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 4 (capitulo 4, recomendacion #4): theta_c en funcion de la carga q
de la particula de prueba (ec. 4.19-4.20):

    cos(theta_c) = -qQm / Jcal(q),   Jcal(q) = sqrt(K^2 + q^2 Qm^2)

Muestra como el cono invariante se abre/cierra con q, y como en el
limite q->0 se recupera theta_c -> pi/2 (ec. 4.17), es decir el plano
ecuatorial original: sin acoplamiento carga-campo magnetico, el vector
de Poincare colapsa a L y el eje invariante vuelve a ser z.

Se grafica tanto q>0 como q<0 (Qm fijo) para mostrar la simetria de la
formula, y se marca el valor q=0.5 usado en las demas figuras del
capitulo.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

K, Qm = 4.0, 0.64
q_ref = 0.5

def theta_c_deg(q):
    Jcal = np.sqrt(K**2 + q**2*Qm**2)
    return np.degrees(np.arccos(-q*Qm/Jcal))

# verificacion numerica: comparar contra el caso ya usado en las figuras
# 1-3 (q=0.5) y contra el limite q->0
thc_ref = theta_c_deg(q_ref)
print(f"theta_c(q={q_ref}) = {thc_ref:.6f} grados  (debe coincidir con 94.573921 de figuras 1-3)")
assert np.isclose(thc_ref, 94.573921, atol=1e-4)

thc_q0 = theta_c_deg(1e-9)
print(f"theta_c(q->0) = {thc_q0:.6f} grados  (debe -> 90)")
assert np.isclose(thc_q0, 90.0, atol=1e-4)

thc_exact_q0 = np.degrees(np.arccos(0.0))
assert np.isclose(thc_exact_q0, 90.0)

# chequeo de simetria: theta_c(-q) = 180 - theta_c(q)
for qv in [0.2, 0.5, 1.3, 2.7]:
    a, b = theta_c_deg(qv), theta_c_deg(-qv)
    assert np.isclose(a + b, 180.0, atol=1e-8), (qv, a, b)
print("simetria theta_c(-q) = 180 - theta_c(q): verificada")

q_arr = np.linspace(-4, 4, 2000)
thc_arr = theta_c_deg(q_arr)

mpl.rcParams.update({"font.size": 12.5, "axes.linewidth": 1.05, "figure.dpi": 150})
fig, ax = plt.subplots(figsize=(8.4, 6.0))

ax.plot(q_arr, thc_arr, color="#2ca02c", lw=2.2)
ax.axhline(90, color="0.6", lw=1.0, ls="--")
ax.axvline(0, color="0.6", lw=1.0, ls="--")

ax.plot([q_ref], [thc_ref], "o", color="#d62728", ms=7, zorder=5)
ax.annotate(rf"$q={q_ref}$" "\n" rf"$\theta_c={thc_ref:.2f}^\circ$" "\n(figuras 1-3)",
            xy=(q_ref, thc_ref), xytext=(q_ref+0.55, thc_ref-14),
            fontsize=10, color="#d62728",
            arrowprops=dict(arrowstyle="-", color="#d62728", lw=0.9))

ax.plot([0], [90], "o", color="0.35", ms=6, zorder=5)
ax.annotate(r"$q\to 0$:  $\theta_c\to90^\circ$" "\n(plano ecuatorial, cap. 3)",
            xy=(0, 90), xytext=(-3.85, 62),
            fontsize=10, color="0.3",
            arrowprops=dict(arrowstyle="-", color="0.4", lw=0.9,
                             connectionstyle="arc3,rad=0.25"))

ax.set_xlabel(r"carga de la partícula de prueba $q$")
ax.set_ylabel(r"$\theta_c$ (grados)")
ax.set_title(r"Semiángulo del cono invariante $\theta_c$ vs. carga $q$  (ec. 4.19-4.20)"
             "\n" rf"$\cos\theta_c=-qQ_m/\mathcal{{J}}(q)$, $\mathcal{{J}}(q)=\sqrt{{K^2+q^2Q_m^2}}$"
             rf"  ($K={K}$, $Q_m={Qm}$)", fontsize=12.2)
ax.set_ylim(0, 180)
ax.set_yticks([0, 45, 90, 135, 180])
ax.grid(alpha=0.3)

fig.tight_layout()
out_png = "/home/claude/tesina/plots/theta_c_vs_q.png"
out_pdf = "/home/claude/tesina/plots/theta_c_vs_q.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
