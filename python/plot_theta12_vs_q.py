#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 3 (capitulo 5, recomendacion #3): theta1(q), theta2(q) -- las dos
"tapas" de la banda de nutacion (ec. 5.6-5.7) -- en funcion de la carga q.

ATENCION -- resultado que conviene verificar antes de graficar (se hizo
numericamente abajo): con K y J FIJOS y DISTINTOS (los valores de
referencia del proyecto, K=4, J=3), el limite q->0 NO colapsa la banda a
theta=90 grados. En cambio converge a una banda fija
[arccos(-sqrt(K^2-J^2)/K), arccos(sqrt(K^2-J^2)/K)] = [131.41, 48.59]
grados. La razon fisica: cuando q=0, el vector de Poincare 𝒥 se reduce
exactamente al momento angular ordinario L (que en el caso neutro SI se
conserva como vector completo), y la banda [theta1,theta2] medida desde
el eje z es simplemente la nutacion aparente de una orbita PLANA (fija
en el plano perpendicular a L) cuando ese plano esta inclinado respecto
a z -- el mismo fenomeno geometrico que la Figura 3 del capitulo 4
(panel B), ahora tomado hasta su limite neutro. Esto es consistente
porque K,J fijos y distintos codifican precisamente esa inclinacion:
cos(angulo entre L y z) = J/K = 0.75 =/= 0.

La ec. 5.17 de la tesis, que afirma theta->pi/2 en el limite q->0, es el
caso particular K=J (orbita "compatible con el plano ecuatorial", el
mismo caso especial ya usado en el capitulo 3 para verificar
Theta(theta)|q=0,K=J=-J^2 cot^2(theta)). Se muestran AMBOS casos: el de
referencia K=4,J=3 (panel principal) y el caso especial K=J (panel
inset), para mostrar que la ec. 5.17 no es general sino que depende de
esa eleccion de K=J.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

Qm = 0.64
q_ref = 0.5


def theta12_deg(K, J, q):
    Jcal = np.sqrt(K**2 + q**2*Qm**2)
    xi0 = -q*Qm*J/Jcal**2
    Acal = K*np.sqrt(np.maximum(Jcal**2 - J**2, 0.0))/Jcal**2
    theta1 = np.degrees(np.arccos(np.clip(xi0 - Acal, -1, 1)))
    theta2 = np.degrees(np.arccos(np.clip(xi0 + Acal, -1, 1)))
    return theta1, theta2


# --- caso de referencia K=4, J=3 (fijos, no colapsa a 90) ---
K, J = 4.0, 3.0
th1_ref, th2_ref = theta12_deg(K, J, q_ref)
print(f"K={K}, J={J}, q={q_ref}: theta1={th1_ref:.6f}  theta2={th2_ref:.6f}")
assert np.isclose(th1_ref, 136.190025, atol=1e-3)
assert np.isclose(th2_ref, 52.957818, atol=1e-3)

th1_q0, th2_q0 = theta12_deg(K, J, 1e-9)
band_pred = np.sqrt(K**2 - J**2)/K
th1_pred = np.degrees(np.arccos(-band_pred))
th2_pred = np.degrees(np.arccos(band_pred))
print(f"limite q->0 (K!=J): theta1={th1_q0:.6f} (predicho {th1_pred:.6f})  "
      f"theta2={th2_q0:.6f} (predicho {th2_pred:.6f})")
assert np.isclose(th1_q0, th1_pred, atol=1e-4)
assert np.isclose(th2_q0, th2_pred, atol=1e-4)
print("confirmado: con K!=J fijos, el limite q->0 NO da 90 grados (banda ecuatorial),")
print("sino la banda fija de la orbita plana inclinada de la Fig. 3 del capitulo 4.")

# --- caso especial K=J: sí colapsa a 90 (ec. 5.17, y chequeo de cap. 3) ---
Ks = 4.0
th1_KJ0, th2_KJ0 = theta12_deg(Ks, Ks, 1e-9)
print(f"caso especial K=J={Ks}: limite q->0 da theta1={th1_KJ0:.6f}  theta2={th2_KJ0:.6f}  (deben ser 90)")
assert np.isclose(th1_KJ0, 90.0, atol=1e-4)
assert np.isclose(th2_KJ0, 90.0, atol=1e-4)

q_arr = np.linspace(1e-4, 4, 2000)
th1_arr, th2_arr = theta12_deg(K, J, q_arr)
th1_KJ_arr, th2_KJ_arr = theta12_deg(Ks, Ks, q_arr)

mpl.rcParams.update({"font.size": 12.3, "axes.linewidth": 1.05, "figure.dpi": 150})
fig, ax = plt.subplots(figsize=(8.8, 6.4))

ax.plot(q_arr, th1_arr, color="#1f77b4", lw=2.1, label=r"$\theta_1(q)$ (cota superior)")
ax.plot(q_arr, th2_arr, color="#d62728", lw=2.1, label=r"$\theta_2(q)$ (cota inferior)")
ax.axhline(90, color="0.65", lw=0.9, ls="--")
ax.axhline(th1_pred, color="#1f77b4", lw=0.9, ls=":", alpha=0.6)
ax.axhline(th2_pred, color="#d62728", lw=0.9, ls=":", alpha=0.6)

ax.plot([q_ref], [th1_ref], "o", color="#1f77b4", ms=7, zorder=5)
ax.plot([q_ref], [th2_ref], "o", color="#d62728", ms=7, zorder=5)
ax.annotate(rf"$q={q_ref}$: $[{th2_ref:.1f}^\circ,{th1_ref:.1f}^\circ]$" "\n(figuras anteriores)",
            xy=(q_ref, th1_ref), xytext=(q_ref + 0.35, th1_ref + 6),
            fontsize=9.6, color="0.2",
            arrowprops=dict(arrowstyle="-", color="0.4", lw=0.8))

ax.text(3.85, th1_pred + 2.5, rf"$q\to0$: ${th1_pred:.2f}^\circ$" "\n(NO $90^\circ$)",
        fontsize=9.3, color="#1f77b4", ha="right")
ax.text(3.85, th2_pred - 6.5, rf"$q\to0$: ${th2_pred:.2f}^\circ$" "\n(NO $90^\circ$)",
        fontsize=9.3, color="#d62728", ha="right")

ax.set_xlabel(r"carga de la partícula de prueba $q$")
ax.set_ylabel(r"$\theta_1,\theta_2$ (grados)")
ax.set_title(r"Banda de nutación $[\theta_2,\theta_1]$ vs. carga $q$  (ecs. 5.6-5.7)"
             "\n" rf"$K={K:.0f}$, $J={J:.0f}$, $Q_m={Qm}$ fijos: el límite $q\to0$"
             r" NO recupera el plano ecuatorial", fontsize=12.0)
ax.legend(loc="upper left", fontsize=9.8, framealpha=0.92)
ax.set_ylim(0, 180)
ax.set_yticks([0, 45, 90, 135, 180])
ax.grid(alpha=0.3)

# inset: caso especial K=J, que si colapsa a 90 (ec. 5.17)
axins = fig.add_axes([0.50, 0.33, 0.30, 0.26])
axins.plot(q_arr, th1_KJ_arr, color="#1f77b4", lw=1.6)
axins.plot(q_arr, th2_KJ_arr, color="#d62728", lw=1.6)
axins.axhline(90, color="0.55", lw=0.8, ls="--")
axins.set_title(rf"caso especial $K=J={Ks:.0f}$" "\n(ec. 5.17, cf. cap. 3)", fontsize=8.6)
axins.set_ylim(85, 180)
axins.tick_params(labelsize=7.5)
axins.set_xlabel("$q$", fontsize=8)

fig.tight_layout()
out_png = "/home/claude/tesina/plots/theta12_vs_q.png"
out_pdf = "/home/claude/tesina/plots/theta12_vs_q.pdf"
fig.savefig(out_png)
fig.savefig(out_pdf)
print("guardado:", out_png)
print("guardado:", out_pdf)
