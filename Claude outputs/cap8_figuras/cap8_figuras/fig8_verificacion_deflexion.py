#!/usr/bin/env python3
"""
Figura 8 -- Verificación cruzada de la fórmula cerrada de deflexión delta_phi(b)
(integral elíptica F(psi,k), ecuación boxed 8.def) contra la cuadratura numérica
directa de la integral original (regularizada con el cambio r=r_D+t^2 para
eliminar la singularidad de raíz cuadrada en el punto de retorno, exactamente
como en verify10b_deflection_fixed_integration.py).

Panel superior: ambas curvas superpuestas (deben ser indistinguibles).
Panel inferior: diferencia absoluta |cerrada - numerica| en escala log.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fig8_common"))
import numpy as np
import matplotlib.pyplot as plt
from scipy import integrate
from style import setup_style, no_grid, fix_log_minus, save_fig
from physics import deflection_angle, find_bC, P4

setup_style()

M, Q, gamma, E, q = 1.0, 0.3, 0.001, 1.0, 0.15
bC = find_bC(E, None, q, Q, gamma, M, b_lo=3.0, b_hi=10.0)

bs = np.linspace(bC * 1.02, bC * 4.0, 60)
dphi_formula, dphi_numeric = [], []
for b in bs:
    J = b * E
    dphi, roots = deflection_angle(b, E, J, q, Q, gamma, M)
    rD = roots[0]

    def integrand(t):
        r = rD + t**2
        p4 = P4(r, b, E, J, q, Q, gamma, M)
        return 2 * t / np.sqrt(np.clip(p4, 1e-300, None))

    I, _ = integrate.quad(integrand, 0, 2000, limit=2000, epsabs=1e-13, epsrel=1e-13)
    dphi_num = 2 * b * I - np.pi

    dphi_formula.append(dphi)
    dphi_numeric.append(dphi_num)

dphi_formula = np.array(dphi_formula)
dphi_numeric = np.array(dphi_numeric)
diff = np.abs(dphi_formula - dphi_numeric)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.4, 6.6), sharex=True,
                                gridspec_kw={"height_ratios": [2.2, 1]})

ax1.plot(bs, dphi_formula, color="#1a3f6b", lw=2.4, label=r"forma cerrada, $F(\psi,k)$ (ec. 8.def)")
ax1.plot(bs, dphi_numeric, "o", color="#c0392b", ms=3.5, mfc="none",
         label="cuadratura numérica directa")
ax1.set_ylabel(r"$\delta\varphi$")
ax1.legend(loc="upper right", frameon=False)
ax1.set_title("Verificación: deflexión cerrada vs. cuadratura numérica\n"
              fr"($M=1,\ Q=0.3,\ \gamma=0.001,\ q={q},\ E=1$)")

ax2.semilogy(bs, diff, color="#555555")
fix_log_minus(ax2)
ax2.set_xlabel(r"$b/M$")
ax2.set_ylabel(r"$|\delta\varphi_{\rm cerrada}-\delta\varphi_{\rm num}|$")

for ax in (ax1, ax2):
    no_grid(ax)
fig.tight_layout()

base = "/mnt/user-data/outputs/cap8_figuras/fig8_verificacion_deflexion"
pdf_path, png_path = save_fig(fig, base)
print("guardado:", pdf_path)
print("max diff:", diff.max(), " mean diff:", diff.mean())
