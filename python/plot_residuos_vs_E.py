#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 3 (capitulo 6, recomendacion #3): los tres residuos Res_-, Res_+,
Res_++ (ecs. 6.37-6.39) que pesan la contribucion de cada horizonte a
dt/dlambda, en funcion de la energia especifica E de la particula de
prueba, a Qe, M, Q, gamma fijos (parametros de referencia del proyecto).

Res_i mide, esencialmente, cuanto "acelera o frena" el tiempo coordenado t
(respecto al tiempo de Mino lambda) la cercania al horizonte r_i: un
residuo positivo hace que dt/dlambda -> +infinito al acercarse por un lado
y -infinito por el otro (polo simple estandar), y su magnitud fija que tan
abrupta es esa divergencia.

Se verifica que Res_i(E) es exactamente LINEAL en E (ya que N(r_i) =
3 r_gamma r_i^2 (E r_i^2 - q Qe r_i) es lineal en E para r_i fijo, y D'(r_i)
no depende de E) -- se confirma numericamente ajustando una recta a cada
curva y verificando que el residuo del ajuste es ~0 a precision de maquina.
Tambien se marca el valor E=0.85 usado en las Figuras 2 y 4 de este
capitulo.

Tipografia: texto plano en Garamond, matematica en mathtext sin cambios,
sin grillas.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import matplotlib as mpl

_GARAMOND_REGULAR = "/home/claude/.fonts/EBGaramond-Variable.ttf"
_GARAMOND_ITALIC = "/home/claude/.fonts/EBGaramond-Italic-Variable.ttf"
for _path in (_GARAMOND_REGULAR, _GARAMOND_ITALIC):
    try:
        fm.fontManager.addfont(_path)
    except FileNotFoundError:
        pass

M, Q, gamma = 1.0, 0.8, 0.05
Qe, Qm = 0.48, 0.64
q = 0.5
E_ref = 0.85

coeffs_hor = [-gamma, 1, -2*M, Q**2]
horizons = np.sort(np.roots(coeffs_hor).real)
rm, rp, rpp = horizons

r_gamma = 1/(3*gamma)


def Res_m(E):
    return -3*r_gamma*rm**3*(E*rm - q*Qe)/((rp - rm)*(rpp - rm))


def Res_p(E):
    return 3*r_gamma*rp**3*(E*rp - q*Qe)/((rp - rm)*(rpp - rp))


def Res_pp(E):
    return -3*r_gamma*rpp**3*(E*rpp - q*Qe)/((rpp - rm)*(rpp - rp))


E_arr = np.linspace(0.2, 2.0, 400)

# --- verificacion: Res_i(E) es exactamente lineal en E ---
for name, fn in [("Res(r-)", Res_m), ("Res(r+)", Res_p), ("Res(r++)", Res_pp)]:
    vals = fn(E_arr)
    slope, intercept = np.polyfit(E_arr, vals, 1)
    fit = slope*E_arr + intercept
    maxres = np.max(np.abs(vals - fit))
    print(f"{name}: ajuste lineal, residuo maximo = {maxres:.3e}")
    assert maxres < 1e-9
print("confirmado: los tres residuos son funciones EXACTAMENTE lineales de E,")
print("consistente con N(r_i) lineal en E y D'(r_i) independiente de E.")

Rm_ref, Rp_ref, Rpp_ref = Res_m(E_ref), Res_p(E_ref), Res_pp(E_ref)
print(f"en E={E_ref}: Res(r-)={Rm_ref:.6f}  Res(r+)={Rp_ref:.6f}  Res(r++)={Rpp_ref:.6f}")

mpl.rcParams.update({
    "font.size": 12.0,
    "figure.dpi": 150,
    "font.family": "EB Garamond",
})

fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.8), sharex=True)

for ax, fn, ref, name, col in zip(
        axes, [Res_m, Res_p, Res_pp], [Rm_ref, Rp_ref, Rpp_ref],
        [r"$\mathrm{Res}(r_-)$", r"$\mathrm{Res}(r_+)$", r"$\mathrm{Res}(r_{++})$"],
        ["#9467bd", "#1f77b4", "#2ca02c"]):
    vals = fn(E_arr)
    ax.plot(E_arr, vals, color=col, lw=1.8)
    ax.axhline(0, color="0.8", lw=0.7)
    ax.plot([E_ref], [ref], "o", color="black", ms=6, zorder=5)
    ax.annotate(rf"$E={E_ref}$" "\n" rf"${ref:.3f}$", xy=(E_ref, ref),
                xytext=(8, 8), textcoords="offset points", fontsize=9.3)
    ax.set_xlabel(r"$E$")
    ax.set_title(name, fontsize=13.0)

axes[0].set_ylabel("residuo")

fig.suptitle(r"Residuos $\mathrm{Res}_i$ en los tres horizontes vs. energía $E$  "
             rf"($q={q}$, $Q_e={Qe}$, $\gamma={gamma}$)", fontsize=14.4, y=1.03)
fig.tight_layout()
out_png = "/home/claude/tesina/plots/residuos_vs_E.png"
out_pdf = "/home/claude/tesina/plots/residuos_vs_E.pdf"
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
