#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 2 (capitulo 6, recomendacion #2): perfil de dt/dlambda(r) -- la tasa
de avance del tiempo coordenado t respecto al tiempo de Mino lambda, como
funcion racional de r sola (ecs. 6.15-6.18), con sus tres polos simples
exactamente en los horizontes r_-, r_+, r_++ (dilatacion/contraccion
temporal del tiempo de Mino cerca de cada horizonte).

Se verifica numericamente que la forma racional cruda:

  dt/dlambda = N(r)/D(r),  N(r)=3 r_gamma r^2 (E r^2 - q Qe r)  (ec. 6.18)
  D(r) = (r-r_-)(r-r_+)(r_++-r)                                 (ec. 6.16)

coincide EXACTAMENTE (a precision de maquina) con la descomposicion en
fracciones parciales:

  dt/dlambda = Q(r) + Res_-/(r-r_-) + Res_+/(r-r_+) + Res_++/(r-r_++)  (ec. 6.40)
  Q(r) = -3 r_gamma [E r + E S1 - q Qe]                                (ec. 6.30)
  Res_i = N(r_i)/D'(r_i)                                               (ec. 6.32/6.37-6.39)

IMPORTANTE -- convencion de signo de D(r): la tesis define D(r) =
(r-r_-)(r-r_+)(r_++-r) (notese el ULTIMO factor invertido, r_++ menos r, no
r menos r_++). Un primer intento de verificacion con D(r)=(r-r_-)(r-r_+)(r-r_++)
(los tres factores en el mismo orden) dio residuos con el signo global
opuesto al de las ecs. 6.37-6.39 -- se detecto y corrigio numericamente
antes de fijar esta figura, revisando la ec. 6.16 con cuidado.

Con E=0.85 (misma energia que se usa en la Figura 4 de este capitulo, para
consistencia), se ve que dt/dlambda cambia de signo varias veces al cruzar
cada polo -- el "avance" de t en tiempo de Mino no es monotono en r, aunque
SI lo es en lambda a lo largo de una orbita fisica acotada (donde r nunca
cruza ningun horizonte).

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
E = 0.85

coeffs_hor = [-gamma, 1, -2*M, Q**2]
horizons = np.sort(np.roots(coeffs_hor).real)
rm, rp, rpp = horizons
print(f"horizontes: r-={rm:.6f}  r+={rp:.6f}  r++={rpp:.6f}")

r_gamma = 1/(3*gamma)
S1 = rm + rp + rpp


def Dcal(r):
    return (r - rm)*(r - rp)*(rpp - r)


def Dcalp(r):
    return (r - rp)*(rpp - r) + (r - rm)*(rpp - r) - (r - rm)*(r - rp)


def Ncal(r):
    return 3*r_gamma*r**2*(E*r**2 - q*Qe*r)


def dtdlam_raw(r):
    return Ncal(r)/Dcal(r)


Res_m = Ncal(rm)/Dcalp(rm)
Res_p = Ncal(rp)/Dcalp(rp)
Res_pp = Ncal(rpp)/Dcalp(rpp)
print(f"residuos: Res(r-)={Res_m:.6f}  Res(r+)={Res_p:.6f}  Res(r++)={Res_pp:.6f}")

# checkpoint contra las formulas cerradas ecs. 6.37-6.39
Res_m_eq = -3*r_gamma*rm**3*(E*rm - q*Qe)/((rp - rm)*(rpp - rm))
Res_p_eq = 3*r_gamma*rp**3*(E*rp - q*Qe)/((rp - rm)*(rpp - rp))
Res_pp_eq = -3*r_gamma*rpp**3*(E*rpp - q*Qe)/((rpp - rm)*(rpp - rp))
for name, direct, eq in [("Res(r-)", Res_m, Res_m_eq), ("Res(r+)", Res_p, Res_p_eq),
                          ("Res(r++)", Res_pp, Res_pp_eq)]:
    print(f"{name}: directo={direct:.10f}  ec.6.37-39={eq:.10f}  diff={abs(direct-eq):.3e}")
    assert abs(direct - eq) < 1e-8


def dtdlam_partial(r):
    Qr = -3*r_gamma*(E*r + E*S1 - q*Qe)
    return Qr + Res_m/(r - rm) + Res_p/(r - rp) + Res_pp/(r - rpp)


r_test = np.array([0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 16.0, 20.0, 30.0])
raw = dtdlam_raw(r_test)
part = dtdlam_partial(r_test)
maxdiff = np.max(np.abs(raw - part))
print(f"diferencia maxima raw vs. fracciones parciales (11 puntos de prueba): {maxdiff:.3e}")
assert maxdiff < 1e-8
print("confirmado: N(r)/D(r) == fracciones parciales (ec. 6.40) a precision de maquina.")

# --- graficar por tramos, evitando los polos ---
eps = 1e-3
segments = [
    (0.15, rm - eps),
    (rm + eps, rp - eps),
    (rp + eps, rpp - eps),
    (rpp + eps, 30.0),
]

mpl.rcParams.update({
    "font.size": 12.0,
    "figure.dpi": 150,
    "font.family": "EB Garamond",
})

fig, ax = plt.subplots(figsize=(9.4, 6.4))
ax.axhline(0, color="0.75", lw=0.8)
for lo, hi in segments:
    rs = np.linspace(lo, hi, 3000)
    ax.plot(rs, dtdlam_raw(rs), color="#2ca02c", lw=1.4)

for rh, lbl in [(rm, r"$r_-$"), (rp, r"$r_+$"), (rpp, r"$r_{++}$")]:
    ax.axvline(rh, color="#d62728", lw=1.0, ls="--", alpha=0.75)
    ax.annotate(lbl, xy=(rh, 1), xycoords=("data", "axes fraction"),
                xytext=(3, -14), textcoords="offset points", fontsize=11.5, color="#d62728")

ax.set_ylim(-400, 400)
ax.set_xlim(0.15, 30)
ax.set_xlabel(r"$r$")
ax.set_ylabel(r"$dt/d\lambda$")
ax.set_title(r"Perfil de $dt/d\lambda(r)$: polos simples en los tres horizontes  "
             "\n" rf"($E={E}$, $q={q}$, $M={M}$, $Q={Q}$, $\gamma={gamma}$)", fontsize=13.4)

fig.tight_layout()
out_png = "/home/claude/tesina/plots/dt_dlambda_horizontes.png"
out_pdf = "/home/claude/tesina/plots/dt_dlambda_horizontes.pdf"
fig.savefig(out_png, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print("guardado:", out_png)
print("guardado:", out_pdf)
