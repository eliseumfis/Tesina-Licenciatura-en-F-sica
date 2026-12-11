#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figura 6.2 corregida (capitulo 6): coordenada t(lambda) para el regimen de rebote E=0.8.

Diferencias con la version anterior (plot_figuras_capitulo6.py, make_figura_6_2):
  - t(lambda) ya NO se integra de corrido a traves de los horizontes. En cada cruce
    t -> +-infinito (polo simple de dt/dlambda, divergencia logaritmica), asi que la
    curva se CORTA en cada cruce y en cada tramo entre cruces t queda definido salvo
    una constante aditiva. Convencion: t = 0 en el punto medio (en lambda) de cada
    tramo; para los tramos exteriores ese punto medio es el punto de retorno r2.
  - Cada cruce de horizonte se marca con una linea vertical punteada.
  - Se sombrean los tramos con r < r_+.
  - Sin titulos internos (la informacion va en el caption) y sin grilla.

Integracion radial: r'' = P5'(r)/2 en tiempo de Mino (nunca r' = +-sqrt(P5)), igual
que en el script original. dt/dlambda = (E r^2 - q Qe r)/B(r) (ec. dtdlambda).
Para t se integra dt/dlambda en una malla agrupada hacia los extremos de cada tramo
(donde esta el polo), con regla de Simpson acumulada.

Uso:  python fig6_2_t_lambda_corregida.py
Salida: graficos/t_maquilleitor_corregida.{pdf,png}
"""
import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from scipy.integrate import solve_ivp, cumulative_simpson
from scipy.optimize import brentq

# ---------------- parametros (por defecto de la tesina) ----------------
M, Q, gam = 1.0, 0.8, 0.05
Qe, Qm = 0.48, 0.64
m, q, K = 1.0, 0.5, 4.0
E = 0.80
assert abs(Qe**2 + Qm**2 - Q**2) < 1e-12

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(os.path.dirname(HERE), "gráficos")
os.makedirs(OUT_DIR, exist_ok=True)

# ---------------- estilo ----------------
for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
    p = os.path.join(HERE, "fonts", f)
    if os.path.exists(p):
        fm.fontManager.addfont(p)
mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 12,
                     "axes.linewidth": 0.9, "figure.dpi": 150})

# ---------------- fisica ----------------
B = lambda r: 1 - 2*M/r + Q**2/r**2 - gam*r
rm, rp, rpp = np.sort(np.roots([-gam, 1.0, -2*M, Q**2]).real)
P5c = np.array([m**2*gam, E**2 - m**2, 2*m**2*M + K**2*gam - 2*E*q*Qe,
                q**2*Qe**2 - m**2*Q**2 - K**2, 2*M*K**2, -K**2*Q**2])
dP5c = np.polyder(P5c)
roots = np.roots(P5c)
tp = np.sort(roots[(abs(roots.imag) < 1e-9) & (roots.real > 0)].real)
r1, r2 = tp[0], tp[1]          # rebote interior (apenas dentro de r_-) y exterior
dtdl = lambda r: (E*r**2 - q*Qe*r) / B(r)

print(f"horizontes r-={rm:.6f} r+={rp:.6f} r++={rpp:.6f}")
print(f"retornos r1={r1:.6f} (r1<r-: {r1 < rm}) r2={r2:.6f}")

# ---------------- orbita r(lambda): 4 medios periodos desde r1 ----------------
rhs = lambda l, y: [y[1], 0.5*np.polyval(dP5c, y[0])]
ev = lambda l, y: y[1]
pieces, lam0, y0, s = [], 0.0, [r1, 0.0], +1
for _ in range(4):
    sol = solve_ivp(rhs, [lam0, lam0 + 40], [y0[0], s*1e-9], rtol=1e-12, atol=1e-14,
                    dense_output=True, events=ev, max_step=0.005)
    te = sol.t_events[0][sol.t_events[0] > lam0 + 1e-3][0]
    pieces.append((lam0, te, sol.sol))
    lam0, y0, s = te, [sol.sol(te)[0], 0.0], -s
lam_end = lam0

def r_of(l):
    l = np.atleast_1d(l)
    out = np.empty_like(l, dtype=float)
    for a, b, so in pieces:
        k = (l >= a) & (l <= b)
        if k.any():
            out[k] = so(l[k])[0]
    return out

# ---------------- cruces de horizonte ----------------
lg = np.linspace(0, lam_end, 400001)
rg = r_of(lg)
cross = []
for rh, name in ((rm, "r_-"), (rp, "r_+")):
    g = rg - rh
    idx = np.where(np.sign(g[1:]) != np.sign(g[:-1]))[0]
    for i in idx:
        cross.append((brentq(lambda l: r_of(l)[0] - rh, lg[i], lg[i+1], xtol=1e-14), name))
cross.sort()
print("cruces:", [(f"{l:.6f}", n) for l, n in cross])

# ---------------- t(lambda) por tramos ----------------
bounds = [0.0] + [c[0] for c in cross] + [lam_end]
segs = []
for a, b in zip(bounds[:-1], bounds[1:]):
    if b - a < 1e-2:        # tramos diminutos con r<r_- (rebote en r1): no se grafican
        continue
    mid = 0.5*(a + b)
    # malla agrupada hacia los extremos (polos) con distancia minima ~1e-7
    u = np.linspace(-1, 1, 6001)
    eps = 1e-7
    w = np.sign(u)*(1 - (eps/(0.5*(b - a)))**np.abs(u))      # w in (-1,1), denso en +-1
    w = np.unique(np.concatenate([w, [0.0]]))
    l = mid + 0.5*(b - a)*w
    r = r_of(l)
    f = dtdl(r)
    t = cumulative_simpson(f, x=l, initial=0.0)
    t -= np.interp(mid, l, t)                        # t = 0 en el punto medio del tramo
    segs.append((l, r, f, t, a, b))

# chequeo: derivada numerica vs formula, lejos de los polos
errs = []
for l, r, f, t, a, b in segs:
    k = np.abs(B(r)) > 0.05
    d = np.gradient(t, l)
    errs.append(np.max(np.abs(d[k] - f[k]) / np.max(np.abs(f[k]))))
print(f"error relativo max derivada numerica vs formula (|B|>0.05): {max(errs):.1e}")

# ---------------- figura ----------------
fig, (ax, ax2) = plt.subplots(2, 1, figsize=(8.2, 7.4), sharex=True,
                              gridspec_kw={"height_ratios": [1.0, 1.05], "hspace": 0.08})
TLIM = 45.0
dentro = rg < rp
for axx in (ax, ax2):
    axx.fill_between(lg, 0, 1, where=dentro, transform=axx.get_xaxis_transform(),
                     color="tab:purple", alpha=0.10, lw=0)
    for lc, name in cross:
        axx.axvline(lc, color="0.35", ls=":", lw=0.9)

for i, (l, r, f, t, a, b) in enumerate(segs):
    ax.plot(l, t, color="black", lw=1.5, label=r"$t(\lambda)$ por cuadratura" if i == 0 else None)
ax.set_ylim(-TLIM, TLIM)
ax.set_ylabel(r"$t(\lambda)$  (salvo constante en cada tramo)")

# etiquetas de los cruces (agrupando los dos cruces de r_- casi coincidentes)
done = []
for lc, name in cross:
    if any(abs(lc - d) < 0.02 for d in done):
        continue
    near = [n for c, n in cross if abs(c - lc) < 0.02]
    lab = rf"${name}$" + (r" (×2)" if len(near) == 2 else "")
    if lc > lam_end - 0.15:   # junto al borde derecho: etiqueta a la izquierda de la linea
        ax.text(lc - 0.02, TLIM*0.86, lab, fontsize=10, color="0.25", ha="right")
    else:
        ax.text(lc + 0.02, TLIM*0.86, lab, fontsize=10, color="0.25")
    done.append(lc)

# leyenda: curva + sombreado
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color="black", lw=1.5, label=r"$t(\lambda)$ por cuadratura"),
                   Patch(color="tab:purple", alpha=0.18, label=r"tramos con $r<r_+$"),
                   Line2D([], [], color="0.35", ls=":", lw=0.9, label="cruce de horizonte")],
          fontsize=9.5, loc="lower right", frameon=True)

# panel inferior: dt/dlambda, formula vs derivada numerica
lf = np.linspace(0, lam_end, 200001)
ax2.plot(lf, dtdl(r_of(lf)), color="black", lw=1.6, label=r"$(Er^2-qQ_er)/B(r)$")
for i, (l, r, f, t, a, b) in enumerate(segs):
    ax2.plot(l, np.gradient(t, l), color="tab:red", lw=1.0, ls="--",
             label=r"derivada numérica de $t(\lambda)$" if i == 0 else None)
ax2.set_yscale("symlog", linthresh=1.0)
ax2.set_ylim(-2e4, 2e4)
ax2.axhline(0, color="0.5", lw=0.6)
ax2.set_xlim(0, lam_end)
ax2.set_xlabel(r"$\lambda$  (tiempo de Mino)")
ax2.set_ylabel(r"$dt/d\lambda$  (escala symlog)")
ax2.legend(fontsize=9.5, loc="upper right", frameon=True)

for ext in ("pdf", "png"):
    out = os.path.join(OUT_DIR, f"t_maquilleitor_corregida.{ext}")
    fig.savefig(out, bbox_inches="tight", dpi=200)
    print("guardado:", out)
