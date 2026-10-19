from comun import *
from scipy.optimize import minimize_scalar

K = 4.0
rm_, rp_, rpp_ = horizontes()
r = np.linspace(rp_ + 1e-4, rpp_ - 1e-4, 2000)
Vp, Vm = Vpm(r, K)
res = minimize_scalar(lambda x: -Vpm(x, K)[0], bounds=(2, 6), method="bounded")
rU, EU = res.x, -res.fun
print("rU, EU =", rU, EU)

Es = np.concatenate([np.linspace(0.70, 1.02, 80), np.full(8, 1.02), np.linspace(1.02, 0.70, 50)])

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 5), gridspec_kw={"width_ratios": [1.25, 1]})
fig.subplots_adjust(left=0.07, right=0.97, bottom=0.14, top=0.76, wspace=0.27)
fig.suptitle(r"$\dot r^{2}=[E-V_+(r)][E-V_-(r)],\qquad V_\pm=\dfrac{qQ_e}{r}\pm\sqrt{B(r)\left(m^2+\dfrac{K^2}{r^2}\right)}$",
             fontsize=18, y=0.985)
rr = np.linspace(0.2, 19, 3000)

def regimen(E):
    if abs(E - EU) < 4e-3:
        return "III. crítica: órbita circular inestable", ROJO
    if E < EU:
        return "I/II. ligada (interior) y dispersión (exterior)", AZUL
    return "IV. captura: no hay punto de retorno", VERDE

def frame(i):
    E = Es[i]
    a1.cla(); a2.cla()
    a1.plot(r, Vp, color=NEGRO, lw=2.2, label=r"$V_+(r)$")
    a1.plot(r, Vm, "--", color=GRIS, lw=1.5, label=r"$V_-(r)$")
    a1.fill_between(r, Vp, E, where=E >= Vp, color=AZUL, alpha=0.15, lw=0)
    txt, col = regimen(E)
    a1.axhline(E, color=col, lw=2)
    a1.plot(rU, EU, "o", color=ROJO, ms=7)
    a1.annotate(r"$r_U$", (rU, EU), xytext=(4, 8), textcoords="offset points", color=ROJO)
    for x in (rp_, rpp_):
        a1.axvline(x, color=GRIS, lw=0.8, ls=":")
    a1.text(rp_, -0.93, r" $r_+$", color=GRIS); a1.text(rpp_, -0.93, r"$r_{++}$ ", color=GRIS, ha="right")
    # puntos de retorno: raíces reales de P5 entre r+ y r++
    roots = np.roots(P5coef(E, K))
    tp = [x.real for x in roots if abs(x.imag) < 1e-7 and rp_ < x.real < rpp_]
    for x in tp:
        a1.plot(x, E, "o", color=col, ms=7, zorder=5)
    a1.set_xlim(0, 19); a1.set_ylim(-1.0, 1.15)
    a1.set_xlabel(r"$r/M$"); a1.set_ylabel(r"$V_\pm(r)$")
    a1.legend(loc="lower left", bbox_to_anchor=(0.30, 0.0), frameon=False, ncol=2)
    a1.text(0.0, 1.03, rf"$E={E:.3f}$   ·   {txt}", transform=a1.transAxes, ha="left", va="bottom", color=col, fontsize=14)
    # P5
    P = np.polyval(P5coef(E, K), rr)
    a2.axhline(0, color=GRIS, lw=0.8)
    a2.plot(rr, P, color=col, lw=2.2)
    a2.fill_between(rr, 0, P, where=(P > 0), color=col, alpha=0.15, lw=0)
    a2.axvspan(0, rp_, color=GRIS, alpha=0.08, lw=0)
    for x in tp:
        a2.plot(x, 0, "o", color=col, ms=6)
    a2.set_xlim(0, 8); a2.set_ylim(-60, 60)
    a2.text(rp_/2, -55, "interior\nde $r_+$", ha="center", fontsize=11, color=GRIS)
    a2.set_xlabel(r"$r/M$"); a2.set_ylabel(r"$\mathcal{P}_5(r)=(dr/d\lambda)^2$")
    a2.text(0.04, 0.95, r"zona física: $\mathcal{P}_5(r)\geq 0$", transform=a2.transAxes, va="top", fontsize=13)

guarda_gif(fig, frame, len(Es), "G03_potencial_efectivo_regimenes.gif")
