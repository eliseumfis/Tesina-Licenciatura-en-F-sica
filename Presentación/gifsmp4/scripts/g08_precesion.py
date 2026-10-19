from comun import *

Qv, gv, Jv, qv = 0.3, 0.001, 3.6, 0.0
kw = dict(q=qv, Qe=Qv, Q=Qv, g=gv)
r0 = 9.1557
rper = 7.0
E = Vpm(rper, Jv, **kw)[0]
roots = sorted(x.real for x in np.roots(P5coef(E, Jv, **kw)) if abs(x.imag) < 1e-8)
rapo = [x for x in roots if x > r0][0]
print("E =", E, " periastro/apoastro =", rper, rapo)
lam, r = integra_radial(E, Jv, rper, 26.0, sgn=+1, npts=30000, **kw)
ph = Jv*lam                       # ecuatorial (Qm=0): dphi/dlam = J
X, Y = r*np.cos(ph), r*np.sin(ph)
# periastros: mínimos locales de r
imin = [i for i in range(1, len(r)-1) if r[i] < r[i-1] and r[i] <= r[i+1]]
imin = [0] + imin
dphi_num = np.diff(ph[imin]) - 2*np.pi
print("Delta phi numérico por período radial:", dphi_num[:3], "(epicíclico, ecc->0: 5.2106)")

fig = plt.figure(figsize=(11, 5.6))
a1 = fig.add_axes([0.02, 0.04, 0.50, 0.78])
a2 = fig.add_axes([0.60, 0.15, 0.37, 0.62])
fig.suptitle(r"$\Delta\varphi=2\pi\left(\dfrac{J}{r_0^{2}\sqrt{-\mathcal{R}''(r_0)/2}}-1\right)$", fontsize=21, y=0.97)
nfr = 180
idx = np.linspace(10, len(lam) - 1, nfr).astype(int)
a_ = np.linspace(0, 2*np.pi, 300)
rr = np.linspace(3, 45, 800)
V = Vpm(rr, Jv, **kw)[0]

def frame(i):
    j = idx[i]
    a1.cla(); a2.cla()
    a1.plot(X[:j], Y[:j], color=AZUL, lw=1.2)
    a1.plot(X[j], Y[j], "o", color=AZUL, ms=7)
    a1.plot(0, 0, "o", color="k", ms=9)
    a1.plot(r0*np.cos(a_), r0*np.sin(a_), ":", color=GRIS, lw=1)
    pk = [k for k in imin if k <= j]
    for n, k in enumerate(pk):
        a1.plot([0, X[k]], [0, Y[k]], color=ROJO, lw=0.8, alpha=0.5)
        a1.plot(X[k], Y[k], "o", color=ROJO, ms=6)
        a1.text(1.12*X[k], 1.12*Y[k], str(n), color=ROJO, fontsize=12, ha="center", va="center")
    a1.set_xlim(-15, 15); a1.set_ylim(-15, 15); a1.set_aspect("equal"); a1.set_axis_off()
    a1.text(-15, -15, "periastros sucesivos (rojo)", fontsize=13, color=ROJO)
    a2.plot(rr, V, color=NEGRO, lw=2)
    a2.axhline(E, color=AZUL, lw=1.5)
    a2.axvspan(4.454, 36.918, color=AZUL, alpha=0.06, lw=0)
    a2.plot(r[j], E, "o", color=AZUL, ms=7)
    for x, c, lab in [(4.454, ROJO, "4.45"), (r0, VERDE, "9.16"), (36.918, ROJO, "36.92")]:
        a2.plot(x, Vpm(x, Jv, **kw)[0], "o", color=c, ms=6)
        a2.annotate(lab, (x, Vpm(x, Jv, **kw)[0]), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=11, color=c)
    a2.set_xlim(3, 45); a2.set_ylim(0.935, 0.962)
    a2.set_xlabel(r"$r/M$"); a2.set_ylabel(r"$V_+(r)$")
    a2.set_title("ventana de estabilidad", fontsize=14)
    a2.text(0.97, 0.05, r"$Q=0.3,\ \gamma=0.001,\ J=3.6,\ q=0$", transform=a2.transAxes, ha="right", fontsize=12)
    a2.text(0.97, 0.16, rf"esta órbita: $\Delta\varphi={dphi_num.mean():.2f}$ rad;  fórmula ($e\to0$): $5.21$ rad", transform=a2.transAxes, ha="right", fontsize=12, color=ROJO)

guarda_gif(fig, frame, nfr, "G08_precesion_periastro.gif", fps=18, dpi=95)
