from comun import *
from scipy.optimize import minimize_scalar, brentq

K, J = 4.0, 3.0
rm_, rp_, rpp_ = horizontes()
res = minimize_scalar(lambda x: -Vpm(x, K)[0], bounds=(2, 6), method="bounded", options={"xatol": 1e-12})
rU = res.x
EU = Vpm(rU, K)[0]
eps = 1e-7
casos = []
for E, c, lab in [(EU*(1 - eps), AZUL, r"$E=E_U(1-10^{-7})$: rebota y escapa"),
                  (EU*(1 + eps), ROJO, r"$E=E_U(1+10^{-7})$: es capturada")]:
    l, r = integra_radial(E, K, rpp_ - 1e-3, 30.0, sgn=-1, npts=15000, rmin=rp_ + 1e-3, rmax=rpp_)
    ph = phi_lambda(l, K, J)
    casos.append((r*np.cos(ph), r*np.sin(ph), l, r, c, lab))
    print(lab, "r min =", r.min(), "lam final =", l[-1])

fig = plt.figure(figsize=(12, 5.8))
ax = fig.add_axes([0.0, 0.03, 0.50, 0.76])
a2 = fig.add_axes([0.58, 0.14, 0.40, 0.62])
fig.suptitle(r"$E=E_U=V_+(r_U):\quad \mathcal{P}_5(r)\ \mathrm{tiene\ una\ raíz\ doble\ en}\ r_U\ \Rightarrow\ \mathrm{órbita\ circular\ inestable}$",
             fontsize=17, y=0.96)
nfr = 160
a_ = np.linspace(0, 2*np.pi, 300)
lmax = max(c[2][-1] for c in casos)

def frame(i):
    ax.cla(); a2.cla()
    lt = (i + 1)/nfr*lmax
    ax.plot(rU*np.cos(a_), rU*np.sin(a_), color=NARANJA, lw=1.2, ls="--", label=r"$r_U$")
    ax.fill(rp_*np.cos(a_), rp_*np.sin(a_), color="k", label=r"horizonte $r_+$")
    for X, Y, l, r, c, lab in casos:
        n = max(2, np.searchsorted(l, lt))
        ax.plot(X[:n], Y[:n], color=c, lw=1.6)
        ax.plot(X[n-1], Y[n-1], "o", color=c, ms=6)
        a2.plot(l[:n], r[:n], color=c, lw=2, label=lab)
    ax.set_xlim(-7, 7); ax.set_ylim(-7, 7); ax.set_aspect("equal"); ax.set_axis_off()
    ax.legend(loc="lower left", frameon=False, fontsize=12)
    a2.axhline(rU, color=NARANJA, ls="--", lw=1.2)
    a2.text(0.35*lmax, rU + 0.5, rf"$r_U={rU:.4f}$", color=NARANJA, ha="center")
    a2.axhline(rp_, color=GRIS, ls=":", lw=1)
    a2.set_xlim(0, lmax); a2.set_ylim(0, 18.5)
    a2.set_xlabel(r"$\lambda$  (tiempo de Mino)"); a2.set_ylabel(r"$r(\lambda)/M$")
    a2.legend(loc="upper right", frameon=False, fontsize=12)
    a2.text(0.02, 0.04, r"$K=4,\ J=3,\ E_U\approx0.9207$", transform=a2.transAxes, fontsize=12)

guarda_gif(fig, frame, nfr, "G11_orbita_critica_separatriz.gif", fps=18, dpi=95)
