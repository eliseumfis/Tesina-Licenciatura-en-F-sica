from comun import *
from scipy.optimize import minimize_scalar

K, J = 4.0, 3.0
rm_, rp_, rpp_ = horizontes()
res = minimize_scalar(lambda x: -Vpm(x, K)[0], bounds=(2, 6), method="bounded")
rU, EU = res.x, -res.fun

def raices(E):
    rr = np.roots(P5coef(E, K))
    return sorted(x.real for x in rr if abs(x.imag) < 1e-8)

# (a) ligada interior, E = 0.8
Ea = 0.8; ra = raices(Ea)
la, r_a = integra_radial(Ea, K, ra[1], 14.0, sgn=-1, npts=7000)
# (b) dispersión exterior, E = 0.8: desde el punto de retorno hacia r++ (y simetría)
lb, rb1 = integra_radial(Ea, K, ra[2], 2.0, sgn=+1, npts=3000, rmax=rpp_ - 1e-3)
lb_full = np.concatenate([-lb[::-1], lb[1:]]); r_b = np.concatenate([rb1[::-1], rb1[1:]])
lb_full = lb_full - lb_full[0]
# (c) casi crítica: E ligeramente bajo E_U, rama interior
Ec = EU*(1 - 2e-7); rc = raices(Ec)
r1c = [x for x in rc if rp_ < x < rU][-1]
lc, r_c = integra_radial(Ec, K, r1c, 26.0, sgn=-1, npts=9000)
# (d) captura, E = 0.96: entra desde r++ hasta r_-
Ed = 0.96
ld, r_d = integra_radial(Ed, K, rpp_ - 1e-3, 3.0, sgn=-1, npts=4000, rmin=rm_ + 0.05)
print("raíces E=0.8:", ra, " E_U=", EU, " r1c=", r1c)

def xy(l, r):
    ph = phi_lambda(l, K, J)
    return r*np.cos(ph), r*np.sin(ph)

datos = [xy(la, r_a), xy(lb_full, r_b), xy(lc, r_c), xy(ld, r_d)]
titulos = [r"I. Ligada / rebote  ($E=0.8<E_U$)", r"II. Dispersión  ($E=0.8<E_U$, rama exterior)",
           r"III. Casi crítica  ($E\simeq E_U\approx0.9207$)", r"IV. Captura  ($E=0.96>E_U$)"]
cols = [AZUL, MORADO, ROJO, VERDE]
lims = [3.0, 19, 3.6, 19]

fig, axs = plt.subplots(2, 2, figsize=(10, 9.8))
fig.subplots_adjust(left=0.04, right=0.98, bottom=0.03, top=0.855, wspace=0.08, hspace=0.18)
fig.suptitle(r"$\left(\dfrac{dr}{d\lambda}\right)^{2}=\mathcal{P}_5(r),\qquad (x,y)=(r\cos\varphi,\ r\sin\varphi)$",
             fontsize=20, y=0.995)
fig.text(0.5, 0.902, r"$M=1,\ Q_e=0.48,\ Q_m=0.64,\ \gamma=0.05,\ m=1,\ q=0.5,\ K=4,\ J=3$",
         ha="center", fontsize=13)
nfr = 150
t = np.linspace(0.02, 1, nfr)
a_ = np.linspace(0, 2*np.pi, 300)

def circ(ax, R, ls, lab=None):
    ax.plot(R*np.cos(a_), R*np.sin(a_), ls, color=GRIS, lw=1, label=lab)

def frame(i):
    for k, ax in enumerate(axs.flat):
        ax.cla()
        X, Y = datos[k]
        n = max(2, int(t[i]*len(X)))
        circ(ax, rm_, ":", r"$r_-$"); circ(ax, rp_, "--", r"$r_+$")
        if lims[k] > 10:
            circ(ax, rpp_, "-.", r"$r_{++}$")
        if k == 2:
            ax.plot(rU*np.cos(a_), rU*np.sin(a_), color=ROJO, lw=0.8, alpha=0.5)
        ax.plot(X[:n], Y[:n], color=cols[k], lw=1.4 if k in (0, 2) else 2)
        ax.plot(X[n-1], Y[n-1], "o", color=cols[k], ms=7)
        ax.plot(0, 0, "o", color="k", ms=3)
        L = lims[k]
        ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True); sp.set_color(GRIS); sp.set_linewidth(0.6)
        ax.set_title(titulos[k], fontsize=14, color=cols[k])
        if k == 0:
            ax.legend(loc="upper right", frameon=False, fontsize=11, handlelength=1.6)

guarda_gif(fig, frame, nfr, "G07_cuatro_regimenes_orbitas.gif", fps=18, dpi=90)
