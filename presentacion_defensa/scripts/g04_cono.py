from comun import *
from mpl_toolkits.mplot3d import Axes3D  # noqa

g, qq, K = 0.005, -6.5, 7.75
E = Vpm(7.45, K, q=qq, g=g)[0]
Jc = np.hypot(K, qq*Qm)
thc = np.arccos(-qq*Qm/Jc)
lam, rl = integra_radial(E, K, 7.45, 4.0, sgn=+1, npts=12000, q=qq, g=g)
print("E=", E, "theta_c=", np.degrees(thc), "r in", rl.min(), rl.max())
alpha = Jc*lam                         # en el marco alineado con J: dphi'/dlam = Jcal
X = rl*np.sin(thc)*np.cos(alpha)
Y = rl*np.sin(thc)*np.sin(alpha)
Z = rl*np.cos(thc)

fig = plt.figure(figsize=(9, 7))
ax = fig.add_subplot(111, projection="3d")
fig.subplots_adjust(left=0, right=1, bottom=0, top=0.90)
fig.suptitle(r"$\vec{\mathcal{J}}=\vec L-qQ_m\hat r,\qquad \cos\theta_c=-\dfrac{qQ_m}{\sqrt{K^2+q^2Q_m^2}}$",
             fontsize=20, y=0.97)

# superficie del cono
u = np.linspace(0, 2*np.pi, 60)
s = np.linspace(0, 15.5, 20)
U, S = np.meshgrid(u, s)
CX, CY, CZ = S*np.sin(thc)*np.cos(U), S*np.sin(thc)*np.sin(U), S*np.cos(thc)
nfr = 140
idx = np.linspace(30, len(lam) - 1, nfr).astype(int)

def frame(i):
    ax.cla()
    ax.plot_surface(CX, CY, CZ, color=AZUL, alpha=0.07, linewidth=0, shade=False)
    for k in range(0, 60, 6):
        ax.plot(CX[:, k], CY[:, k], CZ[:, k], color=AZUL, lw=0.4, alpha=0.35)
    ax.quiver(0, 0, 0, 0, 0, 17, color=NEGRO, lw=2, arrow_length_ratio=0.08)
    ax.text(0, 0, 18, r"$\vec{\mathcal{J}}$", fontsize=20, ha="center")
    # agujero negro
    uu, vv = np.mgrid[0:2*np.pi:20j, 0:np.pi:10j]
    rh = 1.62
    ax.plot_surface(rh*np.cos(uu)*np.sin(vv), rh*np.sin(uu)*np.sin(vv), rh*np.cos(vv), color="k", shade=False)
    j = idx[i]
    ax.plot(X[:j], Y[:j], Z[:j], color=ROJO, lw=1.3)
    ax.plot([X[j]], [Y[j]], [Z[j]], "o", color=ROJO, ms=7)
    ax.plot([0, X[j]], [0, Y[j]], [0, Z[j]], color=GRIS, lw=0.8, ls="--")
    ax.set_xlim(-13, 13); ax.set_ylim(-13, 13); ax.set_zlim(0, 16)
    ax.set_box_aspect((1, 1, 0.62), zoom=1.45)
    ax.view_init(elev=18 + 6*np.sin(2*np.pi*i/nfr), azim=-60 + 360*i/nfr)
    ax.set_axis_off()
    ax.text2D(0.03, 0.06, rf"$\theta_c={np.degrees(thc):.1f}^\circ$" + "\n"
              + r"$q=-6.5,\ K=7.75,\ Q_m=0.64,\ \gamma=0.005$", transform=ax.transAxes, fontsize=14)
    ax.text2D(0.97, 0.06, "la partícula nunca\nabandona el cono", transform=ax.transAxes,
              fontsize=14, ha="right", color=ROJO)

guarda_gif(fig, frame, nfr, "G04_cono_de_Poincare.gif", fps=18, dpi=90)
