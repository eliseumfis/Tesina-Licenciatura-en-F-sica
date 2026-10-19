from comun import *
from mpl_toolkits.mplot3d import Axes3D  # noqa

K = 4.0
qs_curve = np.linspace(-6, 6, 400)
thc_curve = np.degrees(np.arccos(-qs_curve*Qm/np.hypot(K, qs_curve*Qm)))
seq = np.concatenate([np.linspace(0, 6, 45), np.linspace(6, -6, 90), np.linspace(-6, 0, 45)])

fig = plt.figure(figsize=(11, 5.4))
ax = fig.add_axes([0.0, 0.02, 0.48, 0.80], projection="3d")
a2 = fig.add_axes([0.57, 0.14, 0.40, 0.66])
fig.suptitle(r"$\theta_c=\dfrac{\pi}{2}+\arctan\!\left(\dfrac{qQ_m}{K}\right)$", fontsize=21, y=0.97)
u = np.linspace(0, 2*np.pi, 60)
s = np.linspace(0, 1, 12)
U, S = np.meshgrid(u, s)

def frame(i):
    qv = seq[i]
    th = np.arccos(-qv*Qm/np.hypot(K, qv*Qm))
    ax.cla(); a2.cla()
    CX, CY, CZ = S*np.sin(th)*np.cos(U), S*np.sin(th)*np.sin(U), S*np.cos(th)
    col = AZUL if qv < 0 else (ROJO if qv > 0 else GRIS)
    ax.plot_surface(CX, CY, CZ, color=col, alpha=0.25, linewidth=0, shade=False)
    ax.plot(np.sin(th)*np.cos(u), np.sin(th)*np.sin(u), np.cos(th)*np.ones_like(u), color=col, lw=1.8)
    ax.quiver(0, 0, 0, 0, 0, 1.2, color=NEGRO, lw=2, arrow_length_ratio=0.08)
    ax.text(0, 0, 1.3, r"$\vec{\mathcal{J}}$", fontsize=18, ha="center")
    ax.plot([0], [0], [0], "o", color="k", ms=10)
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_zlim(-1, 1.2)
    ax.set_box_aspect((1, 1, 1.1), zoom=1.2)
    ax.view_init(elev=14, azim=-60)
    ax.set_axis_off()
    a2.plot(qs_curve, thc_curve, color=NEGRO, lw=2)
    a2.axhline(90, color=GRIS, ls=":", lw=1)
    a2.plot(qv, np.degrees(th), "o", color=col, ms=10)
    a2.set_xlim(-6, 6); a2.set_ylim(30, 150)
    a2.set_xlabel(r"carga de la partícula $q$"); a2.set_ylabel(r"$\theta_c$  (grados)")
    a2.text(0.03, 0.96, rf"$q={qv:+.2f}$" + "\n" + rf"$\theta_c={np.degrees(th):.1f}^\circ$",
            transform=a2.transAxes, va="top", fontsize=15, color=col)
    a2.text(0.97, 0.04, r"$K=4,\ Q_m=0.64$", transform=a2.transAxes, ha="right", fontsize=13)
    a2.text(0.03, 0.525, r"$q\to0$: plano ecuatorial", transform=a2.transAxes, ha="left", fontsize=12, color=GRIS)

guarda_gif(fig, frame, len(seq), "G06_semiangulo_cono_vs_q.gif", fps=18, dpi=95)
